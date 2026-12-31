//! The model: bundle loading, lookup, and inference.
use crate::search::options;
use crate::{bundle, config, features, network};
use crate::{identity, Error, ErrorKind, NaglErrorKind, Result};
use kekule_chem::{
    diagnostics::{ChemistryError, ChemistryErrorKind},
    perception::{prepare, Perceived, Perception, PreparationPolicy},
    query::QueryGraph,
    smarts,
    substructure::PreparedTarget,
};
use kekule_core::{
    molecule::Element,
    topology::{AtomIndex, Molecule, RepeatedSeparation, Topology},
};
use std::{collections::BTreeSet, path::Path};

/// Checkpoint identity declared by an OFFXML handler or exported model bundle.
/// The checksum identifies the original checkpoint, not the converted weights file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModelIdentity {
    model_file: String,
    checkpoint_sha256: String,
}
impl ModelIdentity {
    /// A nonempty model file name and a 64-digit hexadecimal SHA-256, stored
    /// in lowercase, or `None`; callers report the failure in their own
    /// terms. A force field declaring the model it needs, such as an OFFXML
    /// NAGLCharges handler, builds its identity with this.
    ///
    /// ```
    /// use kekule_nagl::ModelIdentity;
    ///
    /// let identity = ModelIdentity::new("model.pt".into(), "AB".repeat(32)).unwrap();
    /// assert_eq!(identity.checkpoint_sha256(), "ab".repeat(32));
    /// assert!(ModelIdentity::new(" ".into(), "ab".repeat(32)).is_none());
    /// assert!(ModelIdentity::new("model.pt".into(), "ab".into()).is_none());
    /// ```
    pub fn new(model_file: String, checkpoint_sha256: String) -> Option<Self> {
        let valid = !model_file.trim().is_empty()
            && checkpoint_sha256.len() == 64
            && checkpoint_sha256.bytes().all(|b| b.is_ascii_hexdigit());
        valid.then(|| Self {
            model_file,
            checkpoint_sha256: checkpoint_sha256.to_ascii_lowercase(),
        })
    }

    /// The model checkpoint's file name, never blank.
    pub fn model_file(&self) -> &str {
        &self.model_file
    }

    /// The original checkpoint's SHA-256 as 64 lowercase hexadecimal digits.
    pub fn checkpoint_sha256(&self) -> &str {
        &self.checkpoint_sha256
    }
}

/// The perceived private copy of an explicit-hydrogen molecule that
/// [`NaglModel`] charges, and the input atom each of its atoms stands for.
///
/// The copy is prepared with [`kekule::perception::prepare`](kekule_chem::perception::prepare) as OpenFF NAGL
/// reads a molecule that RDKit sanitized: a nitrogen is charge-separated as
/// often as RDKit separates it, which must keep the total charge, and
/// radicals are refused. Its atom `k` is input atom `atoms[k]`, so failures
/// name the input's atoms.
///
/// `kekule-mm`'s OpenFF parameterization prepares its copies with the same
/// policy, so a change here changes both NAGL charges and Rosemary
/// parameterizations.
#[derive(Debug, Clone)]
pub(crate) struct Prepared {
    pub(crate) topology: Topology,
    pub(crate) perception: Perception,
    pub(crate) atoms: Vec<AtomIndex>,
}

impl Prepared {
    /// The copy with its perception.
    pub(crate) fn perceived(&self) -> Perceived<'_> {
        Perceived::new(&self.topology, &self.perception)
            .expect("preparation perceives the copy it returns")
    }

    /// The input atoms that `local` copy atoms stand for.
    pub(crate) fn named(&self, local: impl IntoIterator<Item = AtomIndex>) -> Vec<AtomIndex> {
        local
            .into_iter()
            .map(|atom| self.atoms[atom.index()])
            .collect()
    }
}

fn policy() -> PreparationPolicy {
    PreparationPolicy {
        pnictogen_separation: Some(RepeatedSeparation::LikeRdkit),
        radicals_rejected: true,
        ..PreparationPolicy::default()
    }
}

/// The prepared copy of `molecule`; see [`Prepared`].
pub(crate) fn prepare_molecule(molecule: Molecule<'_>) -> Result<Prepared> {
    let (topology, perception) = prepare(molecule, policy()).map_err(preparation_error)?;
    Ok(Prepared {
        topology,
        perception,
        atoms: molecule.atoms().to_vec(),
    })
}

fn preparation_error(error: ChemistryError) -> Error {
    let atoms = match error.kind() {
        ChemistryErrorKind::ImplicitHydrogens(atoms) | ChemistryErrorKind::Radicals(atoms) => {
            atoms.to_vec()
        }
        _ => return Error::chemistry("Cannot prepare the molecule.", error),
    };
    // The failure displays transparently, so the wrapper keeps its cause.
    Error::new(ErrorKind::UnsupportedMolecule, &error)
        .with_shared_source(error.shared_source())
        .with_atoms(atoms)
}

// OpenFF Toolkit's Molecule representation does not retain isotopic masses.
// NAGL lookup selection and graph correspondence must use that same
// representation, while the caller's Kekule graph retains them.
pub(crate) fn lookup_molecule(input: Molecule<'_>) -> Result<Prepared> {
    let topology = input.topology();
    let isotope = |atom: AtomIndex| {
        topology
            .atom(atom)
            .expect("molecule atoms belong to its topology")
            .isotope()
            .is_some()
    };
    if !input.atoms().iter().any(|&atom| isotope(atom)) {
        return prepare_molecule(input);
    }
    let (copy, _) = input.to_topology();
    let mut editor = copy.into_editor();
    for (local, &atom) in input.atoms().iter().enumerate() {
        if isotope(atom) {
            editor
                .atom_mut(AtomIndex::new(
                    u32::try_from(local).expect("copy atoms fit the atom index width"),
                ))
                .expect("the copy's atom k is the molecule's atom k")
                .set_isotope(None);
        }
    }
    let (stripped, _) = editor
        .finish()
        .map_err(|e| Error::chemistry("Cannot remove the isotopes of the molecule.", e))?;
    let molecule = stripped
        .molecule(0)
        .expect("a copy of one molecule is one molecule");
    // The copy's atoms are numbered from 0; failures name the input's.
    let (topology, perception) = prepare(molecule, policy())
        .map_err(|error| preparation_error(error.mapped(input.atoms(), input.bonds())))?;
    Ok(Prepared {
        topology,
        perception,
        atoms: input.atoms().to_vec(),
    })
}

fn model_error(detail: impl std::fmt::Display) -> Error {
    Error::new(NaglErrorKind::Model, detail)
}

/// Which path of a NAGL model supplied one molecule's charges.
///
/// The `ChargeOrigin` of NAGL charges carries it, with the model, in its
/// [`NaglOrigin`](crate::NaglOrigin) detail.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NaglSource {
    /// An exact entry of the model's lookup table, corrected to conserve the
    /// formal charge.
    Lookup {
        /// The InChI string of the selected lookup entry, as stored in the bundle.
        inchi: String,
    },
    /// Neural inference, corrected to conserve the formal charge.
    Inference,
}

/// Partial charges for one molecule with their provenance.
#[derive(Debug, Clone, PartialEq)]
pub struct NaglCharges {
    /// One finite charge per atom in e, in the molecule's atom order. They
    /// sum to the formal charge up to rounding.
    pub charges: Vec<f64>,
    /// Which path of the model supplied the charges.
    pub source: NaglSource,
    /// The model that supplied the charges.
    pub model: ModelIdentity,
}
/// Native CPU inference for a supported NAGL model configuration.
///
/// Load the data-only bundle produced by `tools/openff/export_model.py`.
/// Chemistry preparation, features, network operations and tensor dimensions are
/// validated before use. No Python, PyTorch or network is used by this loader.
#[derive(Debug)]
pub struct NaglModel {
    identity: ModelIdentity,
    features: Vec<config::Feature>,
    network: network::Network,
    lookup: Vec<bundle::Entry>,
    index: identity::LookupIndex,
    max_lookup_atoms: usize,
    elements: Vec<u8>,
    forbidden: Vec<QueryGraph>,
}
impl NaglModel {
    /// Load a schema-2 bundle, or the original checksum-pinned schema-1 Ash bundle.
    /// Unsupported configurations fail explicitly; no fallback model is selected.
    ///
    /// # Errors
    ///
    /// [`NaglErrorKind::Io`] if a bundle file cannot be read, and
    /// [`NaglErrorKind::Model`] if the bundle is malformed, corrupt or unsupported.
    pub fn load(directory: impl AsRef<Path>) -> Result<Self> {
        Self::from_bundle(bundle::load(directory.as_ref())?)
    }

    /// The bundled Ash model, `openff-gnn-am1bcc-1.0.0`, which the OpenFF
    /// Rosemary force field requires.
    ///
    /// The model ships in the `kekule-openff-ash` crate (default `ash`
    /// feature) and is validated exactly like [`Self::load`]. Decoding takes a
    /// fraction of a second, so load it once and reuse it. The weights are
    /// CC BY 4.0; retain their attribution when redistributing them.
    ///
    /// # Errors
    ///
    /// [`NaglErrorKind::Model`] if the bundled data fail validation, which
    /// indicates a corrupted build.
    ///
    /// ```
    /// let model = kekule_nagl::NaglModel::ash()?;
    /// assert_eq!(model.identity().model_file(), "openff-gnn-am1bcc-1.0.0.pt");
    /// # Ok::<(), kekule_nagl::NaglError>(())
    /// ```
    #[cfg(feature = "ash")]
    #[cfg_attr(docsrs, doc(cfg(feature = "ash")))]
    pub fn ash() -> Result<Self> {
        use std::io::Read;
        let mut planes = Vec::new();
        flate2::read::ZlibDecoder::new(kekule_openff_ash::WEIGHT_PLANES_ZLIB)
            .take(bundle::WEIGHTS_LIMIT + 1)
            .read_to_end(&mut planes)
            .map_err(|e| {
                Error::caused(
                    NaglErrorKind::Model,
                    "Cannot decompress the bundled Ash weights.",
                    e,
                )
            })?;
        if planes.len() % 4 != 0 {
            return Err(model_error(format!(
                "The bundled Ash weights have {} bytes, not a multiple of 4.",
                planes.len()
            )));
        }
        let count = planes.len() / 4;
        let mut weights = vec![0; planes.len()];
        for (plane, bytes) in planes.chunks_exact(count.max(1)).enumerate() {
            for (value, byte) in bytes.iter().enumerate() {
                weights[value * 4 + plane] = *byte;
            }
        }
        let model = Self::from_bundle(bundle::parse(kekule_openff_ash::MANIFEST, &weights)?)?;
        if model.identity().model_file() != kekule_openff_ash::MODEL_FILE
            || model.identity().checkpoint_sha256() != kekule_openff_ash::CHECKPOINT_SHA256
        {
            return Err(model_error(format!(
                "The bundled Ash manifest declares model \"{}\" with SHA-256 {}, not \"{}\" with SHA-256 {}.",
                model.identity().model_file(),
                model.identity().checkpoint_sha256(),
                kekule_openff_ash::MODEL_FILE,
                kekule_openff_ash::CHECKPOINT_SHA256
            )));
        }
        Ok(model)
    }

    fn from_bundle(bundle: bundle::Bundle) -> Result<Self> {
        let forbidden = bundle
            .domain
            .forbidden_patterns
            .iter()
            .map(|p| {
                smarts::parse_str(p, Default::default()).map_err(|e| {
                    Error::caused(
                        NaglErrorKind::Model,
                        format!("Cannot parse the forbidden domain pattern {p:?}."),
                        e,
                    )
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let lookup: Vec<_> = bundle.lookup.into_values().collect();
        let max_lookup_atoms = lookup.iter().map(|e| e.charges.len()).max().unwrap_or(0);
        // Entries input preparation rejects can never be selected. Ash's ten
        // pairs of entries sharing one molecule carry identical charges.
        let graphs = lookup.iter().enumerate().filter_map(|(position, entry)| {
            let topology = kekule_chem::smiles::read(&entry.mapped_smiles, &Default::default())
                .map(|read| read.topology)
                .ok()?;
            let molecule = topology.molecule(0).filter(|_| topology.is_connected())?;
            let prepared = prepare_molecule(molecule).ok()?;
            Some((prepared.topology, prepared.perception, position))
        });
        let index = identity::LookupIndex::new(graphs)?;
        Ok(Self {
            identity: bundle.identity,
            features: bundle.config.atom_features,
            network: bundle.network,
            lookup,
            index,
            max_lookup_atoms,
            elements: bundle.domain.allowed_elements,
            forbidden,
        })
    }

    /// The checkpoint identity the bundle declares.
    pub fn identity(&self) -> &ModelIdentity {
        &self.identity
    }

    /// The elements the model charges, in ascending atomic number: those its
    /// domain allows that its element features also encode.
    ///
    /// A molecule with any other element fails [`Self::assign_charges`] with
    /// [`NaglErrorKind::UnsupportedMolecule`], so a host can refuse it before
    /// parameterizing. The model's forbidden patterns, valence, and
    /// connectivity limits can still reject molecules of these elements. The
    /// bundled Ash model covers H, C, N, O, F, P, S, Cl, Br, and I.
    pub fn elements(&self) -> Vec<Element> {
        (1..=118)
            .filter_map(Element::from_atomic_number)
            .filter(|&element| self.supports_element(element))
            .collect()
    }

    /// Whether [`Self::elements`] contains `element`.
    pub fn supports_element(&self, element: Element) -> bool {
        (self.elements.is_empty() || self.elements.contains(&element.atomic_number()))
            && features::encodes_element(&self.features, element)
    }
    #[cfg(test)]
    pub(crate) fn lookup_entry_count(&self) -> usize {
        self.lookup.len()
    }
    #[cfg(test)]
    pub(crate) fn lookup_key(&self, molecule: Molecule<'_>) -> Result<Option<&str>> {
        let molecule = lookup_molecule(molecule)?;
        if molecule.topology.atom_count() > self.max_lookup_atoms {
            return Ok(None);
        }
        Ok(self
            .index
            .select(molecule.perceived())?
            .map(|position| self.lookup[position].inchi.as_str()))
    }
    #[cfg(test)]
    pub(crate) fn atom_features(&self, molecule: Molecule<'_>) -> Result<Vec<Vec<f32>>> {
        let m = prepare_molecule(molecule)?;
        self.check_domain(&m)?;
        Ok(features::features(&m, &self.features)?
            .rows()
            .into_iter()
            .map(|r| r.to_vec())
            .collect())
    }
    /// Charges for one explicit-hydrogen molecule: the model's lookup table
    /// first, otherwise neural inference, corrected to conserve the formal
    /// charge. Charges follow the molecule's atom order
    /// ([`Molecule::atoms`]), and failures name atoms by their indices in the
    /// molecule's topology. A force field's library charges are not
    /// consulted; OpenFF parameterization applies them first. There is no
    /// molecule size limit.
    ///
    /// # Errors
    ///
    /// - [`NaglErrorKind::UnsupportedMolecule`] if the molecule has implicit
    ///   hydrogens or radicals, or is outside the model's element or pattern
    ///   domain.
    /// - [`NaglErrorKind::Chemistry`] if perceiving the private copy fails.
    /// - [`NaglErrorKind::Identity`] or [`NaglErrorKind::Model`] if a lookup hit
    ///   cannot be mapped onto its entry.
    /// - [`NaglErrorKind::Limit`] if a bounded search exceeds its limit.
    /// - [`NaglErrorKind::Charges`] if charge equilibration is singular or yields
    ///   nonfinite charges.
    pub fn assign_charges(&self, molecule: Molecule<'_>) -> Result<NaglCharges> {
        let prepared = lookup_molecule(molecule)?;
        let molecule = &prepared.topology;
        // A full-graph lookup hit must have one charge for every input atom.
        if molecule.atom_count() > self.max_lookup_atoms {
            return self.infer_prepared(&prepared);
        }
        if let Some(position) = self.index.select(prepared.perceived())? {
            let entry = &self.lookup[position];
            let components = kekule_chem::smiles::read(&entry.mapped_smiles, &Default::default())
                .map(|read| read.topology)
                .map_err(|e| {
                    Error::caused(
                        NaglErrorKind::Model,
                        format!(
                            "Cannot read the SMILES {:?} of a lookup entry.",
                            entry.mapped_smiles
                        ),
                        e,
                    )
                })?;
            let Some(component) = components.molecule(0).filter(|_| components.is_connected())
            else {
                return Err(model_error(format!(
                    "The lookup entry {:?} is not one connected molecule.",
                    entry.mapped_smiles
                )));
            };
            let reference = prepare_molecule(component)?;
            let reference = reference.perceived();
            let tags = reference
                .atoms()
                .filter_map(|(_, a)| a.atom_map().map(std::num::NonZeroU32::get))
                .collect::<BTreeSet<_>>();
            if reference.atom_count() != entry.charges.len()
                || tags != (1..=entry.charges.len() as u32).collect()
            {
                return Err(model_error(format!(
                    "The atoms of lookup entry {:?} are not mapped 1 to {} once each.",
                    entry.mapped_smiles,
                    entry.charges.len()
                )));
            }
            let mapping = identity::mapping(prepared.perceived(), reference)?;
            let mut values = Vec::new();
            for atom in mapping {
                let map = reference
                    .atom(atom)
                    .expect("mapped atoms come from the entry")
                    .atom_map()
                    .ok_or_else(|| {
                        model_error(format!(
                            "An atom of lookup entry {:?} has no atom map.",
                            entry.mapped_smiles
                        ))
                    })?;
                let q = entry.charges.get(map.get() as usize - 1).ok_or_else(|| {
                    model_error(format!(
                        "Lookup entry {:?} has no charge for atom map {map}.",
                        entry.mapped_smiles
                    ))
                })?;
                values.push(f64::from(*q));
            }
            return normalize_charges(
                values,
                molecule.formal_charge(),
                NaglSource::Lookup {
                    inchi: entry.inchi.clone(),
                },
                &self.identity,
            );
        }
        self.infer_prepared(&prepared)
    }
    #[cfg(test)]
    pub(crate) fn infer_charges(&self, molecule: Molecule<'_>) -> Result<NaglCharges> {
        self.infer_prepared(&prepare_molecule(molecule)?)
    }
    fn check_domain(&self, prepared: &Prepared) -> Result<()> {
        let molecule = &prepared.topology;
        let outside: Vec<_> = molecule
            .atoms()
            .filter(|(_, atom)| !self.supports_element(atom.element()))
            .collect();
        if !outside.is_empty() {
            let elements = outside
                .iter()
                .map(|(_, atom)| atom.element())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .map(|element| element.symbol())
                .collect::<Vec<_>>();
            let atoms = prepared.named(outside.iter().map(|(id, _)| *id));
            return Err(Error::new(
                NaglErrorKind::UnsupportedMolecule,
                match elements.as_slice() {
                    [element] => format!(
                        "The NAGL model does not support element {element} of {}.",
                        atom_phrase(&atoms, false)
                    ),
                    [rest @ .., last] => format!(
                        "The NAGL model does not support elements {} and {last} of {}.",
                        rest.join(", "),
                        atom_phrase(&atoms, false)
                    ),
                    [] => unreachable!("atoms outside the domain have elements"),
                },
            )
            .with_atoms(atoms));
        }
        let target = PreparedTarget::new(prepared.perceived());
        for pattern in &self.forbidden {
            let Some(first) = target
                .first(pattern, Default::default())
                .map_err(|e| Error::chemistry("Cannot match a forbidden domain pattern.", e))?
            else {
                continue;
            };
            // Name every matched atom when the search stays within bounds.
            let atoms: BTreeSet<_> = match target.all(pattern, options(molecule.atom_count())) {
                Ok(matches) => matches
                    .iter()
                    .flat_map(|matched| matched.atoms().iter().copied())
                    .collect(),
                Err(_) => first.atoms().iter().copied().collect(),
            };
            let atoms = prepared.named(atoms);
            return Err(Error::new(
                NaglErrorKind::UnsupportedMolecule,
                format!(
                    "{} {} a pattern the NAGL model excludes.",
                    atom_phrase(&atoms, true),
                    if atoms.len() == 1 { "matches" } else { "match" }
                ),
            )
            .with_atoms(atoms));
        }
        Ok(())
    }
    fn infer_prepared(&self, prepared: &Prepared) -> Result<NaglCharges> {
        self.check_domain(prepared)?;
        let molecule = &prepared.topology;
        let x = features::features(prepared, &self.features)?;
        let neighbors = features::adjacency(molecule)?;
        let values = self
            .network
            .charges(x, &neighbors, molecule.formal_charge())?;
        normalize_charges(
            values,
            molecule.formal_charge(),
            NaglSource::Inference,
            &self.identity,
        )
    }
}
fn normalize_charges(
    mut values: Vec<f64>,
    formal: i64,
    source: NaglSource,
    model: &ModelIdentity,
) -> Result<NaglCharges> {
    if values.is_empty() || values.iter().any(|q| !q.is_finite()) {
        return Err(Error::new(
            NaglErrorKind::Charges,
            "The NAGL model produced no charges or a nonfinite charge.",
        ));
    }
    let correction = (formal as f64 - values.iter().sum::<f64>()) / values.len() as f64;
    for q in &mut values {
        *q += correction;
    }
    Ok(NaglCharges {
        charges: values,
        source,
        model: model.clone(),
    })
}

/// Names atoms in a message, such as `atoms 3, 5 and 7`, or `Atoms 3, 5
/// and 7` to start a sentence.
fn atom_phrase(atoms: &[AtomIndex], sentence_start: bool) -> String {
    let ids: Vec<_> = atoms.iter().map(|atom| atom.index().to_string()).collect();
    let phrase = match ids.as_slice() {
        [] => "no atoms".to_owned(),
        [only] => format!("atom {only}"),
        [rest @ .., last] => format!("atoms {} and {last}", rest.join(", ")),
    };
    if sentence_start {
        phrase[..1].to_uppercase() + &phrase[1..]
    } else {
        phrase
    }
}

#[cfg(test)]
mod tests;
