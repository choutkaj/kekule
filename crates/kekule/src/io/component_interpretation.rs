//! Interpretation of one dictionary entry as a structure at its ideal or
//! model coordinates, with stereo from those coordinates checked against the
//! configurations the entry states.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use crate::algorithms::assign_cip_descriptors;
use crate::diagnostics::{DiagnosticKind, FormatError, Issue, Severity};
use crate::math::Point3;
use crate::molecule::valence_model::ValenceViolation;
use crate::molecule::PerceptionErrorKind;
use crate::molecule::{
    Atom, BondId, BondOrder, ImplicitHydrogens, Molecule, MoleculeEditor, StereoDescriptor,
    StereoElementKind,
};
use crate::stereo::coordinates::materialize_coordinate_stereo;
use crate::structure::{Positions, Structure, StructureBuilder};
use crate::topology::{AtomSiteMetadata, InstanceAtomId, Topology, TopologyAtomIndex};
use crate::units::{Quantity, ANGSTROM};

use super::canonicalize_molecule_for_publication;
use super::macromolecular::connectivity::{
    reader_protonation, template_bond_order, AtomEvidence, Protonation, ResidueEvidence,
};
use super::staged_coordinates::StagedCoordinates;
use crate::algorithms::localize_source_aromatic_bonds;
use crate::ccd::{component_error, structure_element_symbol, Component, ComponentCoordinates};

/// Which coordinates [`Component::interpret`] gives the structure.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ComponentCoordinatePreference {
    /// The ideal coordinates.
    Ideal,
    /// The model coordinates.
    Model,
    /// The ideal coordinates when every atom has them, else the model
    /// coordinates, which the report names.
    #[default]
    IdealElseModel,
}

/// Options of [`Component::interpret`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ComponentInterpretOptions {
    coordinates: ComponentCoordinatePreference,
}

impl ComponentInterpretOptions {
    /// Which coordinates the structure takes; the ideal ones, else the model
    /// ones, by default.
    pub const fn coordinates(&self) -> ComponentCoordinatePreference {
        self.coordinates
    }

    /// Sets [`Self::coordinates`].
    #[must_use]
    pub const fn with_coordinates(mut self, coordinates: ComponentCoordinatePreference) -> Self {
        self.coordinates = coordinates;
        self
    }
}

/// What [`Component::interpret`] found, in its own words until it is an
/// [`Issue`].
#[derive(Debug, Clone, PartialEq, Eq)]
enum ComponentFinding {
    /// Atoms lack ideal coordinates, so the structure has the model
    /// coordinates. Every atom lacks them when the entry flags them as
    /// missing.
    ModelCoordinatesUsed {
        /// The atoms without ideal coordinates, in dictionary order.
        atom_names: Vec<String>,
    },
    /// The entry states no formal charge for these atoms, so they are
    /// neutral, as the iron of heme (`HEM`) is.
    ChargesUnknown {
        /// The atoms, in dictionary order.
        atom_names: Vec<String>,
    },
    /// The charge the entry states for an atom does not fit the atom's bonds
    /// and hydrogens, so the atom has the charge they give, as heme's `O2A`
    /// -1 with its hydrogen `H2A` is neutral.
    ChargeChanged {
        /// The atom.
        atom_name: String,
        /// The charge the entry states; 0 when it states none.
        stated: i8,
        /// The charge the atom has.
        charge: i8,
    },
    /// The configuration the coordinates give an atom or double bond differs
    /// from the one the entry states (`pdbx_stereo_config`). The structure
    /// keeps the configuration of its coordinates. Descriptors are compared
    /// by letter, so a pseudoasymmetric `r` agrees with a stated `R`, and
    /// `seqCis` with `Z`.
    StereoMismatch {
        /// The stereocenter, or the two atoms of the double bond in
        /// dictionary order.
        atom_names: Vec<String>,
        /// The configuration the entry states; `None` when it states none.
        stated: Option<StereoDescriptor>,
        /// The CIP descriptor of the configuration of the coordinates;
        /// `None` when the coordinates give the atom or bond no
        /// configuration, or CIP rules do not distinguish its neighbours.
        perceived: Option<StereoDescriptor>,
    },
    /// An atom's valence is outside the model of coordinate stereo, so the
    /// structure has no stereo and the stated configurations are not
    /// checked.
    CoordinateStereoValenceUnsupported {
        /// The first atom whose valence is outside the model.
        atom_name: String,
        /// Why, with one violation per atom, naming the atoms of the
        /// structure's molecule.
        violations: Vec<ValenceViolation>,
    },
}

impl fmt::Display for ComponentFinding {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ModelCoordinatesUsed { atom_names } => write!(
                formatter,
                "{} {} no ideal coordinates. The structure has the model coordinates.",
                Names("Atom", atom_names),
                if atom_names.len() == 1 { "has" } else { "have" },
            ),
            Self::ChargesUnknown { atom_names } => write!(
                formatter,
                "{} {} no stated charge. {} read as neutral.",
                Names("Atom", atom_names),
                if atom_names.len() == 1 { "has" } else { "have" },
                if atom_names.len() == 1 { "It is" } else { "They are" },
            ),
            Self::ChargeChanged {
                atom_name,
                stated,
                charge,
            } => write!(
                formatter,
                "Atom {atom_name:?} cannot hold the stated charge {stated} with its bonds and hydrogens. It has charge {charge}."
            ),
            Self::StereoMismatch {
                atom_names,
                stated,
                perceived,
            } => {
                let subject = match atom_names.as_slice() {
                    [center] => format!("Atom {center:?}"),
                    [left, right] => format!("The bond between atoms {left:?} and {right:?}"),
                    _ => Names("Atom", atom_names).to_string(),
                };
                match (stated, perceived) {
                    (Some(stated), Some(perceived)) => write!(
                        formatter,
                        "{subject} is {perceived} in the coordinates but {stated} in the dictionary."
                    ),
                    (Some(stated), None) => write!(
                        formatter,
                        "{subject} has no configuration in the coordinates but is {stated} in the dictionary."
                    ),
                    (None, Some(perceived)) => write!(
                        formatter,
                        "{subject} is {perceived} in the coordinates but has no configuration in the dictionary."
                    ),
                    (None, None) => write!(formatter, "{subject} has no configuration."),
                }
            }
            Self::CoordinateStereoValenceUnsupported {
                atom_name,
                violations,
            } => {
                let subject = format!("Atom {atom_name:?}");
                match violations.first() {
                    Some(violation) => violation.write_about(formatter, subject)?,
                    None => write!(formatter, "{subject} has an invalid valence state.")?,
                }
                formatter.write_str(" The structure has no stereo.")
            }
        }
    }
}

impl ComponentFinding {
    /// The issue of the finding in the structure of `component`, whose
    /// atoms are in dictionary order.
    fn to_issue(&self, component: &Component) -> Issue {
        let severity = match self {
            Self::ModelCoordinatesUsed { .. }
            | Self::ChargesUnknown { .. }
            | Self::ChargeChanged { .. } => Severity::Note,
            Self::StereoMismatch { .. } | Self::CoordinateStereoValenceUnsupported { .. } => {
                Severity::Warning
            }
        };
        let names: &[String] = match self {
            Self::ModelCoordinatesUsed { atom_names }
            | Self::ChargesUnknown { atom_names }
            | Self::StereoMismatch { atom_names, .. } => atom_names,
            Self::ChargeChanged { atom_name, .. }
            | Self::CoordinateStereoValenceUnsupported { atom_name, .. } => {
                std::slice::from_ref(atom_name)
            }
        };
        let atoms = names.iter().filter_map(|name| {
            let index = component.atoms.iter().position(|atom| atom.name == *name)?;
            Some(TopologyAtomIndex::new(u32::try_from(index).ok()?))
        });
        Issue::new(severity, self.to_string()).with_atoms(atoms)
    }
}

/// A list of quoted names after a noun, as in `Atoms "C1" and "C2"`.
struct Names<'a>(&'a str, &'a [String]);

impl fmt::Display for Names<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self(noun, names) = *self;
        formatter.write_str(noun)?;
        if names.len() != 1 {
            formatter.write_str("s")?;
        }
        for (index, name) in names.iter().enumerate() {
            let separator = match index {
                0 => " ",
                _ if index + 1 == names.len() => " and ",
                _ => ", ",
            };
            write!(formatter, "{separator}{name:?}")?;
        }
        Ok(())
    }
}

/// What [`Component::interpret`] chose and found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComponentInterpretationReport {
    coordinates: ComponentCoordinates,
    issues: Vec<Issue>,
}

impl ComponentInterpretationReport {
    /// The coordinates the structure has.
    pub const fn coordinates(&self) -> ComponentCoordinates {
        self.coordinates
    }

    /// The atoms without ideal coordinates when the structure has the model
    /// ones, unknown charges, changed charges in dictionary order, an
    /// unsupported valence, then stereo mismatches in dictionary order of
    /// atoms and then bonds. Atoms are named by their dense index, which is
    /// their dictionary order.
    pub fn issues(&self) -> &[Issue] {
        &self.issues
    }
}

/// A dictionary entry interpreted as a structure, with its report.
///
/// The structure has one molecule: every atom the entry lists, hydrogens and
/// leaving atoms included, in dictionary order, with its element, isotope,
/// and formal charge. Atoms take no implicit hydrogens when the entry lists
/// any hydrogen; an entry without hydrogens, such as sulfate, takes those
/// its valences imply. Bonds have their stated orders, and aromatic or
/// delocalized ones are localized. Metal coordination is a dative bond, so
/// a metal complex such as heme is one molecule. The molecule is one residue
/// named by the component identifier, numbered 1 in chain `A`, and each
/// atom site carries the dictionary atom name as its label and author atom
/// name.
///
/// Tetrahedral and double-bond stereo comes from the chosen coordinates, as
/// from a conformation. The configurations the entry states never replace
/// it: each difference is an issue.
///
/// ```
/// use kekule::components::{ComponentCoordinates, ComponentLibrary};
///
/// let alanine = ComponentLibrary::bundled().get("ALA").expect("bundled");
/// let interpretation = alanine.interpret(Default::default())?;
/// assert_eq!(interpretation.report().coordinates(), ComponentCoordinates::Ideal);
/// assert!(interpretation.report().issues().is_empty());
/// assert_eq!(interpretation.structure().atom_count(), 13);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct ComponentInterpretation {
    structure: Structure,
    report: ComponentInterpretationReport,
}

impl ComponentInterpretation {
    /// The interpreted structure.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// The structure's topology.
    pub fn topology(&self) -> &Topology {
        self.structure.topology()
    }

    /// The coordinates chosen and the issues found.
    pub fn report(&self) -> &ComponentInterpretationReport {
        &self.report
    }

    /// The interpreted structure, discarding the report.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure and the report.
    pub fn into_parts(self) -> (Structure, ComponentInterpretationReport) {
        (self.structure, self.report)
    }
}

/// The chain that holds the component's residue.
const CHAIN: &str = "A";

impl Component {
    /// Builds the component as a structure at the coordinates `options`
    /// chooses; see [`ComponentInterpretation`].
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] of kind
    /// [`InvalidValue`](DiagnosticKind::InvalidValue) when an atom lacks a
    /// position in the chosen coordinates, and
    /// [`Chemistry`](DiagnosticKind::Chemistry) when the atoms and bonds do
    /// not form a valid molecule, as when aromatic bonds do not localize.
    pub fn interpret(
        &self,
        options: ComponentInterpretOptions,
    ) -> Result<ComponentInterpretation, FormatError> {
        interpret_component(self, options)
    }
}

fn interpret_component(
    component: &Component,
    options: ComponentInterpretOptions,
) -> Result<ComponentInterpretation, FormatError> {
    let id = component.id();
    let mut issues = Vec::new();
    let coordinates = match options.coordinates {
        ComponentCoordinatePreference::Ideal => ComponentCoordinates::Ideal,
        ComponentCoordinatePreference::Model => ComponentCoordinates::Model,
        ComponentCoordinatePreference::IdealElseModel => {
            if component.has_coordinates(ComponentCoordinates::Ideal)
                || !component.has_coordinates(ComponentCoordinates::Model)
            {
                ComponentCoordinates::Ideal
            } else {
                issues.push(ComponentFinding::ModelCoordinatesUsed {
                    atom_names: names_without(component, ComponentCoordinates::Ideal),
                });
                ComponentCoordinates::Model
            }
        }
    };
    let without = names_without(component, coordinates);
    if !without.is_empty() || component.atoms.is_empty() {
        let set = match coordinates {
            ComponentCoordinates::Ideal => "ideal",
            ComponentCoordinates::Model => "model",
        };
        return Err(component_error(
            DiagnosticKind::InvalidValue,
            None,
            if without.is_empty() {
                format!("Component {id:?} has no atoms.")
            } else {
                format!(
                    "{} of component {id:?} {} no {set} coordinates.",
                    Names("Atom", &without),
                    if without.len() == 1 { "has" } else { "have" },
                )
            },
        ));
    }
    let unknown_charges = component
        .atoms
        .iter()
        .filter(|atom| atom.formal_charge.is_none())
        .map(|atom| atom.name.clone())
        .collect::<Vec<_>>();
    if !unknown_charges.is_empty() {
        issues.push(ComponentFinding::ChargesUnknown {
            atom_names: unknown_charges,
        });
    }

    let (molecule, positions) = build_molecule(component, coordinates, &mut issues)?;
    let unsupported = issues.iter().any(|issue| {
        matches!(
            issue,
            ComponentFinding::CoordinateStereoValenceUnsupported { .. }
        )
    });
    if !unsupported {
        issues.extend(stereo_mismatches(component, &molecule)?);
    }
    let structure = build_structure(component, molecule, &positions)?;
    Ok(ComponentInterpretation {
        structure,
        report: ComponentInterpretationReport {
            coordinates,
            issues: (issues.iter())
                .map(|finding| finding.to_issue(component))
                .collect(),
        },
    })
}

fn names_without(component: &Component, coordinates: ComponentCoordinates) -> Vec<String> {
    component
        .atoms
        .iter()
        .filter(|atom| atom.positions[coordinates.index()].is_none())
        .map(|atom| atom.name.clone())
        .collect()
}

/// A failure to build the component's `what`, such as its molecule.
fn failed(component: &Component, what: &str) -> FormatError {
    component_error(
        DiagnosticKind::Chemistry,
        None,
        format!("Cannot build the {what} of component {:?}.", component.id()),
    )
}

/// The component's molecule, in dictionary atom order, with stereo from
/// `coordinates`, and its positions. Charges the entry's own hydrogens
/// contradict and a valence outside the model of coordinate stereo, which
/// leaves the molecule without stereo, are pushed to `issues`.
fn build_molecule(
    component: &Component,
    coordinates: ComponentCoordinates,
    issues: &mut Vec<ComponentFinding>,
) -> Result<(Molecule, Positions), FormatError> {
    let failed = || failed(component, "molecule");
    let state = hydrogen_state(component);
    let mut editor = MoleculeEditor::new();
    let mut staged = StagedCoordinates::with_atom_capacity(component.atoms.len(), ANGSTROM)
        .map_err(|error| failed().with_source(error))?;
    let mut points = Vec::with_capacity(component.atoms.len());
    let mut atoms = Vec::with_capacity(component.atoms.len());
    for template in &component.atoms {
        let mut atom = Atom::new(template.element);
        atom.isotope = template.isotope.and_then(std::num::NonZeroU16::new);
        let stated = template.formal_charge.unwrap_or_default();
        atom.formal_charge = stated;
        if let Some(state) = &state {
            atom.hydrogens = ImplicitHydrogens::Fixed(0);
            if let Some(charge) = state
                .atoms
                .iter()
                .find(|atom| atom.name == template.name)
                .map(|atom| atom.charge)
                .filter(|&charge| charge != stated)
            {
                atom.formal_charge = charge;
                issues.push(ComponentFinding::ChargeChanged {
                    atom_name: template.name.clone(),
                    stated,
                    charge,
                });
            }
        }
        let id = editor
            .add_atom(atom)
            .map_err(|error| failed().with_source(error))?;
        let point: Point3 =
            template.positions[coordinates.index()].expect("every atom has a position");
        staged
            .set_position(id, Quantity::new(point, ANGSTROM))
            .map_err(|error| failed().with_source(error))?;
        points.push(point);
        atoms.push(id);
    }
    let mut aromatic = BTreeSet::<BondId>::new();
    for bond in &component.bonds {
        let [a, b] = bond.atoms.map(|index| atoms[index]);
        let order = match &state {
            Some(state) => state.bond_order(bond),
            None => template_bond_order(bond),
        };
        let id = editor
            .add_bond(a, b, order.unwrap_or(BondOrder::Single))
            .map_err(|error| failed().with_source(error))?;
        if order.is_none() {
            aromatic.insert(id);
        }
    }
    if !aromatic.is_empty() {
        localize_source_aromatic_bonds(&mut editor, &aromatic)
            .map_err(|error| failed().with_source(error))?;
    }
    canonicalize_molecule_for_publication(&mut editor, Some(&staged), &[])
        .map_err(|error| failed().with_source(error))?;
    let positions = Positions::from_vec(Quantity::new(points, ANGSTROM))
        .map_err(|error| failed().with_source(error))?;
    let (snapshot, _) = editor.snapshot();
    match snapshot.clone().perceive() {
        Err(error) if error.kind() == PerceptionErrorKind::InvalidValence => {
            let atom = error
                .violations()
                .first()
                .expect("a valence error has a violation")
                .atom();
            issues.push(ComponentFinding::CoordinateStereoValenceUnsupported {
                atom_name: component.atoms[atom.index()].name.clone(),
                violations: error.violations().to_vec(),
            });
        }
        Err(error) => return Err(failed().with_source(error)),
        Ok(()) => {
            materialize_coordinate_stereo(&mut editor, &positions, Default::default())
                .map_err(|error| failed().with_source(error))?;
        }
    }
    editor.clear_perception();
    let molecule = editor
        .finish()
        .map_err(|error| failed().with_source(error))?;
    Ok((molecule, positions))
}

/// The state the entry's own hydrogens give its heavy atoms, as readers give
/// a residue whose hydrogens are those of its template, or `None` for an
/// entry that lists no hydrogens. A stated charge the atom's bonds and
/// hydrogens cannot hold follows them, as heme's `O2A` -1 with `H2A`.
fn hydrogen_state(component: &Component) -> Option<Protonation<'_>> {
    let is_hydrogen = |index: usize| component.atoms[index].element.atomic_number() == 1;
    if !(0..component.atoms.len()).any(is_hydrogen) {
        return None;
    }
    let mut heavy = BTreeMap::new();
    for (index, atom) in component.atoms.iter().enumerate() {
        if is_hydrogen(index) {
            continue;
        }
        let hydrogens = component
            .bonds
            .iter()
            .filter(|bond| {
                let [a, b] = bond.atoms;
                (a == index && is_hydrogen(b)) || (b == index && is_hydrogen(a))
            })
            .count();
        heavy.insert(
            atom.name.as_str(),
            AtomEvidence {
                hydrogens,
                ..AtomEvidence::default()
            },
        );
    }
    let evidence = ResidueEvidence {
        heavy,
        has_hydrogens: true,
        dictionary: true,
        polymer: false,
    };
    reader_protonation(component, [], evidence, [false; 2])
}

/// Where the configurations of the molecule, by CIP descriptor, differ from
/// those the component states.
fn stereo_mismatches(
    component: &Component,
    molecule: &Molecule,
) -> Result<Vec<ComponentFinding>, FormatError> {
    let failed = || failed(component, "stereo");
    let mut ranked = molecule.clone();
    ranked
        .perceive()
        .map_err(|error| failed().with_source(error))?;
    assign_cip_descriptors(&mut ranked, Default::default())
        .map_err(|error| failed().with_source(error))?;
    let cip = ranked.perception().cip();
    // Configurations by dictionary atom index: one index for a center, two
    // in dictionary order for a double bond.
    let mut perceived = BTreeMap::<Vec<usize>, Option<StereoDescriptor>>::new();
    for (id, element) in molecule.stereo_elements() {
        let descriptor = cip.and_then(|cip| cip.cip_descriptor(id));
        let key = match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => vec![stereo.center.index()],
            // An odd cumulene by its middle bond; a dictionary states no
            // axial descriptor, so allenes are not compared.
            StereoElementKind::DoubleBond(stereo) => {
                let Some(bond) = molecule.bond(stereo.bond) else {
                    continue;
                };
                let (a, b) = (bond.a().index(), bond.b().index());
                vec![a.min(b), a.max(b)]
            }
            _ => continue,
        };
        perceived.insert(key, descriptor);
    }
    let mut stated = BTreeMap::<Vec<usize>, StereoDescriptor>::new();
    for (index, atom) in component.atoms.iter().enumerate() {
        if let Some(descriptor) = atom.stereo {
            stated.insert(vec![index], descriptor);
        }
    }
    for bond in &component.bonds {
        if let Some(descriptor) = bond.stereo {
            let [a, b] = bond.atoms;
            stated.insert(vec![a.min(b), a.max(b)], descriptor);
        }
    }
    let keys = stated
        .keys()
        .chain(perceived.keys())
        .cloned()
        .collect::<BTreeSet<_>>();
    // Centers before double bonds, each in dictionary order.
    let mut keys = keys.into_iter().collect::<Vec<_>>();
    keys.sort_by_key(|key| (key.len(), key.clone()));
    Ok(keys
        .into_iter()
        .filter_map(|key| {
            let stated = stated.get(&key).copied();
            let perceived = perceived.get(&key).copied().flatten();
            (letter(stated) != letter(perceived)).then(|| ComponentFinding::StereoMismatch {
                atom_names: key
                    .iter()
                    .map(|&index| component.atoms[index].name.clone())
                    .collect(),
                stated,
                perceived,
            })
        })
        .collect())
}

/// A descriptor by its letter: pseudoasymmetric descriptors as their
/// stereogenic counterparts.
fn letter(descriptor: Option<StereoDescriptor>) -> Option<StereoDescriptor> {
    descriptor.map(|descriptor| match descriptor {
        StereoDescriptor::LowerR => StereoDescriptor::R,
        StereoDescriptor::LowerS => StereoDescriptor::S,
        StereoDescriptor::SeqCis => StereoDescriptor::Z,
        StereoDescriptor::SeqTrans => StereoDescriptor::E,
        other => other,
    })
}

/// One residue named by the component in chain [`CHAIN`], numbered 1.
fn build_structure(
    component: &Component,
    molecule: Molecule,
    positions: &Positions,
) -> Result<Structure, FormatError> {
    let failed = || failed(component, "structure");
    let atoms = molecule.atom_ids().collect::<Vec<_>>();
    let mut builder = StructureBuilder::new();
    let instance = builder
        .add_molecule(molecule, positions)
        .map_err(|error| failed().with_source(error))?;
    let hierarchy = builder.topology_mut().hierarchy_mut();
    let chain = hierarchy
        .add_chain(CHAIN, Some(CHAIN.to_owned()))
        .map_err(|error| failed().with_source(error))?;
    let residue = hierarchy
        .add_residue(chain, component.id(), Some(1), Some("1".to_owned()), None)
        .map_err(|error| failed().with_source(error))?;
    hierarchy
        .set_residue_component_ids(
            residue,
            Some(component.id().to_owned()),
            Some(component.id().to_owned()),
        )
        .map_err(|error| failed().with_source(error))?;
    for (template, atom) in component.atoms.iter().zip(atoms) {
        let name = Some(template.name.clone());
        hierarchy
            .add_atom_site(
                residue,
                InstanceAtomId::new(instance, atom),
                AtomSiteMetadata::default()
                    .with_type_symbol(
                        structure_element_symbol(template.element, template.isotope)
                            .map(str::to_owned),
                    )
                    .with_label_asym_id(Some(CHAIN.to_owned()))
                    .with_auth_asym_id(Some(CHAIN.to_owned()))
                    .with_label_atom_id(name.clone())
                    .with_auth_atom_id(name),
            )
            .map_err(|error| failed().with_source(error))?;
    }
    builder.build().map_err(|error| failed().with_source(error))
}

#[cfg(test)]
mod tests {
    use super::ComponentFinding;

    #[test]
    fn unstated_charges_name_one_atom_or_several() {
        let unknown = |names: &[&str]| {
            ComponentFinding::ChargesUnknown {
                atom_names: names.iter().map(|name| (*name).to_owned()).collect(),
            }
            .to_string()
        };
        assert_eq!(
            unknown(&["N"]),
            r#"Atom "N" has no stated charge. It is read as neutral."#
        );
        assert_eq!(
            unknown(&["N", "CA", "O"]),
            r#"Atoms "N", "CA" and "O" have no stated charge. They are read as neutral."#
        );
    }
}
