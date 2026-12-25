use crate::{
    error::{article, atom_list, capitalized, counted},
    offxml::{parameter_name, ForceField, Rule, Sourced},
    parameters::*,
    ChargeAssignment, ChargeSource, Error, ErrorKind, Result,
};
use kekule::{
    molecule::{AtomId, Molecule},
    perception::aromaticity::{self, AromaticityModel},
    substructure::{
        PreparedTarget, SubstructureMatchError, SubstructureMatchOptions, TaggedMatchError,
        TaggedQuery, TupleMode,
    },
    topology::{InstanceAtomId, Topology},
    units::{Quantity, ELEMENTARY_CHARGE},
};
use kekule_nagl::NaglModel;

use std::{
    collections::{BTreeMap, BTreeSet, VecDeque},
    sync::Arc,
};

/// How [`ForceField::parameterize`] assigns partial charges.
///
/// Complete LibraryCharges coverage of a molecule always takes precedence.
/// `&NaglModel` converts into [`ChargeMethod::Nagl`].
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub enum ChargeMethod<'a> {
    /// Complete LibraryCharges, otherwise the model's lookup table, otherwise
    /// neural inference. The force field must declare this exact model in its
    /// NAGLCharges handler.
    Nagl(&'a NaglModel),
    /// Complete LibraryCharges only; no model is needed. Every molecule must
    /// be fully covered with charges that conserve its formal charge.
    LibraryOnly,
}

impl<'a> From<&'a NaglModel> for ChargeMethod<'a> {
    fn from(model: &'a NaglModel) -> Self {
        Self::Nagl(model)
    }
}

/// A failure to match the tagged pattern that `pattern` names, such as
/// `parameter "b1"`: invalid tags are a force-field defect, an exceeded
/// search bound a resource limit, and anything else an underlying matching
/// failure.
pub(crate) fn matching(pattern: &str, error: TaggedMatchError) -> Error {
    let (kind, limit) = match error {
        TaggedMatchError::Match(SubstructureMatchError::LimitExceeded { limit, .. }) => {
            (ErrorKind::ResourceLimit, Some(limit))
        }
        TaggedMatchError::Match(_) => (ErrorKind::Chemistry, None),
        _ => (ErrorKind::ForceField, None),
    };
    let error = Error::caused(
        kind,
        format!("Cannot match the SMIRKS pattern of {pattern}."),
        error,
    );
    match limit {
        Some(limit) => error.with_limit(limit),
        None => error,
    }
}

/// Search bounds for one SMIRKS rule on a molecule of `atoms` atoms.
///
/// Every bound grows linearly with the molecule, so no molecule is too large
/// to parameterize; the floors and per-atom factors only stop a pathological
/// pattern whose matches grow faster than the molecule.
pub(crate) fn options(atoms: usize) -> SubstructureMatchOptions {
    SubstructureMatchOptions::default()
        .with_max_matches(1_000_000_usize.max(atoms.saturating_mul(64)))
        .expect("parameterization bounds are positive")
        .with_max_search_states(10_000_000_usize.max(atoms.saturating_mul(1_000)))
        .expect("parameterization bounds are positive")
        .with_max_candidate_pairs(16_000_000_usize.max(atoms.saturating_mul(64)))
        .expect("parameterization bounds are positive")
        .with_uniquify(false)
}
fn ordered<const N: usize>(mut a: [AtomId; N]) -> [AtomId; N] {
    let mut reverse = a;
    reverse.reverse();
    if reverse < a {
        a = reverse;
    }
    a
}
fn assignments<const N: usize, P: Sourced>(
    target: &PreparedTarget<'_>,
    rules: &[Rule<P>],
    improper: bool,
    options: SubstructureMatchOptions,
) -> Result<BTreeMap<[AtomId; N], usize>> {
    let mut map = BTreeMap::new();
    for (i, rule) in rules.iter().enumerate() {
        let name = parameter_name(rule.parameter.identity());
        let query = TaggedQuery::new(&rule.query).map_err(|e| matching(&name, e))?;
        for tuple in query
            .find_matches(target, options, TupleMode::Distinct)
            .map_err(|e| matching(&name, e))?
        {
            let mut atoms: [AtomId; N] = tuple.try_into().map_err(|_| {
                Error::new(
                    ErrorKind::ForceField,
                    format!("The SMIRKS pattern of {name} does not tag {N} atoms."),
                )
            })?;
            if improper {
                let mut outer = [atoms[0], atoms[2], atoms[3]];
                outer.sort();
                atoms[0] = outer[0];
                atoms[2] = outer[1];
                atoms[3] = outer[2];
            } else {
                atoms = ordered(atoms);
            }
            map.insert(atoms, i);
        }
    }
    Ok(map)
}
struct Assigned {
    molecule: Molecule,
    bonds: BTreeMap<[AtomId; 2], usize>,
    angles: BTreeMap<[AtomId; 3], usize>,
    propers: BTreeMap<[AtomId; 4], usize>,
    impropers: BTreeMap<[AtomId; 4], usize>,
    constraints: BTreeMap<[AtomId; 2], usize>,
    vdw: BTreeMap<[AtomId; 1], usize>,
    unassigned: UnassignedInteractions<AtomId>,
}
impl ForceField {
    /// The rules of each handler, and the interactions without one.
    fn assign(&self, input: &Molecule) -> Result<Assigned> {
        let mut molecule = kekule_nagl::prepare_molecule(input)?;
        aromaticity::perceive_aromaticity(&mut molecule, AromaticityModel::Mdl, Default::default())
            .map_err(|e| Error::chemistry("Cannot perceive the aromaticity of the molecule.", e))?;
        let target = PreparedTarget::new(&molecule);
        let options = options(molecule.atom_count());
        let mut assigned = Assigned {
            bonds: assignments(&target, &self.bonds, false, options)?,
            angles: assignments(&target, &self.angles, false, options)?,
            propers: assignments(&target, &self.propers, false, options)?,
            impropers: assignments(&target, &self.impropers, true, options)?,
            constraints: assignments(&target, &self.constraints, false, options)?,
            vdw: assignments(&target, &self.vdw, false, options)?,
            unassigned: UnassignedInteractions::default(),
            molecule,
        };
        let m = &assigned.molecule;
        let bonds = m
            .bonds()
            .map(|(_, b)| ordered([b.a(), b.b()]))
            .collect::<BTreeSet<_>>();
        let mut angles = BTreeSet::new();
        let mut propers = BTreeSet::new();
        for center in m.atom_ids() {
            let neighbors = m
                .neighbors(center)
                .expect("atom IDs come from this molecule")
                .collect::<Vec<_>>();
            for i in 0..neighbors.len() {
                for j in i + 1..neighbors.len() {
                    angles.insert(ordered([neighbors[i], center, neighbors[j]]));
                }
            }
        }
        for (_, b) in m.bonds() {
            for a in m
                .neighbors(b.a())
                .expect("atom IDs come from this molecule")
                .filter(|a| *a != b.b())
            {
                for d in m
                    .neighbors(b.b())
                    .expect("atom IDs come from this molecule")
                    .filter(|d| *d != b.a() && *d != a)
                {
                    propers.insert(ordered([a, b.a(), b.b(), d]));
                }
            }
        }
        let atoms = m.atom_ids().map(|a| [a]).collect();
        let unassigned = UnassignedInteractions {
            bonds: missing("bond", "bond", &bonds, &assigned.bonds)?,
            angles: missing("angle", "angle", &angles, &assigned.angles)?,
            proper_torsions: missing(
                "proper torsion",
                "proper torsion",
                &propers,
                &assigned.propers,
            )?,
            vdw: missing("atom", "vdW", &atoms, &assigned.vdw)?,
        };
        for atoms in assigned.impropers.keys() {
            for i in [0, 2, 3] {
                if m.bond_between(atoms[1], atoms[i]).is_none() {
                    return Err(Error::new(
                        ErrorKind::ForceField,
                        format!(
                            "{} match an improper torsion parameter but are not bonded \
                             around a central atom.",
                            capitalized(&atom_list(atoms))
                        ),
                    )
                    .with_atoms(*atoms));
                }
            }
        }
        for (pair, &rule) in &assigned.constraints {
            if !bonds.contains(pair) && self.constraints[rule].parameter.1.is_none() {
                return Err(Error::new(
                    ErrorKind::ForceField,
                    format!(
                        "Constraint {} has no distance for the unbonded {}.",
                        parameter_name(self.constraints[rule].parameter.identity()),
                        atom_list(pair)
                    ),
                )
                .with_atoms(*pair));
            }
        }
        assigned.unassigned = unassigned;
        Ok(assigned)
    }
    /// Assign ordered SMIRKS rules using last-match-wins precedence, without loading NAGL.
    ///
    /// Interactions that match no rule are not an error here:
    /// [`MoleculeLabels::unassigned`] lists them beside the labels of all others.
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule_openff::ForceField;
    ///
    /// // Rosemary has no parameters for boron.
    /// let borane = smiles::to_molecules("[H]C([H])([H])B([H])[H]")?.remove(0);
    /// let labels = ForceField::rosemary()?.label_molecule(&borane)?;
    /// assert_eq!(labels.bonds().len(), 3);
    /// assert_eq!(labels.unassigned().bonds().len(), 3);
    /// assert_eq!(labels.unassigned().vdw().len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`ErrorKind::UnsupportedMolecule`] if the molecule has implicit
    ///   hydrogens or radicals.
    /// - [`ErrorKind::ForceField`] if a rule matches invalid connectivity or a
    ///   nonbonded constraint has no explicit distance.
    /// - [`ErrorKind::ResourceLimit`] if a bounded match search exceeds its
    ///   limit, and [`ErrorKind::Chemistry`] if perception or matching fails.
    pub fn label_molecule(&self, molecule: &Molecule) -> Result<MoleculeLabels> {
        let a = self.assign(molecule)?;
        Ok(MoleculeLabels {
            bonds: a
                .bonds
                .iter()
                .map(|(k, i)| (*k, self.bonds[*i].parameter.source.clone()))
                .collect(),
            angles: a
                .angles
                .iter()
                .map(|(k, i)| (*k, self.angles[*i].parameter.source.clone()))
                .collect(),
            proper_torsions: a
                .propers
                .iter()
                .map(|(k, i)| (*k, self.propers[*i].parameter.source.clone()))
                .collect(),
            improper_torsions: a
                .impropers
                .iter()
                .map(|(k, i)| (*k, self.impropers[*i].parameter.source.clone()))
                .collect(),
            constraints: a
                .constraints
                .iter()
                .map(|(k, i)| (*k, self.constraints[*i].parameter.0.clone()))
                .collect(),
            vdw: a
                .vdw
                .iter()
                .map(|(k, i)| (*k, self.vdw[*i].parameter.source.clone()))
                .collect(),
            unassigned: a.unassigned,
        })
    }
    /// Parameterizes every molecule of `topology`, assigning charges with
    /// `charges` (`&model` or [`ChargeMethod::LibraryOnly`]).
    ///
    /// Each reusable definition is parameterized once and instantiated for
    /// its instances. The result retains this exact topology snapshot.
    /// Hydrogens must already be explicit. Errors publish no partial result,
    /// and failures inside one molecule name its definition.
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule_openff::{ChargeMethod, ChargeSource, ForceField};
    ///
    /// // A minimal water force field whose LibraryCharges need no NAGL model.
    /// let force_field = ForceField::from_offxml(
    ///     r#"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
    /// <Bonds version="0.4">
    ///   <Bond smirks="[#8:1]-[#1:2]" id="b" length="0.1*nanometer"
    ///     k="100*kilojoule_per_mole/nanometer**2"/>
    /// </Bonds>
    /// <Angles version="0.3">
    ///   <Angle smirks="[#1:1]-[#8:2]-[#1:3]" id="a" angle="104.5*degree"
    ///     k="100*kilojoule_per_mole/radian**2"/>
    /// </Angles>
    /// <ProperTorsions version="0.4"/>
    /// <vdW version="0.4">
    ///   <Atom smirks="[*:1]" id="v" sigma="0.3*nanometer" epsilon="0.1*kilojoule_per_mole"/>
    /// </vdW>
    /// <Electrostatics version="0.4"/>
    /// <LibraryCharges version="0.3">
    ///   <LibraryCharge smirks="[#1:1]-[#8:2]-[#1:3]" id="q" charge1="0.5*elementary_charge"
    ///     charge2="-1*elementary_charge" charge3="0.5*elementary_charge"/>
    /// </LibraryCharges>
    /// </SMIRNOFF>"#,
    /// )?;
    ///
    /// // Two water molecules: H O H H O H in dense atom order.
    /// let topology = smiles::to_topology("[H]O[H].[H]O[H]")?;
    /// let parameters = force_field.parameterize(topology, ChargeMethod::LibraryOnly)?;
    /// assert_eq!(parameters.bonds().len(), 4);
    /// assert_eq!(parameters.angles().len(), 2);
    /// assert_eq!(parameters.charges().value(), &[0.5, -1.0, 0.5, 0.5, -1.0, 0.5]);
    /// let library = ChargeSource::Library { parameter_ids: vec!["q".to_owned()] };
    /// assert_eq!(parameters.charge_sources(), &[library.clone(), library]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`ErrorKind::ModelMismatch`] if the model is not the one the
    ///   NAGLCharges handler declares, or the force field declares none.
    /// - [`ErrorKind::Charges`] if charges cannot be assigned, for example
    ///   [`ChargeMethod::LibraryOnly`] without complete library coverage.
    /// - [`ErrorKind::Unparameterized`] if a bond, angle, proper torsion or
    ///   atom matches no rule; [`Self::parameterize_partially`] leaves out
    ///   such bonds, angles and torsions instead.
    /// - Any error of [`Self::label_molecule`] or [`NaglModel::assign_charges`]
    ///   for one definition, which [`Error::definition`] names; a NAGL
    ///   failure keeps its kind, detail, and atoms.
    pub fn parameterize<'a>(
        &self,
        topology: impl Into<Arc<Topology>>,
        charges: impl Into<ChargeMethod<'a>>,
    ) -> Result<ParameterizedTopology> {
        let (parameters, _) = self.parameterize_as(topology.into(), charges.into(), false)?;
        Ok(parameters)
    }

    /// Parameterizes every molecule of `topology` as [`Self::parameterize`]
    /// does, but leaves out the bonds, angles and proper torsions that match
    /// no rule and returns them beside the parameters.
    ///
    /// The left-out terms are for the caller to supply: without them the
    /// result does not hold those atoms together. A constraint that takes its
    /// distance from a left-out bond is left out with it. Every atom still
    /// needs a vdW parameter and a charge, so the returned interactions never
    /// list an atom under [`UnassignedInteractions::vdw`].
    ///
    #[cfg_attr(
        feature = "ash",
        doc = r#"
```
use kekule::smiles;
use kekule_nagl::NaglModel;
use kekule_openff::ForceField;

// A chain that ends at an aldehyde with a hydrogen missing.
let topology = smiles::to_topology("[H]N([H])C([H])([H])[C+]=O")?;
let model = NaglModel::ash()?;
let rosemary = ForceField::rosemary()?;
assert!(rosemary.parameterize(topology.clone(), &model).is_err());
let (parameters, unassigned) = rosemary.parameterize_partially(topology, &model)?;
assert!(!parameters.bonds().is_empty());
assert!(!unassigned.is_empty() && unassigned.vdw().is_empty());
# Ok::<(), Box<dyn std::error::Error>>(())
```
"#
    )]
    ///
    /// # Errors
    ///
    /// As [`Self::parameterize`], with [`ErrorKind::Unparameterized`] only
    /// for atoms without a vdW parameter.
    pub fn parameterize_partially<'a>(
        &self,
        topology: impl Into<Arc<Topology>>,
        charges: impl Into<ChargeMethod<'a>>,
    ) -> Result<(
        ParameterizedTopology,
        UnassignedInteractions<InstanceAtomId>,
    )> {
        self.parameterize_as(topology.into(), charges.into(), true)
    }

    fn parameterize_as(
        &self,
        topology: Arc<Topology>,
        charges: ChargeMethod<'_>,
        partially: bool,
    ) -> Result<(
        ParameterizedTopology,
        UnassignedInteractions<InstanceAtomId>,
    )> {
        match charges {
            ChargeMethod::Nagl(model) => {
                match self.charge_model() {
                    Some(required) if required == model.identity() => {}
                    Some(required) => {
                        return Err(Error::new(
                            ErrorKind::ModelMismatch,
                            format!(
                                "The force field requires NAGL model {:?} (SHA-256 {}). The \
                                 supplied model is {:?} (SHA-256 {}).",
                                required.model_file(),
                                required.checkpoint_sha256(),
                                model.identity().model_file(),
                                model.identity().checkpoint_sha256()
                            ),
                        ))
                    }
                    None => {
                        return Err(Error::new(
                            ErrorKind::ModelMismatch,
                            "The force field declares no NAGL model.",
                        ))
                    }
                }
                self.parameterize_with(topology, partially, |m| {
                    self.charges(m, |m| Ok(model.assign_charges(m)?.into()))
                })
            }
            ChargeMethod::LibraryOnly => self.parameterize_with(topology, partially, |m| {
                self.charges(m, |_| {
                    Err(Error::new(
                        ErrorKind::Charges,
                        "The library charges do not cover every atom of the molecule.",
                    ))
                })
            }),
        }
    }

    /// Parameterizes one molecule as a single-instance topology; see
    /// [`Self::parameterize`].
    ///
    /// # Errors
    ///
    /// [`ErrorKind::Chemistry`] if the molecule cannot form a topology,
    /// otherwise as [`Self::parameterize`].
    pub fn parameterize_molecule<'a>(
        &self,
        molecule: Molecule,
        charges: impl Into<ChargeMethod<'a>>,
    ) -> Result<ParameterizedTopology> {
        let topology = Topology::from_molecule(molecule)
            .map_err(|e| Error::chemistry("Cannot build a topology of the molecule.", e))?;
        self.parameterize(topology, charges)
    }

    fn parameterize_with(
        &self,
        topology: Arc<Topology>,
        partially: bool,
        mut charges_for: impl FnMut(&Molecule) -> Result<ChargeAssignment>,
    ) -> Result<(
        ParameterizedTopology,
        UnassignedInteractions<InstanceAtomId>,
    )> {
        let mut definitions = BTreeMap::new();
        for definition in topology.definitions() {
            let id = definition.id();
            let parameterized = self.assign(definition.molecule()).and_then(|assigned| {
                assigned.unassigned.check(partially)?;
                let charges = charges_for(&assigned.molecule)?;
                if charges.charges.value().len() != assigned.molecule.atom_count() {
                    return Err(Error::new(
                        ErrorKind::Charges,
                        format!(
                            "The charge assignment has {} for {}.",
                            counted(charges.charges.value().len(), "charge", "charges"),
                            counted(assigned.molecule.atom_count(), "atom", "atoms")
                        ),
                    ));
                }
                Ok((assigned, charges))
            });
            definitions.insert(id, parameterized.map_err(|e| e.in_definition(id))?);
        }
        let mut result = ParameterizedTopology {
            topology: topology.clone(),
            bonds: vec![],
            angles: vec![],
            propers: vec![],
            impropers: vec![],
            constraints: vec![],
            vdw: vec![],
            charges: Quantity::new(vec![], ELEMENTARY_CHARGE),
            charge_sources: vec![],
            exceptions: vec![],
            settings: self.settings.clone(),
        };
        let mut unassigned = UnassignedInteractions::default();
        // One shared allocation per rule (or per derived parameter variant).
        let bonds: Vec<Arc<BondParameter>> = shared(&self.bonds);
        let angles: Vec<Arc<AngleParameter>> = shared(&self.angles);
        let impropers: Vec<Arc<TorsionParameter>> = shared(&self.impropers);
        let vdw: Vec<Arc<VdwParameter>> = shared(&self.vdw);
        let mut propers = BTreeMap::<(usize, usize), Arc<TorsionParameter>>::new();
        let mut constraints = BTreeMap::<(usize, Option<usize>), Arc<ConstraintParameter>>::new();
        // Atom parameters follow dense order, which need not keep instances contiguous.
        let mut atom_vdw = vec![None; topology.atom_count()];
        let mut atom_charges = vec![0.0; topology.atom_count()];
        for instance in topology.instances() {
            let (a, charges) = &definitions[&instance.definition_id()];
            let qualify = |atom| InstanceAtomId::new(instance.id(), atom);
            unassigned.extend(&a.unassigned, qualify);
            for (atoms, &i) in &a.bonds {
                result.bonds.push(ParameterAssignment {
                    atoms: atoms.map(qualify),
                    parameter: Arc::clone(&bonds[i]),
                });
            }
            for (atoms, &i) in &a.angles {
                result.angles.push(ParameterAssignment {
                    atoms: atoms.map(qualify),
                    parameter: Arc::clone(&angles[i]),
                });
            }
            let mut around = BTreeMap::<[AtomId; 2], usize>::new();
            for t in a.propers.keys().chain(&a.unassigned.proper_torsions) {
                *around.entry(ordered([t[1], t[2]])).or_default() += 1;
            }
            for (atoms, &i) in &a.propers {
                // Automatic idivf divides by the torsions around the central bond.
                let count = around[&ordered([atoms[1], atoms[2]])];
                let parameter = propers.entry((i, count)).or_insert_with(|| {
                    let mut p = self.propers[i].parameter.clone();
                    for term in &mut p.terms {
                        if term.idivf == 0.0 {
                            term.idivf = count as f64;
                        }
                    }
                    Arc::new(p)
                });
                result.propers.push(ParameterAssignment {
                    atoms: atoms.map(qualify),
                    parameter: Arc::clone(parameter),
                });
            }
            for (atoms, &i) in &a.impropers {
                for [x, y, z] in [[0, 2, 3], [2, 3, 0], [3, 0, 2]] {
                    result.impropers.push(ParameterAssignment {
                        atoms: [atoms[1], atoms[x], atoms[y], atoms[z]].map(qualify),
                        parameter: Arc::clone(&impropers[i]),
                    });
                }
            }
            for (atoms, &i) in &a.constraints {
                let (source, distance) = &self.constraints[i].parameter;
                let (bond, distance) = match (*distance, a.bonds.get(atoms)) {
                    (Some(distance), _) => (None, distance),
                    (None, Some(&bond)) => (Some(bond), self.bonds[bond].parameter.length),
                    // The bond is among the unassigned ones.
                    (None, None) => continue,
                };
                let parameter = constraints.entry((i, bond)).or_insert_with(|| {
                    Arc::new(ConstraintParameter {
                        source: source.clone(),
                        distance,
                    })
                });
                result.constraints.push(ParameterAssignment {
                    atoms: atoms.map(qualify),
                    parameter: Arc::clone(parameter),
                });
            }
            for (atom, &charge) in a.molecule.atom_ids().zip(charges.charges.value()) {
                let dense = topology
                    .atom_index(qualify(atom))
                    .ok_or_else(|| {
                        Error::new(
                            ErrorKind::Chemistry,
                            format!(
                                "Parameterized {} is absent from the topology.",
                                qualify(atom)
                            ),
                        )
                    })?
                    .index();
                atom_vdw[dense] = Some(Arc::clone(&vdw[a.vdw[&[atom]]]));
                atom_charges[dense] = charge;
            }
            result.charge_sources.push(charges.source.clone());
            for start in a.molecule.atom_ids() {
                let mut queue = VecDeque::from([(start, 0)]);
                let mut visited = BTreeSet::from([start]);
                while let Some((at, depth)) = queue.pop_front() {
                    if depth == 3 {
                        continue;
                    }
                    for next in a
                        .molecule
                        .neighbors(at)
                        .expect("atom IDs come from this molecule")
                    {
                        if visited.insert(next) {
                            queue.push_back((next, depth + 1));
                            if start < next {
                                result.exceptions.push(PairException {
                                    atoms: [qualify(start), qualify(next)],
                                    vdw_scale: self.settings.vdw_scales[depth],
                                    electrostatics_scale: self.settings.electrostatics_scales
                                        [depth],
                                });
                            }
                        }
                    }
                }
            }
        }
        if let Some(dense) = atom_vdw.iter().position(Option::is_none) {
            // Name every such atom of the first affected definition.
            let instance = topology.atom_ids()[dense].instance();
            let definition = topology
                .instance(instance)
                .expect("topology atoms belong to its instances")
                .definition_id();
            let atoms: Vec<_> = topology
                .atom_ids()
                .iter()
                .zip(&atom_vdw)
                .filter(|(id, parameter)| id.instance() == instance && parameter.is_none())
                .map(|(id, _)| id.atom())
                .collect();
            return Err(Error::new(
                ErrorKind::Unparameterized,
                format!(
                    "{} {} no vdW parameter.",
                    capitalized(&atom_list(&atoms)),
                    if atoms.len() == 1 { "has" } else { "have" }
                ),
            )
            .in_definition(definition)
            .with_atoms(atoms));
        }
        result.vdw = atom_vdw.into_iter().flatten().collect();
        result.charges = Quantity::new(atom_charges, result.charges.unit());
        Ok((result, unassigned))
    }
    fn charges(
        &self,
        molecule: &Molecule,
        fallback: impl FnOnce(&Molecule) -> Result<ChargeAssignment>,
    ) -> Result<ChargeAssignment> {
        let target = PreparedTarget::new(molecule);
        let options = options(molecule.atom_count());
        let mut charges = BTreeMap::new();
        let mut sources = BTreeMap::new();
        for rule in &self.library {
            let name = parameter_name(rule.parameter.identity());
            for tuple in TaggedQuery::new(&rule.query)
                .map_err(|e| matching(&name, e))?
                .find_matches(&target, options, TupleMode::Distinct)
                .map_err(|e| matching(&name, e))?
            {
                for (atom, q) in tuple.into_iter().zip(&rule.parameter.charges) {
                    charges.insert(atom, *q);
                    sources.insert(atom, rule.parameter.source.id.clone());
                }
            }
        }
        if charges.len() == molecule.atom_count() {
            let values = molecule.atom_ids().map(|a| charges[&a]).collect::<Vec<_>>();
            if (values.iter().sum::<f64>() - molecule.formal_charge() as f64).abs() > 1e-6 {
                return Err(Error::new(
                    ErrorKind::Charges,
                    format!(
                        "The library charges sum to {:.6} e, not to the formal charge {} e.",
                        values.iter().sum::<f64>(),
                        molecule.formal_charge()
                    ),
                ));
            }
            return Ok(ChargeAssignment {
                charges: Quantity::new(values, ELEMENTARY_CHARGE),
                source: ChargeSource::Library {
                    parameter_ids: sources
                        .into_values()
                        .collect::<BTreeSet<_>>()
                        .into_iter()
                        .collect(),
                },
            });
        }
        fallback(molecule)
    }
}

fn shared<P: Clone>(rules: &[Rule<P>]) -> Vec<Arc<P>> {
    rules
        .iter()
        .map(|rule| Arc::new(rule.parameter.clone()))
        .collect()
}

/// The handler's interactions that no rule matches. Fails naming every atom
/// of the matches with invalid connectivity.
fn missing<const N: usize>(
    noun: &str,
    parameter: &str,
    expected: &BTreeSet<[AtomId; N]>,
    actual: &BTreeMap<[AtomId; N], usize>,
) -> Result<Vec<[AtomId; N]>> {
    let invalid: Vec<_> = actual
        .keys()
        .filter(|atoms| !expected.contains(*atoms))
        .collect();
    if let Some(first) = invalid.first() {
        let error = Error::new(
            ErrorKind::ForceField,
            format!(
                "{} match {} {parameter} parameter but do not form {} {noun}.",
                capitalized(&atom_list(&first[..])),
                article(parameter),
                article(noun)
            ),
        );
        return Err(error.with_atoms(invalid.into_iter().flatten().copied()));
    }
    let missing = expected.iter().filter(|a| !actual.contains_key(*a));
    Ok(missing.copied().collect())
}

impl UnassignedInteractions<AtomId> {
    /// Fails naming every atom of the first handler that left interactions
    /// unassigned; with `partially`, only for the atoms' vdW parameters.
    fn check(&self, partially: bool) -> Result<()> {
        if !partially {
            require("bond", "bond", &self.bonds)?;
            require("angle", "angle", &self.angles)?;
            require("proper torsion", "proper torsion", &self.proper_torsions)?;
        }
        require("atom", "vdW", &self.vdw)
    }
}

fn require<const N: usize>(noun: &str, parameter: &str, missing: &[[AtomId; N]]) -> Result<()> {
    let detail = match missing {
        [] => return Ok(()),
        [only] => format!(
            "The {noun} of {} has no {parameter} parameter.",
            atom_list(only)
        ),
        [first, ..] => format!(
            "{} {noun}s have no {parameter} parameter. The first involves {}.",
            missing.len(),
            atom_list(first)
        ),
    };
    let error = Error::new(ErrorKind::Unparameterized, detail);
    Err(error.with_atoms(missing.iter().flatten().copied()))
}

#[cfg(test)]
mod tests;
