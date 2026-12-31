use crate::openff::{
    offxml::{parameter_name, ForceField, Rule, Sourced},
    parameters::*,
    ChargeAssignment, LibraryCharges, Result, NAGL,
};
use crate::{ForceFieldError, ForceFieldErrorKind};
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::{
    charges::{ChargeModel, PartialCharges},
    diagnostics::{ChemistryError, ChemistryErrorKind},
    perception::aromaticity::{self, AromaticityModel, AromaticityOptions},
    perception::{prepare, PreparationPolicy},
    substructure::{PreparedTarget, SubstructureMatchOptions, TaggedQuery, TupleMode},
};
use kekule_core::topology::{AtomIndex, Molecule, RepeatedSeparation, Topology};

use std::{
    collections::{BTreeMap, BTreeSet, VecDeque},
    sync::Arc,
};

/// How [`ForceField::parameterize`] assigns partial charges.
///
/// `&model` converts into [`ChargeMethod::Model`] for any
/// [`ChargeModel`], such as a `kekule_nagl::NaglModel`.
#[derive(Clone, Copy)]
pub enum ChargeMethod<'a> {
    /// Complete LibraryCharges coverage of a molecule, otherwise the model's
    /// charges for it.
    ///
    /// The model charges each unique molecule on its own, as given. If
    /// the force field declares a NAGL model, NAGL charges (named
    /// `openff.nagl`) must have that model's
    /// [ID](super::DeclaredChargeModel::model_id); charges of any other
    /// model are used as the caller chose them.
    Model(&'a dyn ChargeModel),
    /// These charges for every atom, also those that LibraryCharges cover.
    /// They must be charges of a topology with the
    /// [same layout](Topology::shares_layout) as the parameterized one.
    Supplied(&'a PartialCharges),
    /// Complete LibraryCharges only; no model is needed. Every molecule must
    /// be fully covered with charges that conserve its formal charge.
    LibraryOnly,
}

impl<'a, M: ChargeModel> From<&'a M> for ChargeMethod<'a> {
    fn from(model: &'a M) -> Self {
        Self::Model(model)
    }
}

impl std::fmt::Debug for ChargeMethod<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Model(model) => f.debug_tuple("Model").field(&model.name()).finish(),
            Self::Supplied(charges) => f.debug_tuple("Supplied").field(charges).finish(),
            Self::LibraryOnly => f.write_str("LibraryOnly"),
        }
    }
}

/// The private copy that parameterization reads, prepared as OpenFF NAGL
/// reads a molecule that RDKit sanitized. Its atom `k` is the molecule's
/// atom `k`, and failures name the molecule's topology indices.
fn prepared(molecule: Molecule<'_>) -> Result<(Topology, Perception)> {
    let policy = PreparationPolicy {
        pnictogen_separation: Some(RepeatedSeparation::LikeRdkit),
        radicals_rejected: true,
        ..PreparationPolicy::default()
    };
    prepare(molecule, policy).map_err(|error| {
        let atoms = match error.kind() {
            ChemistryErrorKind::ImplicitHydrogens(atoms) | ChemistryErrorKind::Radicals(atoms) => {
                atoms.to_vec()
            }
            _ => return ForceFieldError::chemistry("Cannot prepare the molecule.", error),
        };
        // The failure displays transparently, so the wrapper keeps its cause.
        ForceFieldError::new(ForceFieldErrorKind::UnsupportedMolecule, &error)
            .with_shared_source(error.shared_source())
            .with_atoms(atoms)
    })
}

/// A failure to match the tagged pattern that `pattern` names, such as
/// `parameter "b1"`: invalid tags are a force-field defect, an exceeded
/// search bound a resource limit, and anything else an underlying matching
/// failure.
pub(crate) fn matching(pattern: &str, error: ChemistryError) -> ForceFieldError {
    let kind = match error.kind() {
        ChemistryErrorKind::SubstructureLimit { limit, .. } => ForceFieldErrorKind::Limit(*limit),
        ChemistryErrorKind::MissingTags
        | ChemistryErrorKind::ZeroTag
        | ChemistryErrorKind::DuplicateTag(_) => ForceFieldErrorKind::ForceField,
        _ => ForceFieldErrorKind::Chemistry,
    };
    ForceFieldError::caused(
        kind,
        format!("Cannot match the SMIRKS pattern of {pattern}."),
        error,
    )
}

/// Search bounds for one SMIRKS rule on a molecule of `atoms` atoms.
///
/// Every bound grows linearly with the molecule, so no molecule is too large
/// to parameterize; the floors and per-atom factors only stop a pathological
/// pattern whose matches grow faster than the molecule.
pub(crate) fn options(atoms: usize) -> SubstructureMatchOptions {
    SubstructureMatchOptions {
        max_matches: 1_000_000_usize.max(atoms.saturating_mul(64)),
        max_search_states: 10_000_000_usize.max(atoms.saturating_mul(1_000)),
        max_candidate_pairs: 16_000_000_usize.max(atoms.saturating_mul(64)),
        uniquify: false,
        ..SubstructureMatchOptions::default()
    }
}
fn ordered<const N: usize>(mut a: [AtomIndex; N]) -> [AtomIndex; N] {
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
) -> Result<BTreeMap<[AtomIndex; N], usize>> {
    let mut map = BTreeMap::new();
    for (i, rule) in rules.iter().enumerate() {
        let name = parameter_name(rule.parameter.identity());
        let query = TaggedQuery::new(&rule.query).map_err(|e| matching(&name, e))?;
        for tuple in query
            .find_matches(target, options, TupleMode::Distinct)
            .map_err(|e| matching(&name, e))?
        {
            let mut atoms: [AtomIndex; N] = tuple.try_into().map_err(|_| {
                ForceFieldError::new(
                    ForceFieldErrorKind::ForceField,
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
/// The rules matched on one molecule's prepared copy, in the copy's atom
/// indices.
struct Assigned {
    molecule: Topology,
    perception: Perception,
    /// The source topology's atom for each copy atom, which failures name.
    atoms: Vec<AtomIndex>,
    bonds: BTreeMap<[AtomIndex; 2], usize>,
    angles: BTreeMap<[AtomIndex; 3], usize>,
    propers: BTreeMap<[AtomIndex; 4], usize>,
    impropers: BTreeMap<[AtomIndex; 4], usize>,
    constraints: BTreeMap<[AtomIndex; 2], usize>,
    vdw: BTreeMap<[AtomIndex; 1], usize>,
    unassigned: UnassignedInteractions<AtomIndex>,
}
impl ForceField {
    /// The rules of each handler, and the interactions without one.
    fn assign(&self, input: Molecule<'_>) -> Result<Assigned> {
        let (molecule, mut perception) = prepared(input)?;
        aromaticity::perceive_aromaticity(
            &molecule,
            &mut perception,
            AromaticityOptions {
                model: AromaticityModel::Mdl,
                ..AromaticityOptions::default()
            },
        )
        .map_err(|e| {
            ForceFieldError::chemistry("Cannot perceive the aromaticity of the molecule.", e)
        })?;
        let perceived =
            Perceived::new(&molecule, &perception).expect("the perception is of this copy");
        let target = PreparedTarget::new(perceived);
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
            perception,
            atoms: input.atoms().to_vec(),
        };
        let m = &assigned.molecule;
        let names = assigned.atoms.as_slice();
        let named = |atoms: &[AtomIndex]| -> Vec<AtomIndex> {
            atoms.iter().map(|atom| names[atom.index()]).collect()
        };
        let bonds = m
            .bonds()
            .map(|(_, b)| ordered([b.a(), b.b()]))
            .collect::<BTreeSet<_>>();
        let mut angles = BTreeSet::new();
        let mut propers = BTreeSet::new();
        for center in m.atom_ids() {
            let neighbors = m
                .neighbors(center)
                .expect("atom indices come from this topology")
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
                .expect("atom indices come from this topology")
                .filter(|a| *a != b.b())
            {
                for d in m
                    .neighbors(b.b())
                    .expect("atom indices come from this topology")
                    .filter(|d| *d != b.a() && *d != a)
                {
                    propers.insert(ordered([a, b.a(), b.b(), d]));
                }
            }
        }
        let atoms = m.atom_ids().map(|a| [a]).collect();
        let unassigned = UnassignedInteractions {
            bonds: missing("bond", "bond", &bonds, &assigned.bonds, names)?,
            angles: missing("angle", "angle", &angles, &assigned.angles, names)?,
            proper_torsions: missing(
                "proper torsion",
                "proper torsion",
                &propers,
                &assigned.propers,
                names,
            )?,
            vdw: missing("atom", "vdW", &atoms, &assigned.vdw, names)?,
        };
        for atoms in assigned.impropers.keys() {
            for i in [0, 2, 3] {
                if m.bond_between(atoms[1], atoms[i]).is_none() {
                    return Err(ForceFieldError::new(
                        ForceFieldErrorKind::ForceField,
                        format!(
                            "{} match an improper torsion parameter but are not bonded \
                             around a central atom.",
                            atom_phrase(&named(atoms), true)
                        ),
                    )
                    .with_atoms(named(atoms)));
                }
            }
        }
        for (pair, &rule) in &assigned.constraints {
            if !bonds.contains(pair) && self.constraints[rule].parameter.1.is_none() {
                return Err(ForceFieldError::new(
                    ForceFieldErrorKind::ForceField,
                    format!(
                        "Constraint {} has no distance for the unbonded {}.",
                        parameter_name(self.constraints[rule].parameter.identity()),
                        atom_phrase(&named(pair), false)
                    ),
                )
                .with_atoms(named(pair)));
            }
        }
        assigned.unassigned = unassigned;
        Ok(assigned)
    }
    /// Assign ordered SMIRKS rules using last-match-wins precedence, without charges.
    ///
    /// Interactions that match no rule are not an error here:
    /// [`MoleculeLabels::unassigned`] lists them beside the labels of all others.
    /// Labels and failures name atoms by their indices in the molecule's
    /// topology.
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule_mm::openff::ForceField;
    ///
    /// // Rosemary has no parameters for boron.
    /// let borane = smiles::read("[H]C([H])([H])B([H])[H]", &Default::default())?.topology;
    /// let molecule = borane.molecule(0).unwrap();
    /// let labels = ForceField::rosemary()?.label_molecule(molecule)?;
    /// assert_eq!(labels.bonds.len(), 3);
    /// assert_eq!(labels.unassigned.bonds.len(), 3);
    /// assert_eq!(labels.unassigned.vdw.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`ForceFieldErrorKind::UnsupportedMolecule`] if the molecule has implicit
    ///   hydrogens or radicals.
    /// - [`ForceFieldErrorKind::ForceField`] if a rule matches invalid connectivity or a
    ///   nonbonded constraint has no explicit distance.
    /// - [`ForceFieldErrorKind::Limit`] if a bounded match search exceeds its
    ///   limit, and [`ForceFieldErrorKind::Chemistry`] if perception or matching fails.
    pub fn label_molecule(&self, molecule: Molecule<'_>) -> Result<MoleculeLabels> {
        let a = self.assign(molecule)?;
        // The molecule's atoms ascend, so naming them keeps every key's order.
        let name = |atom: AtomIndex| a.atoms[atom.index()];
        let mut unassigned = UnassignedInteractions::default();
        unassigned.extend(&a.unassigned, name);
        Ok(MoleculeLabels {
            bonds: a
                .bonds
                .iter()
                .map(|(k, i)| (k.map(name), self.bonds[*i].parameter.source.clone()))
                .collect(),
            angles: a
                .angles
                .iter()
                .map(|(k, i)| (k.map(name), self.angles[*i].parameter.source.clone()))
                .collect(),
            proper_torsions: a
                .propers
                .iter()
                .map(|(k, i)| (k.map(name), self.propers[*i].parameter.source.clone()))
                .collect(),
            improper_torsions: a
                .impropers
                .iter()
                .map(|(k, i)| (k.map(name), self.impropers[*i].parameter.source.clone()))
                .collect(),
            constraints: a
                .constraints
                .iter()
                .map(|(k, i)| (k.map(name), self.constraints[*i].parameter.0.clone()))
                .collect(),
            vdw: a
                .vdw
                .iter()
                .map(|(k, i)| (k.map(name), self.vdw[*i].parameter.source.clone()))
                .collect(),
            unassigned,
        })
    }

    /// Parameterizes every molecule of `topology`, assigning charges with
    /// `charges` (`&model`, [`ChargeMethod::Supplied`] or
    /// [`ChargeMethod::LibraryOnly`]).
    ///
    /// Each unique molecule ([`Topology::unique_molecules`]) is parameterized
    /// once, on its first molecule, and its terms are repeated for every
    /// molecule equal to it. The result retains this exact topology snapshot.
    /// Hydrogens must already be explicit. Errors publish no partial result,
    /// and failures inside one molecule name it and its atoms by their
    /// topology indices.
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule_mm::openff::{ChargeMethod, ForceField, LibraryCharges};
    ///
    /// // A minimal water force field whose LibraryCharges need no model.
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
    /// let topology = smiles::read("[H]O[H].[H]O[H]", &Default::default())?.topology;
    /// let parameters = force_field.parameterize(topology, ChargeMethod::LibraryOnly)?;
    /// assert_eq!(parameters.bonds().len(), 4);
    /// assert_eq!(parameters.angles().len(), 2);
    /// assert_eq!(parameters.charges(), &[0.5, -1.0, 0.5, 0.5, -1.0, 0.5]);
    /// for origin in parameters.charge_origins() {
    ///     assert_eq!(origin.detail::<LibraryCharges>().unwrap().parameter_ids(), ["q"]);
    /// }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`ForceFieldErrorKind::ModelMismatch`] if the model's NAGL charges are
    ///   not those of the model the NAGLCharges handler declares.
    /// - [`ForceFieldErrorKind::Charges`] if charges cannot be assigned: the model
    ///   fails, with its [`ChemistryError`] as the source, supplied charges are for another topology, or
    ///   [`ChargeMethod::LibraryOnly`] lacks complete library coverage.
    /// - [`ForceFieldErrorKind::Unparameterized`] if a bond, angle, proper torsion or
    ///   atom matches no rule; [`Self::parameterize_partially`] leaves out
    ///   such bonds, angles and torsions instead.
    /// - Any error of [`Self::label_molecule`] for one molecule, which
    ///   [`ForceFieldError::molecule`] names, as it names the molecule the model
    ///   fails to charge.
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
    /// ```
    /// use kekule::smiles;
    /// use kekule_nagl::NaglModel;
    /// use kekule_mm::openff::ForceField;
    ///
    /// // A chain that ends at an aldehyde with a hydrogen missing.
    /// let topology = smiles::read("[H]N([H])C([H])([H])[C+]=O", &Default::default())?.topology;
    /// let model = NaglModel::ash()?;
    /// let rosemary = ForceField::rosemary()?;
    /// assert!(rosemary.parameterize(topology.clone(), &model).is_err());
    /// let (parameters, unassigned) = rosemary.parameterize_partially(topology, &model)?;
    /// assert!(!parameters.bonds().is_empty());
    /// assert!(!unassigned.is_empty() && unassigned.vdw.is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Self::parameterize`], with [`ForceFieldErrorKind::Unparameterized`] only
    /// for atoms without a vdW parameter.
    pub fn parameterize_partially<'a>(
        &self,
        topology: impl Into<Arc<Topology>>,
        charges: impl Into<ChargeMethod<'a>>,
    ) -> Result<(ParameterizedTopology, UnassignedInteractions<AtomIndex>)> {
        self.parameterize_as(topology.into(), charges.into(), true)
    }

    fn parameterize_as(
        &self,
        topology: Arc<Topology>,
        charges: ChargeMethod<'_>,
        partially: bool,
    ) -> Result<(ParameterizedTopology, UnassignedInteractions<AtomIndex>)> {
        if let ChargeMethod::Supplied(supplied) = charges {
            if !supplied.topology().shares_layout(&topology) {
                return Err(ForceFieldError::new(
                    ForceFieldErrorKind::Charges,
                    "The supplied charges are for another topology.",
                ));
            }
        }
        self.parameterize_with(topology, partially, charges)
    }

    fn parameterize_with(
        &self,
        topology: Arc<Topology>,
        partially: bool,
        method: ChargeMethod<'_>,
    ) -> Result<(ParameterizedTopology, UnassignedInteractions<AtomIndex>)> {
        let unique = topology.unique_molecules();
        let mut classes = Vec::with_capacity(unique.len());
        for class in unique.classes() {
            let index = class.representative();
            let representative = topology.molecule(index).expect("a class names a molecule");
            let parameterized = self.assign(representative).and_then(|assigned| {
                assigned.unassigned.check(partially, &assigned.atoms)?;
                let charges = self.molecule_charges(method, representative, &assigned)?;
                if let Some(charges) = charges
                    .as_ref()
                    .filter(|c| c.charges.len() != assigned.molecule.atom_count())
                {
                    let (charges, atoms) = (charges.charges.len(), assigned.molecule.atom_count());
                    let charge_count = format!(
                        "{charges} {}",
                        if charges == 1 { "charge" } else { "charges" }
                    );
                    let atom_count =
                        format!("{atoms} {}", if atoms == 1 { "atom" } else { "atoms" });
                    return Err(ForceFieldError::new(
                        ForceFieldErrorKind::Charges,
                        format!(
                            "The charge assignment has {} for {}.",
                            charge_count, atom_count
                        ),
                    ));
                }
                Ok((assigned, charges))
            });
            classes.push(parameterized.map_err(|e| e.in_molecule(index))?);
        }
        let mut result = ParameterizedTopology {
            topology: topology.clone(),
            bonds: vec![],
            angles: vec![],
            propers: vec![],
            impropers: vec![],
            constraints: vec![],
            vdw: vec![],
            charges: Vec::new(),
            charge_origins: vec![],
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
        // Atom parameters follow atom order, which need not keep molecules
        // contiguous; terms follow molecule order.
        let mut atom_vdw = vec![None; topology.atom_count()];
        let mut members = vec![None; topology.molecule_count()];
        for (class, unique_molecule) in unique.classes().iter().enumerate() {
            for member in unique_molecule.members() {
                members[member.molecule()] = Some((class, member));
            }
        }
        for member in members {
            let (class, member) = member.expect("every molecule is a member of one class");
            let (a, charges) = &classes[class];
            let qualify = |atom: AtomIndex| member.atoms()[atom.index()];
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
            let mut around = BTreeMap::<[AtomIndex; 2], usize>::new();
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
            for atom in a.molecule.atom_ids() {
                atom_vdw[qualify(atom).index()] = Some(Arc::clone(&vdw[a.vdw[&[atom]]]));
            }
            if let Some(charges) = charges {
                result.charge_origins.push(charges.origin.clone());
            }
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
                        .expect("atom indices come from this topology")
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
        // `check` gave every atom of every class a vdW parameter.
        result.vdw = atom_vdw
            .into_iter()
            .map(|parameter| parameter.expect("every atom has a vdW parameter"))
            .collect();
        if let ChargeMethod::Supplied(supplied) = method {
            result.charges = supplied.charges().to_vec();
            result.charge_origins = supplied.origins().to_vec();
        } else {
            let charges: Vec<&[f64]> = classes
                .iter()
                .map(|(_, charges)| match charges {
                    Some(charges) => charges.charges.as_slice(),
                    None => unreachable!("every method but supplied charges charges molecules"),
                })
                .collect();
            let values = unique
                .expand_atom_values(&topology, &charges)
                .expect("every class has one charge per atom");
            result.charges = values;
        }
        Ok((result, unassigned))
    }

    /// The charges of one molecule, `None` for supplied charges, which
    /// replace them all: complete library charges, otherwise the model's.
    fn molecule_charges(
        &self,
        method: ChargeMethod<'_>,
        molecule: Molecule<'_>,
        assigned: &Assigned,
    ) -> Result<Option<ChargeAssignment>> {
        let model = match method {
            ChargeMethod::Supplied(_) => return Ok(None),
            ChargeMethod::Model(model) => Some(model),
            ChargeMethod::LibraryOnly => None,
        };
        let perceived = Perceived::new(&assigned.molecule, &assigned.perception)
            .expect("the perception is of this copy");
        if let Some(charges) = self.library_charges(perceived)? {
            return Ok(Some(charges));
        }
        let Some(model) = model else {
            return Err(ForceFieldError::new(
                ForceFieldErrorKind::Charges,
                "The library charges do not cover every atom of the molecule.",
            ));
        };
        let charges = kekule_chem::charges::assign_molecule(model, molecule).map_err(|e| {
            ForceFieldError::caused(
                ForceFieldErrorKind::Charges,
                format!(
                    "The charge model {} cannot charge the molecule.",
                    model.name()
                ),
                e,
            )
        })?;
        let (charges, origin) = charges.into_parts();
        if let Some(declared) = &self.charge_model {
            if origin.model() == &NAGL && origin.model_id() != Some(declared.model_id()) {
                return Err(ForceFieldError::new(
                    ForceFieldErrorKind::ModelMismatch,
                    format!(
                        "The force field requires NAGL model {:?}. The charges are from {:?}.",
                        declared.model_id(),
                        origin.model_id().unwrap_or("an unnamed model")
                    ),
                ));
            }
        }
        Ok(Some(ChargeAssignment { charges, origin }))
    }
    /// Complete library charges of a prepared molecule, or `None` if the
    /// rules leave an atom uncharged.
    fn library_charges(&self, molecule: Perceived<'_>) -> Result<Option<ChargeAssignment>> {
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
                return Err(ForceFieldError::new(
                    ForceFieldErrorKind::Charges,
                    format!(
                        "The library charges sum to {:.6} e, not to the formal charge {} e.",
                        values.iter().sum::<f64>(),
                        molecule.formal_charge()
                    ),
                ));
            }
            let parameter_ids = sources.into_values().collect::<BTreeSet<_>>();
            return Ok(Some(ChargeAssignment {
                charges: values,
                origin: LibraryCharges::origin(parameter_ids.into_iter().collect()),
            }));
        }
        Ok(None)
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
    expected: &BTreeSet<[AtomIndex; N]>,
    actual: &BTreeMap<[AtomIndex; N], usize>,
    names: &[AtomIndex],
) -> Result<Vec<[AtomIndex; N]>> {
    let name = |atom: &AtomIndex| names[atom.index()];
    let invalid: Vec<_> = actual
        .keys()
        .filter(|atoms| !expected.contains(*atoms))
        .collect();
    if let Some(first) = invalid.first() {
        let article = |noun: &str| {
            if noun.starts_with(['a', 'e', 'i', 'o', 'u']) {
                "an"
            } else {
                "a"
            }
        };
        let error = ForceFieldError::new(
            ForceFieldErrorKind::ForceField,
            format!(
                "{} match {} {parameter} parameter but do not form {} {noun}.",
                atom_phrase(&first.map(|atom| name(&atom)), true),
                article(parameter),
                article(noun)
            ),
        );
        return Err(error.with_atoms(invalid.into_iter().flatten().map(name)));
    }
    let missing = expected.iter().filter(|a| !actual.contains_key(*a));
    Ok(missing.copied().collect())
}

impl UnassignedInteractions<AtomIndex> {
    /// Fails naming every atom of the first handler that left interactions
    /// unassigned, by its name in `names`; with `partially`, only for the
    /// atoms' vdW parameters.
    fn check(&self, partially: bool, names: &[AtomIndex]) -> Result<()> {
        if !partially {
            require("bond", "bond", &self.bonds, names)?;
            require("angle", "angle", &self.angles, names)?;
            require(
                "proper torsion",
                "proper torsion",
                &self.proper_torsions,
                names,
            )?;
        }
        require("atom", "vdW", &self.vdw, names)
    }
}

fn require<const N: usize>(
    noun: &str,
    parameter: &str,
    missing: &[[AtomIndex; N]],
    names: &[AtomIndex],
) -> Result<()> {
    let named = |atoms: &[AtomIndex; N]| atoms.map(|atom| names[atom.index()]);
    let detail = match missing {
        [] => return Ok(()),
        [only] => format!(
            "The {noun} of {} has no {parameter} parameter.",
            atom_phrase(&named(only), false)
        ),
        [first, ..] => format!(
            "{} {noun}s have no {parameter} parameter. The first involves {}.",
            missing.len(),
            atom_phrase(&named(first), false)
        ),
    };
    let error = ForceFieldError::new(ForceFieldErrorKind::Unparameterized, detail);
    Err(error.with_atoms(missing.iter().flat_map(named)))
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
