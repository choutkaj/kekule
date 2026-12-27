//! The components of a record while the steps change them, and the result.
use std::collections::{BTreeMap, BTreeSet};

use super::charges::{neutralize, reionize};
use super::error::StandardizationError;
use super::fragments::{keep_largest_fragment, remove_salts_and_solvents};
use super::normalize::{normalize, NormalizationRule};
use super::options::{StandardizationOptions, StandardizationStep};
use crate::algorithms::{
    canonical_atom_ranking, perceive_aromaticity, perceive_rings, perceive_valence,
    remove_hydrogens_keeping, AromaticityOptions, PerceptionError, RingPerceptionOptions,
    ValenceOptions,
};
use crate::bond_orders::hydrogen_declaration;
use crate::io::localize_source_aromatic_bonds;
use crate::io::smiles::{self, SmilesWriteOptions};
use crate::molecule::valence_model::explicit_valence;
use crate::molecule::{
    AromaticityModel, Atom, AtomId, BondId, BondOrder, Element, ImplicitHydrogens, Molecule,
    StereoElement, StereoElementKind, ValenceModel, ValenceValidation,
};
use crate::query::QueryGraph;
use crate::substructure::{PreparedTarget, SubstructureMatchOptions};

/// An atom of one of the molecules given to [`standardize`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct MixtureAtom {
    molecule: usize,
    atom: AtomId,
}

impl MixtureAtom {
    /// The index of its molecule among those given.
    pub const fn molecule(&self) -> usize {
        self.molecule
    }

    /// The atom.
    pub const fn atom(&self) -> AtomId {
        self.atom
    }
}

/// Something [`standardize`] did, in terms of the molecules it was given.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StandardizationChange {
    /// A functional group was rewritten.
    Normalized {
        /// By this rule.
        rule: NormalizationRule,
        /// The group's atoms, in the order of the rule's pattern.
        atoms: Vec<MixtureAtom>,
    },
    /// A bare atom of an element that forms ions was given its charge.
    ChargeCorrected {
        /// The atom.
        atom: MixtureAtom,
        /// Its new charge.
        charge: i8,
    },
    /// An acid lost a proton to balance corrected charges.
    Ionized {
        /// The atom that held the proton.
        atom: MixtureAtom,
        /// The acidic group.
        group: &'static str,
    },
    /// A proton moved from an acid to the conjugate base of a weaker one.
    ProtonMoved {
        /// The atom that lost it.
        from: MixtureAtom,
        /// The acidic group it left.
        from_group: &'static str,
        /// The atom that gained it.
        to: MixtureAtom,
        /// The acidic group it made.
        to_group: &'static str,
    },
    /// Hydrogens were added to or removed from a charged atom.
    Neutralized {
        /// The atom.
        atom: MixtureAtom,
        /// Its charge before.
        from_charge: i8,
        /// Its charge after.
        to_charge: i8,
        /// The hydrogens it gained, negative for those it lost.
        hydrogens: i8,
    },
    /// A component was removed.
    Removed {
        /// Its index among the molecules given.
        molecule: usize,
        /// The salt or solvent it was recognized as, or `None` when a larger
        /// component was kept.
        name: Option<&'static str>,
    },
    /// A change left a stereo label without meaning, and it was removed.
    StereoCleared {
        /// The labelled center, or the ends of the labelled bond.
        atoms: Vec<MixtureAtom>,
    },
}

/// A component that [`standardize`] kept.
#[derive(Debug, Clone)]
pub struct StandardizedMolecule {
    source: usize,
    molecule: Molecule,
    atom_map: Vec<Option<AtomId>>,
}

impl StandardizedMolecule {
    /// The index of the molecule it was made from.
    pub const fn source(&self) -> usize {
        self.source
    }

    /// The molecule. It carries no perception when a step changed it.
    pub const fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Takes the molecule out of the report.
    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// The atom of the source molecule of each atom of [`Self::molecule`], by
    /// atom index. `None` is an added hydrogen atom.
    pub fn atom_map(&self) -> &[Option<AtomId>] {
        &self.atom_map
    }
}

/// The result of [`standardize`].
#[derive(Debug, Clone)]
pub struct Standardization {
    molecules: Vec<StandardizedMolecule>,
    changes: Vec<StandardizationChange>,
}

impl Standardization {
    /// The components kept, in input order.
    pub fn molecules(&self) -> &[StandardizedMolecule] {
        &self.molecules
    }

    /// Takes the components out of the report.
    pub fn into_molecules(self) -> Vec<StandardizedMolecule> {
        self.molecules
    }

    /// Everything that was changed, in order. Empty when the input was
    /// standard already.
    pub fn changes(&self) -> &[StandardizationChange] {
        &self.changes
    }
}

/// Standardizes the components of one record, such as those
/// [`crate::smiles::to_molecules`] gives for a salt.
///
/// The components are treated together: a proton may move between them, and
/// the charge that neutralizing balances is that of all. The result does not
/// depend on installed perception. Hydrogen atoms are added and removed as
/// atoms in a molecule that states all its hydrogens so, and otherwise as
/// implicit hydrogens.
///
/// # Errors
///
/// - [`StandardizationError::Perception`] when a molecule cannot be
///   perceived.
/// - [`StandardizationError::Match`] when matching a rule exceeds the
///   default limits of substructure search.
/// - [`StandardizationError::Publication`] when a changed molecule cannot be
///   published.
pub fn standardize(
    molecules: &[Molecule],
    options: &StandardizationOptions,
) -> Result<Standardization, StandardizationError> {
    let mut mixture = Mixture::new(molecules)?;
    for step in options.steps() {
        match step {
            StandardizationStep::Normalize => normalize(&mut mixture)?,
            StandardizationStep::Reionize => reionize(&mut mixture)?,
            StandardizationStep::RemoveSaltsAndSolvents => {
                remove_salts_and_solvents(&mut mixture)?;
            }
            StandardizationStep::KeepLargestFragment => {
                keep_largest_fragment(&mut mixture, options.prefer_organic());
            }
            StandardizationStep::Neutralize => neutralize(&mut mixture, options)?,
        }
    }
    let kept = mixture.parts.into_iter().map(|part| StandardizedMolecule {
        molecule: if part.changed {
            let mut molecule = part.molecule;
            molecule.clear_perception();
            molecule
        } else {
            molecules[part.source].clone()
        },
        source: part.source,
        atom_map: part.atom_map,
    });
    Ok(Standardization {
        molecules: kept.collect(),
        changes: mixture.changes,
    })
}

/// A component with the perception the rules match on.
#[derive(Debug, Clone)]
pub(super) struct Part {
    pub(super) source: usize,
    pub(super) molecule: Molecule,
    atom_map: Vec<Option<AtomId>>,
    changed: bool,
}

/// An atom of a [`Mixture`], by the index of its part.
pub(super) type Site = (usize, AtomId);

#[derive(Debug)]
pub(super) struct Mixture {
    pub(super) parts: Vec<Part>,
    pub(super) changes: Vec<StandardizationChange>,
}

impl Mixture {
    fn new(molecules: &[Molecule]) -> Result<Self, StandardizationError> {
        let parts = (molecules.iter().enumerate())
            .map(|(source, molecule)| {
                let mut molecule = molecule.clone();
                perceive(&mut molecule, source)?;
                Ok(Part {
                    source,
                    atom_map: molecule.atom_ids().map(Some).collect(),
                    molecule,
                    changed: false,
                })
            })
            .collect::<Result<_, _>>()?;
        Ok(Self {
            parts,
            changes: Vec::new(),
        })
    }

    pub(super) fn atom(&self, (part, atom): Site) -> MixtureAtom {
        self.parts[part].input_atom(atom)
    }

    /// Where an atom of the input is now.
    pub(super) fn site(&self, atom: MixtureAtom) -> Site {
        let part = (self.parts.iter())
            .position(|part| part.source == atom.molecule)
            .expect("the component is kept");
        let place = (self.parts[part].atom_map.iter())
            .position(|mapped| *mapped == Some(atom.atom))
            .expect("the atom is kept");
        (part, AtomId::new(place as u32))
    }

    /// Applies an edit to a part and records it as `change`, with the stereo
    /// it clears.
    pub(super) fn apply(
        &mut self,
        part: usize,
        edit: &Edit,
        change: impl IntoIterator<Item = StandardizationChange>,
    ) -> Result<(), StandardizationError> {
        let edited = self.parts[part]
            .edited(edit)?
            .expect("only aromatic rules need a new Kekulé form");
        self.changes.extend(change);
        self.changes.extend(edited.cleared);
        self.parts[part] = edited.part;
        Ok(())
    }

    /// Orders atoms by the canonical SMILES of their component, then by
    /// canonical rank, so that a choice among them does not depend on the
    /// order of the input.
    pub(super) fn sort_canonically(&self, sites: &mut [Site]) {
        if sites.len() < 2 {
            return;
        }
        let several = sites.iter().any(|site| site.0 != sites[0].0);
        let parts = sites.iter().map(|site| site.0).collect::<BTreeSet<_>>();
        let keys = (parts.into_iter())
            .map(|part| {
                let text = if several {
                    self.parts[part].canonical_smiles()
                } else {
                    None
                };
                (part, (text, self.parts[part].ranks()))
            })
            .collect::<BTreeMap<_, _>>();
        sites.sort_by_key(|&(part, atom)| {
            let (text, ranks) = &keys[&part];
            (text, ranks[atom.index()], part, atom)
        });
    }
}

/// What a step changes in one molecule.
#[derive(Debug, Default)]
pub(super) struct Edit {
    /// New charges.
    pub(super) charges: Vec<(AtomId, i8)>,
    /// New orders.
    pub(super) orders: Vec<(BondId, BondOrder)>,
    /// Hydrogens gained, or lost where negative.
    pub(super) hydrogens: Vec<(AtomId, i8)>,
    /// Atoms that lose their unpaired electrons.
    pub(super) quenched: Vec<AtomId>,
    /// Whether the aromatic bonds without a new order take a new Kekulé form.
    pub(super) kekulize: bool,
}

/// An edited part and the stereo labels it lost.
pub(super) struct Edited {
    pub(super) part: Part,
    pub(super) cleared: Vec<StandardizationChange>,
}

impl Part {
    fn input_atom(&self, atom: AtomId) -> MixtureAtom {
        MixtureAtom {
            molecule: self.source,
            atom: self.atom_map[atom.index()].expect("steps name atoms of the input"),
        }
    }

    pub(super) fn input_atoms(&self, atoms: &[AtomId]) -> Vec<MixtureAtom> {
        atoms.iter().map(|&atom| self.input_atom(atom)).collect()
    }

    pub(super) fn charge(&self, atom: AtomId) -> i8 {
        (self.molecule.atom(atom).expect("live atom")).formal_charge()
    }

    pub(super) fn has_charges(&self) -> bool {
        (self.molecule.atoms()).any(|(_, atom)| atom.formal_charge() != 0)
    }

    pub(super) fn hydrogens(&self, atom: AtomId) -> usize {
        (self.molecule.total_hydrogens(atom)).expect("valence is perceived")
    }

    /// Whether an atom is a hydrogen bonded to a heavy atom.
    pub(super) fn is_attached_hydrogen(&self, atom: AtomId) -> bool {
        let element = |atom| self.molecule.atom(atom).expect("live atom").element();
        element(atom) == Element::H
            && (self.molecule.incident_bonds(atom).into_iter().flatten())
                .any(|(_, bond)| element(bond.other_atom(atom)) != Element::H)
    }

    /// `None` for a molecule SMILES cannot state.
    pub(super) fn canonical_smiles(&self) -> Option<String> {
        let mut plain = self.molecule.clone();
        remove_hydrogens_keeping(&mut plain, &BTreeSet::new()).ok()?;
        perceive(&mut plain, self.source).ok()?;
        smiles::write(&plain, SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .ok()
    }

    /// The canonical rank of every atom, by index. A hydrogen atom that
    /// stands for a count has none and gets zero.
    fn ranks(&self) -> Vec<u32> {
        let mut plain = self.molecule.clone();
        let mut ranks = vec![0; self.molecule.atom_count()];
        let removal = remove_hydrogens_keeping(&mut plain, &BTreeSet::new());
        if perceive(&mut plain, self.source).is_err() {
            return ranks;
        }
        let ranking = canonical_atom_ranking(&plain);
        for (atom, rank) in ranks.iter_mut().enumerate() {
            let id = AtomId::new(atom as u32);
            let kept = match &removal {
                Ok(report) => report.correspondence().atom(id),
                Err(_) => Some(id),
            };
            *rank = kept.and_then(|kept| ranking.rank_of(kept)).unwrap_or(0);
        }
        ranks
    }

    /// Every match of a query, as the atom of each query atom. With `unique`,
    /// one of the matches that cover the same atoms.
    pub(super) fn matches(
        &self,
        query: &QueryGraph,
        unique: bool,
    ) -> Result<Vec<Vec<AtomId>>, StandardizationError> {
        PreparedTarget::new(&self.molecule)
            .all(
                query,
                SubstructureMatchOptions::default().with_uniquify(unique),
            )
            .map(|matches| matches.iter().map(|found| found.atoms().to_vec()).collect())
            .map_err(|error| StandardizationError::Match {
                molecule: self.source,
                source: Box::new(error),
            })
    }

    /// The part after an edit, or `None` when its aromatic bonds have no
    /// Kekulé form then.
    pub(super) fn edited(&self, edit: &Edit) -> Result<Option<Edited>, StandardizationError> {
        let molecule = &self.molecule;
        let mut hydrogens = molecule
            .atom_ids()
            .map(|atom| {
                let count = molecule
                    .implicit_hydrogens(atom)
                    .expect("valence is perceived");
                u8::try_from(count).expect("a hydrogen count fits its declaration")
            })
            .collect::<Vec<_>>();
        // A molecule that states all its hydrogens as atoms keeps doing so.
        let as_atoms = hydrogens.iter().all(|count| *count == 0)
            && molecule
                .atom_ids()
                .any(|atom| self.is_attached_hydrogen(atom));

        let mut touched = BTreeSet::new();
        let mut editor = molecule.to_editor();
        editor.clear_perception();
        for &(atom, charge) in &edit.charges {
            touched.insert(atom);
            (editor.atom_mut(atom).expect("live atom")).set_formal_charge(charge);
        }
        for &atom in &edit.quenched {
            editor.atom_mut(atom).expect("live atom").set_radical(None);
        }
        for &(bond, order) in &edit.orders {
            let (a, b) = molecule.bond(bond).expect("live bond").endpoints();
            touched.extend([a, b]);
            editor.set_bond_order(bond, order).expect("live bond");
        }
        if edit.kekulize {
            let aromatic = molecule.perception().aromaticity().expect("perceived");
            let bonds = (aromatic.bonds())
                .filter(|bond| edit.orders.iter().all(|(set, _)| set != bond))
                .collect::<BTreeSet<_>>();
            for &bond in &bonds {
                let (a, b) = molecule.bond(bond).expect("live bond").endpoints();
                for atom in [a, b] {
                    touched.insert(atom);
                    (editor.atom_mut(atom).expect("live atom"))
                        .set_hydrogens(ImplicitHydrogens::Fixed(hydrogens[atom.index()]));
                }
            }
            if localize_source_aromatic_bonds(&mut editor, &bonds).is_err() {
                return Ok(None);
            }
        }
        for &(atom, change) in &edit.hydrogens {
            touched.insert(atom);
            for _ in 0..change.unsigned_abs() {
                let implicit = &mut hydrogens[atom.index()];
                if change < 0 && *implicit > 0 {
                    *implicit -= 1;
                } else if change < 0 {
                    let hydrogen = |atom: AtomId| {
                        let atom = editor.graph().atom(atom).expect("live atom");
                        (atom.element() == Element::H).then(|| atom.isotope().is_none())
                    };
                    // An isotope goes only when no ordinary hydrogen is left.
                    let (_, last) = (editor.graph().incident_bonds(atom).into_iter().flatten())
                        .map(|(_, bond)| bond.other_atom(atom))
                        .filter_map(|other| hydrogen(other).map(|plain| (plain, other)))
                        .max()
                        .expect("a hydrogen to remove");
                    editor.delete_atom(last).expect("live atom");
                } else if as_atoms {
                    editor
                        .add_atom(Atom::new(Element::H).with_hydrogens(ImplicitHydrogens::Fixed(0)))
                        .and_then(|added| editor.add_bond(atom, added, BondOrder::Single))
                        .expect("room for a hydrogen atom");
                } else {
                    *implicit += 1;
                }
            }
        }
        for atom in touched {
            let charge = editor
                .graph()
                .atom(atom)
                .expect("live atom")
                .formal_charge();
            let valence = explicit_valence(editor.graph(), atom);
            // A count the input declares no longer applies.
            let current = editor.graph().atom(atom).expect("live atom").clone();
            let current = current.with_hydrogens(ImplicitHydrogens::Inferred);
            let declared = hydrogen_declaration(&current, charge, valence, hydrogens[atom.index()]);
            (editor.atom_mut(atom).expect("live atom")).set_hydrogens(declared);
        }

        let cleared = (editor.take_pruned_stereo_elements().into_iter())
            .filter_map(|id| molecule.stereo_element(id))
            .map(|element| StandardizationChange::StereoCleared {
                atoms: self.input_atoms(&focus(molecule, element)),
            })
            .collect();
        let (mut molecule, ids) = editor.finish_with_correspondence().map_err(|error| {
            StandardizationError::Publication {
                molecule: self.source,
                source: Box::new(error),
            }
        })?;
        let mut atom_map = vec![None; molecule.atom_count()];
        for (&draft, &published) in ids.atoms() {
            if let Some(input) = self.atom_map.get(draft.index()) {
                atom_map[published.index()] = *input;
            }
        }
        perceive(&mut molecule, self.source)?;
        Ok(Some(Edited {
            part: Self {
                source: self.source,
                molecule,
                atom_map,
                changed: true,
            },
            cleared,
        }))
    }
}

/// The labelled center, or the ends of the labelled bond.
fn focus(molecule: &Molecule, element: &StereoElement) -> Vec<AtomId> {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
        StereoElementKind::DoubleBond(stereo) => vec![stereo.left, stereo.right],
        StereoElementKind::Axis(stereo) => {
            let (a, b) = molecule.bond(stereo.axis).expect("live bond").endpoints();
            vec![a, b]
        }
        StereoElementKind::Allene(stereo) => vec![stereo.center],
    }
}

/// Installs what the rules match on. Valence is not judged: some rules repair
/// atoms outside their valences.
fn perceive(molecule: &mut Molecule, source: usize) -> Result<(), StandardizationError> {
    let steps = |molecule: &mut Molecule| {
        molecule.clear_perception();
        let permissive = ValenceOptions::default().with_validation(ValenceValidation::Permissive);
        perceive_valence(molecule, ValenceModel::RdkitLike, permissive)
            .map_err(PerceptionError::Valence)?;
        let rings = RingPerceptionOptions::for_molecule(molecule);
        perceive_rings(molecule, rings).map_err(PerceptionError::Rings)?;
        let aromaticity = AromaticityOptions::for_molecule(molecule);
        perceive_aromaticity(molecule, AromaticityModel::RdkitLike, aromaticity)
            .map_err(PerceptionError::Aromaticity)
    };
    steps(molecule).map_err(|error| StandardizationError::Perception {
        molecule: source,
        source: Box::new(error),
    })
}
