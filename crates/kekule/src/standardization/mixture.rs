//! The components of a record while the steps change them, and the result.
use crate::molecule::{Perceived, Perception};
use std::collections::{BTreeMap, BTreeSet};

use super::charges::{neutralize, reionize};
use super::error::StandardizationError;
use super::fragments::{keep_largest_fragment, remove_salts_and_solvents};
use super::normalize::{normalize, NormalizationRule};
use super::options::{StandardizationOptions, StandardizationStep};
use crate::algorithms::{
    canonical_atom_ranking, perceive_aromaticity, perceive_rings, perceive_valence,
    remove_hydrogens_keeping, AromaticityOptions, RingPerceptionOptions, ValenceOptions,
};
use crate::bond_orders::hydrogen_declaration;
use crate::io::smiles::{self, SmilesWriteOptions};
use crate::molecule::valence_model::explicit_valence;
use crate::molecule::{
    Atom, BondOrder, Element, ImplicitHydrogens, StereoElement, StereoElementId, StereoElementKind,
    StereoFocus, ValenceValidation,
};
use crate::query::QueryGraph;
use crate::substructure::{PreparedTarget, SubstructureMatchOptions};
use crate::topology::{AtomIndex, BondIndex, EditMap, Topology, TopologyEditor};

/// Something [`standardize`] did, in terms of the atoms and molecules of the
/// topology it was given.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StandardizationChange {
    /// A functional group was rewritten.
    Normalized {
        /// By this rule.
        rule: NormalizationRule,
        /// The group's atoms, in the order of the rule's pattern.
        atoms: Vec<AtomIndex>,
    },
    /// A bare atom of an element that forms ions was given its charge.
    ChargeCorrected {
        /// The atom.
        atom: AtomIndex,
        /// Its new charge.
        charge: i8,
    },
    /// An acid lost a proton to balance corrected charges.
    Ionized {
        /// The atom that held the proton.
        atom: AtomIndex,
        /// The acidic group.
        group: &'static str,
    },
    /// A proton moved from an acid to the conjugate base of a weaker one.
    ProtonMoved {
        /// The atom that lost it.
        from: AtomIndex,
        /// The acidic group it left.
        from_group: &'static str,
        /// The atom that gained it.
        to: AtomIndex,
        /// The acidic group it made.
        to_group: &'static str,
    },
    /// Hydrogens were added to or removed from a charged atom.
    Neutralized {
        /// The atom.
        atom: AtomIndex,
        /// Its charge before.
        from_charge: i8,
        /// Its charge after.
        to_charge: i8,
        /// The hydrogens it gained, negative for those it lost.
        hydrogens: i8,
    },
    /// A component was removed.
    Removed {
        /// Its index among the molecules of the topology given.
        molecule: usize,
        /// The salt or solvent it was recognized as, or `None` when a larger
        /// component was kept.
        name: Option<&'static str>,
    },
    /// A change left a stereo label without meaning, and it was removed.
    StereoCleared {
        /// The labelled center, or the ends of the labelled bond.
        atoms: Vec<AtomIndex>,
    },
}

/// The result of [`standardize`].
#[derive(Debug, Clone)]
pub struct Standardization {
    topology: Topology,
    source_atoms: Vec<Option<AtomIndex>>,
    changes: Vec<StandardizationChange>,
}

impl Standardization {
    /// The standard form: the kept molecules, in input order, without
    /// perception. A topology that was standard already comes back as it
    /// was given.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Takes the standard form out of the report.
    pub fn into_topology(self) -> Topology {
        self.topology
    }

    /// The input atom of each atom of [`Self::topology`], by atom index.
    /// `None` is an added hydrogen atom.
    pub fn source_atoms(&self) -> &[Option<AtomIndex>] {
        &self.source_atoms
    }

    /// Everything that was changed, in order. Empty when the input was
    /// standard already.
    pub fn changes(&self) -> &[StandardizationChange] {
        &self.changes
    }
}

/// Standardizes the molecules of one topology, such as the components of a
/// salt.
///
/// The molecules are treated together: a proton may move between them, and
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
/// - [`StandardizationError::Publication`] when a changed molecule, or the
///   standard form, cannot be published.
pub fn standardize(
    topology: &Topology,
    options: &StandardizationOptions,
) -> Result<Standardization, StandardizationError> {
    let mut mixture = Mixture::new(topology)?;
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
    if mixture.changes.is_empty() {
        return Ok(Standardization {
            topology: topology.clone(),
            source_atoms: topology.atom_ids().map(Some).collect(),
            changes: mixture.changes,
        });
    }
    let mut editor = TopologyEditor::new();
    let mut source_atoms = Vec::new();
    for part in mixture.parts {
        editor
            .append(&part.molecule)
            .map_err(|error| StandardizationError::Publication {
                molecule: part.source,
                source: Box::new(error),
            })?;
        source_atoms.extend(part.atom_map);
    }
    let (standard, _) = editor
        .publish()
        .map_err(|error| StandardizationError::Publication {
            molecule: 0,
            source: Box::new(error),
        })?;
    Ok(Standardization {
        topology: standard,
        source_atoms,
        changes: mixture.changes,
    })
}

/// A component with the perception the rules match on.
#[derive(Debug, Clone)]
pub(super) struct Part {
    /// The index of the input molecule it was made from.
    pub(super) source: usize,
    pub(super) molecule: Topology,
    perception: Perception,
    /// The input atom of each atom, by atom index; `None` is an added
    /// hydrogen atom.
    atom_map: Vec<Option<AtomIndex>>,
}

/// An atom of a [`Mixture`], by the index of its part.
pub(super) type Site = (usize, AtomIndex);

#[derive(Debug)]
pub(super) struct Mixture {
    pub(super) parts: Vec<Part>,
    pub(super) changes: Vec<StandardizationChange>,
}

impl Mixture {
    fn new(topology: &Topology) -> Result<Self, StandardizationError> {
        let parts = topology
            .molecules()
            .map(|source| {
                let (molecule, _) = source.to_topology();
                let perception = perceive(&molecule, source.index())?;
                Ok(Part {
                    source: source.index(),
                    atom_map: source.atoms().iter().copied().map(Some).collect(),
                    molecule,
                    perception,
                })
            })
            .collect::<Result<_, _>>()?;
        Ok(Self {
            parts,
            changes: Vec::new(),
        })
    }

    pub(super) fn atom(&self, (part, atom): Site) -> AtomIndex {
        self.parts[part].input_atom(atom)
    }

    /// Where an atom of the input is now.
    pub(super) fn site(&self, atom: AtomIndex) -> Site {
        (self.parts.iter().enumerate())
            .find_map(|(part, held)| {
                let place = held
                    .atom_map
                    .iter()
                    .position(|mapped| *mapped == Some(atom))?;
                Some((part, AtomIndex::new(place as u32)))
            })
            .expect("the atom is kept")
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
    pub(super) charges: Vec<(AtomIndex, i8)>,
    /// New orders.
    pub(super) orders: Vec<(BondIndex, BondOrder)>,
    /// Hydrogens gained, or lost where negative.
    pub(super) hydrogens: Vec<(AtomIndex, i8)>,
    /// Atoms that lose their unpaired electrons.
    pub(super) quenched: Vec<AtomIndex>,
    /// Whether the aromatic bonds without a new order take a new Kekulé form.
    pub(super) kekulize: bool,
}

/// An edited part and the stereo labels it lost.
pub(super) struct Edited {
    pub(super) part: Part,
    pub(super) cleared: Vec<StandardizationChange>,
}

impl Part {
    /// The molecule with its perception.
    pub(super) fn perceived(&self) -> Perceived<'_> {
        Perceived::unchecked(&self.molecule, &self.perception)
    }

    fn input_atom(&self, atom: AtomIndex) -> AtomIndex {
        self.atom_map[atom.index()].expect("steps name atoms of the input")
    }

    pub(super) fn input_atoms(&self, atoms: &[AtomIndex]) -> Vec<AtomIndex> {
        atoms.iter().map(|&atom| self.input_atom(atom)).collect()
    }

    pub(super) fn charge(&self, atom: AtomIndex) -> i8 {
        (self.molecule.atom(atom).expect("live atom")).formal_charge()
    }

    pub(super) fn has_charges(&self) -> bool {
        (self.molecule.atoms()).any(|(_, atom)| atom.formal_charge() != 0)
    }

    pub(super) fn hydrogens(&self, atom: AtomIndex) -> usize {
        (self.perceived().total_hydrogens(atom)).expect("valence is perceived")
    }

    /// Whether an atom is a hydrogen bonded to a heavy atom.
    pub(super) fn is_attached_hydrogen(&self, atom: AtomIndex) -> bool {
        let element = |atom| self.molecule.atom(atom).expect("live atom").element();
        element(atom) == Element::H
            && (self.molecule.incident_bonds(atom).into_iter().flatten())
                .any(|(_, bond)| element(bond.other_atom(atom)) != Element::H)
    }

    /// `None` for a molecule SMILES cannot state.
    pub(super) fn canonical_smiles(&self) -> Option<String> {
        let mut plain = self.molecule.clone();
        remove_hydrogens_keeping(&mut plain, &self.perception, &BTreeSet::new()).ok()?;
        let perception = perceive(&plain, self.source).ok()?;
        smiles::write(
            Perceived::unchecked(&plain, &perception),
            SmilesWriteOptions::canonical(),
        )
        .map(|(text, _)| text)
        .ok()
    }

    /// The canonical rank of every atom, by index. A hydrogen atom that
    /// stands for a count has none and gets zero.
    fn ranks(&self) -> Vec<u32> {
        let mut plain = self.molecule.clone();
        let mut ranks = vec![0; self.molecule.atom_count()];
        let removal = remove_hydrogens_keeping(&mut plain, &self.perception, &BTreeSet::new());
        let Ok(perception) = perceive(&plain, self.source) else {
            return ranks;
        };
        let ranking = canonical_atom_ranking(Perceived::unchecked(&plain, &perception));
        for (atom, rank) in ranks.iter_mut().enumerate() {
            let id = AtomIndex::new(atom as u32);
            let kept = match &removal {
                Ok(report) => report.edit_map().atom(id),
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
    ) -> Result<Vec<Vec<AtomIndex>>, StandardizationError> {
        PreparedTarget::new(self.perceived())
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
        let molecule = self.perceived();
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
        let mut editor = molecule.edit();
        // The edit states every hydrogen count itself.
        editor.set_settles(false);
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
            let aromatic = self.perception.aromaticity().expect("perceived");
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
            let working = editor
                .as_topology()
                .expect("no atom or bond is removed yet");
            let Ok(orders) =
                crate::perception::aromaticity::localize_aromatic_bonds(working, &bonds)
            else {
                return Ok(None);
            };
            for (bond, order) in orders {
                editor.set_bond_order(bond, order).expect("live bond");
            }
        }
        for &(atom, change) in &edit.hydrogens {
            touched.insert(atom);
            for _ in 0..change.unsigned_abs() {
                let implicit = &mut hydrogens[atom.index()];
                if change < 0 && *implicit > 0 {
                    *implicit -= 1;
                } else if change < 0 {
                    let hydrogen = |atom: AtomIndex| {
                        let atom = editor.atom(atom).expect("live atom");
                        (atom.element() == Element::H).then(|| atom.isotope().is_none())
                    };
                    // An isotope goes only when no ordinary hydrogen is left.
                    let (_, last) = (editor.incident_bonds(atom).into_iter().flatten())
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
            let charge = editor.atom(atom).expect("live atom").formal_charge();
            let valence = explicit_valence(editor.stored_graph(), atom);
            // A count the input declares no longer applies.
            let current = editor.atom(atom).expect("live atom").clone();
            let current = current.with_hydrogens(ImplicitHydrogens::Inferred);
            let declared = hydrogen_declaration(&current, charge, valence, hydrogens[atom.index()]);
            (editor.atom_mut(atom).expect("live atom")).set_hydrogens(declared);
        }

        let (edited, map) =
            editor
                .publish()
                .map_err(|error| StandardizationError::Publication {
                    molecule: self.source,
                    source: Box::new(error),
                })?;
        let cleared = (molecule.stereo_elements())
            .filter(|(id, _)| !survives(&molecule, &map, &edited, *id))
            .map(|(_, element)| StandardizationChange::StereoCleared {
                atoms: self.input_atoms(&focus(&molecule, element)),
            })
            .collect();
        let mut atom_map = vec![None; edited.atom_count()];
        for (draft, published) in map.atoms().iter().enumerate() {
            if let (Some(published), Some(input)) = (published, self.atom_map.get(draft)) {
                atom_map[published.index()] = *input;
            }
        }
        let perception = perceive(&edited, self.source)?;
        Ok(Some(Edited {
            part: Self {
                source: self.source,
                molecule: edited,
                perception,
                atom_map,
            },
            cleared,
        }))
    }
}

/// Whether stereo element `id` of `source` is still in `edited`, the
/// publication of an edit of it with `map`: an element on the same focus.
fn survives(source: &Topology, map: &EditMap, edited: &Topology, id: StereoElementId) -> bool {
    let Some(element) = source.stereo_element(id) else {
        return false;
    };
    let focus = match element.kind.focus() {
        StereoFocus::Atom(atom) => map.atom(atom).map(StereoFocus::Atom),
        StereoFocus::Bond(bond) => map.bond(bond).map(StereoFocus::Bond),
    };
    focus.is_some_and(|focus| {
        edited
            .stereo_elements()
            .any(|(_, element)| element.kind.focus() == focus)
    })
}

/// The labelled center, or the ends of the labelled bond.
fn focus(molecule: &Topology, element: &StereoElement) -> Vec<AtomIndex> {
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
fn perceive(molecule: &Topology, source: usize) -> Result<Perception, StandardizationError> {
    let steps = || {
        let mut perception = Perception::empty(molecule);
        let permissive = ValenceOptions {
            validation: ValenceValidation::Permissive,
            ..ValenceOptions::default()
        };
        perceive_valence(molecule, &mut perception, permissive)?;
        let rings = RingPerceptionOptions::for_molecule(molecule);
        perceive_rings(molecule, &mut perception, rings)?;
        let aromaticity = AromaticityOptions::for_molecule(molecule);
        perceive_aromaticity(molecule, &mut perception, aromaticity)?;
        Ok(perception)
    };
    steps().map_err(|error| StandardizationError::Perception {
        molecule: source,
        source: Box::new(error),
    })
}
