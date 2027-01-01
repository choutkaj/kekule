//! The published result: tautomers as molecules with their correspondence to
//! the input.
use std::collections::{BTreeMap, BTreeSet};

use super::enumerate::{Closure, Member};
use super::error;
use super::frame::State;
use super::options::TautomerOptions;
use super::score::score;
use super::transforms::TautomerTransform;
use crate::bond_orders::hydrogen_declaration;
use crate::diagnostics::ChemistryError;
use crate::stereo::cleanup::{chemical_stereo, mapped_stereo_elements, ChemicalStereo};
use kekule_core::diagnostics::Cancellation;
use kekule_core::diagnostics::EditError;
use kekule_core::molecule::valence_model::{explicit_valence, explicit_valence_of};
use kekule_core::topology::Topology;
use kekule_core::topology::{AtomIndex, BondIndex};
use kekule_core::{
    molecule::{BondOrder, ImplicitHydrogens},
    stereo::StereoElement,
};

/// Whether an enumeration found every tautomer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TautomerCompletion {
    /// Every tautomer the transforms reach was found.
    Complete,
    /// Enumeration stopped at [`TautomerOptions::max_tautomers`].
    MaxTautomers,
    /// Enumeration stopped at [`TautomerOptions::max_transforms`].
    MaxTransforms,
}

/// A transform applied to a tautomer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TautomerStep {
    /// The transform.
    pub transform: TautomerTransform,
    /// Whether the transform was undone rather than applied; see
    /// [`TautomerOptions::reversible`].
    pub reversed: bool,
    /// The input atoms of its path, from the one that lost the hydrogen to
    /// the one that gained it.
    pub atoms: Vec<AtomIndex>,
}

/// A hydrogen that sits on another atom than in the input.
///
/// Hydrogens are paired by the ascending IDs of the atoms that lose and gain
/// one, whichever route the transforms took.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MovedHydrogen {
    /// The input atom that lost it.
    pub from: AtomIndex,
    /// The input atom that gained it.
    pub to: AtomIndex,
    /// The input's hydrogen atom that was removed, or `None` when the
    /// hydrogen was implicit.
    pub hydrogen: Option<AtomIndex>,
}

/// One tautomer of a molecule.
#[derive(Debug, Clone)]
pub struct Tautomer {
    /// The tautomer. It carries no perception.
    pub topology: Topology,
    /// The input atom of each atom of [`Self::topology`], by atom index.
    /// `None` is a hydrogen atom that replaces a removed one. Every other
    /// atom of the input is present once.
    pub atom_map: Vec<Option<AtomIndex>>,
    /// The canonical SMILES, which identifies the tautomer whatever input it
    /// was made from. `None` when SMILES cannot state it: for zero-order and
    /// dative bonds, and for a double bond without a configuration between two
    /// with one that share its substituents.
    pub canonical_smiles: Option<String>,
    /// The score by which the canonical tautomer is chosen, higher first.
    pub score: i32,
    /// Where hydrogens sit differently than in the input. Empty for the
    /// input itself.
    pub moved_hydrogens: Vec<MovedHydrogen>,
    /// The transforms that lead from the input to this tautomer, one of
    /// possibly several routes. Empty for the input itself.
    pub steps: Vec<TautomerStep>,
}

/// The tautomers of one molecule.
///
/// Two forms are one tautomer when their canonical SMILES are equal, such as
/// those of a symmetric imidazole. Forms whose
/// [fixed atoms](TautomerOptions::fixed_atoms) lie elsewhere are two, although
/// their SMILES are equal.
#[derive(Debug, Clone)]
pub struct TautomerSet {
    tautomers: Vec<Tautomer>,
    canonical: usize,
    completion: TautomerCompletion,
    cleared_stereo: Vec<StereoElement>,
}

impl TautomerSet {
    /// The tautomers: the input first, then the others in the order found, by
    /// growing number of transforms.
    pub fn tautomers(&self) -> &[Tautomer] {
        &self.tautomers
    }

    /// Takes the tautomers out of the set.
    pub fn into_tautomers(self) -> Vec<Tautomer> {
        self.tautomers
    }

    /// The canonical tautomer: the highest [score](Tautomer::score), then the
    /// least canonical SMILES.
    pub fn canonical(&self) -> &Tautomer {
        &self.tautomers[self.canonical]
    }

    /// Whether every tautomer was found.
    pub const fn completion(&self) -> TautomerCompletion {
        self.completion
    }

    /// The stereo elements of the input, in its IDs, that no tautomer carries,
    /// the input's own entry included: those a transform destroys, and those
    /// that are not stereogenic in the input, which
    /// [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo) removes.
    pub fn cleared_stereo(&self) -> &[StereoElement] {
        &self.cleared_stereo
    }
}

/// Enumerates the tautomers of a molecule.
///
/// Uses the default options; [`enumerate_tautomers_with()`] takes others.
///
/// The transforms are applied to the molecule and to every new tautomer until
/// nothing new appears or a limit of the options is reached;
/// [`TautomerSet::completion`] says which. The result does not depend on a
/// perception the caller holds, and its members do not depend on atom
/// numbering.
/// Stereo that [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo)
/// removes is not stereogenic, so no tautomer carries it: the result is the
/// same with and without cleanup.
///
/// # Errors
///
/// A [`ChemistryError`] of kind:
/// - [`MissingAtom`](crate::diagnostics::ChemistryErrorKind::MissingAtom) when the options fix or free an atom the
///   molecule does not have.
/// - [`Hydrogens`](crate::diagnostics::ChemistryErrorKind::Hydrogens),
///   [`Perception`](crate::diagnostics::ChemistryErrorKind::Perception) or
///   [`Limit`](crate::diagnostics::ChemistryErrorKind::Limit) when the
///   molecule cannot be perceived.
/// - [`Identity`](crate::diagnostics::ChemistryErrorKind::Identity) when canonical SMILES cannot be written for
///   a tautomer.
/// - [`Edit`](crate::diagnostics::ChemistryErrorKind::Edit) when a tautomer cannot be published.
/// - [`Cancelled`](crate::diagnostics::ChemistryErrorKind::Cancelled) once
///   [`TautomerOptions::cancellation`] is requested.
pub fn enumerate_tautomers(molecule: &Topology) -> Result<TautomerSet, ChemistryError> {
    enumerate_tautomers_with(molecule, &Default::default())
}

/// [`enumerate_tautomers()`] under `options`.
///
/// # Errors
///
/// As [`enumerate_tautomers()`].
pub fn enumerate_tautomers_with(
    molecule: &Topology,
    options: &TautomerOptions,
) -> Result<TautomerSet, ChemistryError> {
    let chemical = chemical_stereo(molecule, None);
    let closure = Closure::find(&chemical.topology, options)?;
    let publisher = Publisher::new(&chemical.topology, &closure);
    let mut tautomers = Vec::with_capacity(closure.tautomers.len());
    for &index in &closure.tautomers {
        Cancellation::poll(options.cancellation.as_ref()).map_err(error::cancelled)?;
        tautomers.push(publisher.publish(index)?);
    }
    Ok(TautomerSet {
        canonical: closure.canonical(),
        completion: closure.completion,
        cleared_stereo: publisher.cleared_stereo(molecule, &chemical),
        tautomers,
    })
}

/// The canonical tautomer of a molecule, which is the same for every tautomer
/// of it, up to atom numbering.
///
/// Uses the default options; [`canonical_tautomer_with()`] takes others.
///
/// Gives what [`TautomerSet::canonical`] gives without building the other
/// tautomers. With [`TautomerCompletion::MaxTautomers`] or
/// [`TautomerCompletion::MaxTransforms`] it is the best one found.
///
/// # Errors
///
/// As [`enumerate_tautomers`].
pub fn canonical_tautomer(molecule: &Topology) -> Result<CanonicalTautomer, ChemistryError> {
    canonical_tautomer_with(molecule, &Default::default())
}

/// [`canonical_tautomer()`] under `options`.
///
/// # Errors
///
/// As [`canonical_tautomer()`].
pub fn canonical_tautomer_with(
    molecule: &Topology,
    options: &TautomerOptions,
) -> Result<CanonicalTautomer, ChemistryError> {
    let chemical = chemical_stereo(molecule, None);
    let closure = Closure::find(&chemical.topology, options)?;
    let publisher = Publisher::new(&chemical.topology, &closure);
    Ok(CanonicalTautomer {
        tautomer: publisher.publish(closure.tautomers[closure.canonical()])?,
        completion: closure.completion,
        cleared_stereo: publisher.cleared_stereo(molecule, &chemical),
    })
}

/// The canonical tautomer and how it was found.
#[derive(Debug, Clone)]
pub struct CanonicalTautomer {
    /// The tautomer.
    pub tautomer: Tautomer,
    /// Whether every tautomer was compared.
    pub completion: TautomerCompletion,
    /// As [`TautomerSet::cleared_stereo`].
    pub cleared_stereo: Vec<StereoElement>,
}

impl Closure {
    /// The place of the canonical tautomer in `tautomers`.
    fn canonical(&self) -> usize {
        let rank = |place: &usize| {
            let member = &self.members[self.tautomers[*place]];
            (
                std::cmp::Reverse(score(&self.frame, &member.state)),
                &member.key.text,
            )
        };
        (0..self.tautomers.len())
            .min_by_key(rank)
            .expect("the input is a member")
    }
}

/// Builds molecules from the members of a closure.
struct Publisher<'a> {
    input: &'a Topology,
    closure: &'a Closure,
    /// The input atom of each frame atom.
    atoms: Vec<AtomIndex>,
    /// The input bond of each frame bond.
    bonds: Vec<BondIndex>,
    /// The input's ordinary hydrogen atoms by the atom they are bonded to,
    /// ascending.
    hydrogens: BTreeMap<AtomIndex, Vec<AtomIndex>>,
}

impl<'a> Publisher<'a> {
    fn new(input: &'a Topology, closure: &'a Closure) -> Self {
        // Publication keeps order, so frame atom `k` is the `k`th kept input
        // atom.
        let map = &closure.removal.edit_map;
        let mut hydrogens = BTreeMap::<_, Vec<_>>::new();
        for removed in &closure.removal.removed {
            hydrogens
                .entry(removed.parent)
                .or_default()
                .push(removed.hydrogen);
        }
        for list in hydrogens.values_mut() {
            list.sort_unstable();
        }
        Self {
            input,
            closure,
            atoms: map
                .inverse_atoms()
                .into_iter()
                .map(|atom| atom.expect("every published atom has a draft atom"))
                .collect(),
            bonds: (map.bonds().iter().enumerate())
                .filter(|(_, new)| new.is_some())
                .map(|(old, _)| BondIndex::new(old as u32))
                .collect(),
            hydrogens,
        }
    }

    /// The stereo elements of `molecule`, whose stereo as chemistry is
    /// `chemical`, that no tautomer carries: those a transform destroys and
    /// those that are not chemistry.
    fn cleared_stereo(
        &self,
        molecule: &Topology,
        chemical: &ChemicalStereo<'_>,
    ) -> Vec<StereoElement> {
        let mut cleared = (self.cleared_ids())
            .map(|id| chemical.source_elements[id.index()])
            .chain(chemical.removed(molecule))
            .collect::<Vec<_>>();
        cleared.sort_unstable();
        cleared
            .into_iter()
            .map(|id| molecule.stereo_element(id).expect("live element").clone())
            .collect()
    }

    fn cleared_ids(&self) -> impl Iterator<Item = kekule_core::stereo::StereoElementId> + '_ {
        mapped_stereo_elements(
            self.input.stereo_elements(),
            &self.closure.removal.edit_map,
            self.closure.frame.molecule(),
        )
        .into_iter()
        .filter(|(_, frame)| self.closure.cleared.contains(frame))
        .map(|(input, _)| input)
    }

    fn publish(&self, index: usize) -> Result<Tautomer, ChemistryError> {
        let members = &self.closure.members;
        let member = &members[index];
        let moved = self.moved_hydrogens(&member.state);
        let (molecule, atom_map) = self.build(index, &moved).map_err(error::publication)?;
        Ok(Tautomer {
            topology: molecule,
            atom_map,
            canonical_smiles: member.key.is_smiles.then(|| member.key.text.clone()),
            score: score(&self.closure.frame, &member.state),
            moved_hydrogens: moved,
            steps: self.steps(member),
        })
    }

    fn steps(&self, member: &Member) -> Vec<TautomerStep> {
        let mut steps = Vec::new();
        let mut origin = member.origin.as_ref();
        while let Some(step) = origin {
            let mut atoms = (step.path.iter())
                .map(|&atom| self.atoms[atom])
                .collect::<Vec<_>>();
            if step.reversed {
                atoms.reverse();
            }
            steps.push(TautomerStep {
                transform: step.transform,
                reversed: step.reversed,
                atoms,
            });
            origin = self.closure.members[step.parent].origin.as_ref();
        }
        steps.reverse();
        steps
    }

    fn moved_hydrogens(&self, state: &State) -> Vec<MovedHydrogen> {
        let input = &self.closure.members[0].state;
        let mut lost = Vec::new();
        let mut gained = Vec::new();
        for (atom, &id) in self.atoms.iter().enumerate() {
            let (before, after) = (input.hydrogens[atom], state.hydrogens[atom]);
            // The highest-numbered hydrogen atom goes first, implicit
            // hydrogens after all atoms.
            let mut own = self.hydrogens.get(&id).into_iter().flatten().rev();
            lost.extend((after..before).map(|_| (id, own.next().copied())));
            gained.extend((before..after).map(|_| id));
        }
        debug_assert_eq!(lost.len(), gained.len());
        lost.into_iter()
            .zip(gained)
            .map(|((from, hydrogen), to)| MovedHydrogen { from, to, hydrogen })
            .collect()
    }

    fn build(
        &self,
        index: usize,
        moved: &[MovedHydrogen],
    ) -> Result<(Topology, Vec<Option<AtomIndex>>), EditError> {
        let input = &self.closure.members[0].state;
        let state = &self.closure.members[index].state;
        let mut editor = self.input.edit();
        // The tautomer states every hydrogen count itself.
        editor.set_settles(false);
        for id in self.cleared_ids().collect::<BTreeSet<_>>() {
            // Removing one of two linked elements never removes the other.
            let _ = editor.remove_stereo_element(id);
        }
        if index != 0 {
            for (bond, &id) in self.bonds.iter().enumerate() {
                if editor.bond(id).map(|bond| bond.order()) != Some(state.orders[bond]) {
                    editor
                        .set_bond_order(id, state.orders[bond])
                        .expect("an input bond");
                }
            }
            for step in moved {
                let Some(hydrogen) = step.hydrogen else {
                    continue;
                };
                let atom = editor.delete_atom(hydrogen).expect("an input hydrogen");
                editor
                    .add_atom(atom.with_atom_map(None))
                    .and_then(|added| editor.add_bond(step.to, added, BondOrder::Single))
                    .expect("room for a hydrogen in place of one removed");
            }
            for (atom, &id) in self.atoms.iter().enumerate() {
                let graph_hydrogens = self.hydrogens.get(&id).map_or(0, Vec::len);
                let graph_hydrogens = graph_hydrogens
                    + moved
                        .iter()
                        .filter(|m| m.to == id && m.hydrogen.is_some())
                        .count()
                    - moved
                        .iter()
                        .filter(|m| m.from == id && m.hydrogen.is_some())
                        .count();
                let implicit = state.hydrogens[atom]
                    - u8::try_from(graph_hydrogens).expect("a hydrogen count fits");
                let charge = state.charges[atom];
                let valence = explicit_valence_of(&editor, id);
                let changed = input.hydrogens[atom] != state.hydrogens[atom]
                    || input.charges[atom] != charge
                    || explicit_valence(self.input, id) != valence;
                if changed {
                    // A count the input declares no longer applies.
                    let current = editor.atom(id).expect("an input atom").clone();
                    let current = current.with_hydrogens(ImplicitHydrogens::Inferred);
                    let declared = hydrogen_declaration(&current, charge, valence, implicit);
                    let mut atom = editor.atom_mut(id).expect("an input atom");
                    atom.set_formal_charge(charge);
                    atom.set_hydrogens(declared);
                }
            }
        }
        let (molecule, map) = crate::normalization::finish_draft(editor)?;
        let mut atom_map = vec![None; molecule.atom_count()];
        for (source, published) in map.atoms().iter().enumerate() {
            if let (Some(published), true) = (published, source < self.input.atom_count()) {
                atom_map[published.index()] = Some(AtomIndex::new(source as u32));
            }
        }
        Ok((molecule, atom_map))
    }
}
