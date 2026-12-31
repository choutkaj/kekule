//! When two tautomers are the same: their canonical SMILES.
use crate::perception::{Perceived, Perception};
use std::collections::BTreeSet;
use std::num::NonZeroU16;

use super::error;
use super::frame::{Frame, State};
use crate::bond_orders::hydrogen_declaration;
use crate::diagnostics::ChemistryError;
use crate::perception::{AromaticityModel, ValenceValidation};
use crate::smiles::{self, SmilesWriteOptions};
use crate::{
    hydrogens::AddHydrogensOptions,
    perception::aromaticity::perceive_aromaticity_in_place,
    perception::valence::{perceive_valence, ValenceOptions},
    stereo::cleanup::{mapped_stereo_elements, stereo_is_stale},
};
use kekule_core::molecule::valence_model::explicit_valence;
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, BondIndex};
use kekule_core::{
    molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens},
    stereo::{StereoElementId, StereoElementKind},
};

/// A represented stereo element and what must not change for it to stay.
#[derive(Debug)]
pub(super) struct Label {
    pub(super) id: StereoElementId,
    atoms: Vec<usize>,
    bonds: Vec<usize>,
}

impl Label {
    pub(super) fn all_of(molecule: &Topology) -> Vec<Self> {
        molecule
            .stereo_elements()
            .map(|(id, element)| {
                let (atoms, bonds) = match &element.kind {
                    StereoElementKind::Tetrahedral(stereo) => (vec![stereo.center], vec![]),
                    // Another double bond at an end leaves no plane to be on one
                    // side of.
                    StereoElementKind::DoubleBond(stereo) => {
                        (vec![stereo.left, stereo.right], vec![stereo.bond])
                    }
                    StereoElementKind::Axis(stereo) => {
                        let (a, b) = molecule.bond(stereo.axis).expect("live axis").endpoints();
                        (vec![a, b], vec![stereo.axis])
                    }
                    StereoElementKind::Allene(stereo) => {
                        (vec![stereo.center, stereo.left, stereo.right], vec![])
                    }
                };
                Self {
                    id,
                    atoms: atoms.into_iter().map(|atom| atom.index()).collect(),
                    bonds: bonds.into_iter().map(BondIndex::index).collect(),
                }
            })
            .collect()
    }

    /// Whether a transform along these atoms and bonds destroys the element.
    pub(super) fn is_destroyed_by(&self, atoms: &[usize], bonds: &[usize]) -> bool {
        self.atoms.iter().any(|atom| atoms.contains(atom))
            || self.bonds.iter().any(|bond| bonds.contains(bond))
    }
}

/// The stereo elements that mean nothing in `state` once `cleared` are gone.
pub(super) fn stale_stereo(
    frame: &Frame,
    state: &State,
    cleared: &BTreeSet<StereoElementId>,
) -> Result<BTreeSet<StereoElementId>, ChemistryError> {
    let projected = frame.project_with_stereo(state);
    let mut editor = projected.edit();
    for &id in cleared {
        editor
            .remove_stereo_element(id)
            .expect("a cleared element is live");
    }
    let (molecule, map) = crate::normalization::finish_draft(editor).map_err(error::publication)?;
    let (own, dense): (Vec<_>, Vec<_>) =
        mapped_stereo_elements(projected.stereo_elements(), &map, &molecule)
            .into_iter()
            .unzip();
    // The published copy is unperceived.
    let unperceived = Perception::empty(&molecule);
    Ok(own
        .into_iter()
        .zip(stereo_is_stale(
            Perceived::unchecked(&molecule, &unperceived),
            &dense,
        ))
        .filter_map(|(id, stale)| stale.then_some(id))
        .collect())
}

/// What tells one tautomer from another.
#[derive(Debug, Default)]
pub(super) struct Key {
    pub(super) text: String,
    /// Whether the text is the SMILES of the tautomer; `false` when it needed
    /// marker atoms for what SMILES cannot state.
    pub(super) is_smiles: bool,
}

/// The canonical SMILES of a state without the stereo of `cleared`. Atoms that
/// are not `mobile` are marked by an isotope no nuclide has; every atom is
/// mobile when it is empty.
///
/// SMILES has no zero-order or dative bonds. A state with one is written with
/// marker atoms in their place, which identifies it as well.
///
/// Bond directions cannot leave a double bond unlabelled between two labelled
/// ones that share its substituents. Hydrogens are then written as marked
/// atoms, whose bonds can take the directions.
pub(super) fn canonical_key(
    frame: &Frame,
    state: &State,
    cleared: &BTreeSet<StereoElementId>,
    mobile: &[bool],
) -> Result<Key, ChemistryError> {
    let molecule = frame.molecule();
    let keeps_stereo = molecule
        .stereo_elements()
        .any(|(id, _)| !cleared.contains(&id));
    let marked = has_unwritable_bonds(molecule);
    let mut projected = if keeps_stereo {
        frame.project_with_stereo(state)
    } else {
        frame.project(state)
    };
    for index in 0..frame.atom_count() {
        let id = AtomIndex::new(index as u32);
        let valence = explicit_valence(&projected, id);
        let atom = projected.atom_mut_unchecked(id).expect("live atom");
        if let Some(radical) = atom.radical() {
            *atom = atom
                .clone()
                .with_radical(AtomRadical::new(radical.electron_count(), None));
        }
        if mobile.get(index) == Some(&false) {
            let isotope = atom.isotope().map_or(0, NonZeroU16::get);
            *atom = atom
                .clone()
                .with_isotope(NonZeroU16::new(isotope.saturating_add(500)));
        }
        // However the input declares its hydrogens, one form is written.
        *atom = atom.clone().with_hydrogens(ImplicitHydrogens::Inferred);
        let hydrogens =
            hydrogen_declaration(atom, state.charges[index], valence, state.hydrogens[index]);
        *atom = atom.clone().with_hydrogens(hydrogens);
    }
    let permissive = ValenceOptions {
        validation: ValenceValidation::Permissive,
        ..ValenceOptions::default()
    };
    let perceive_hydrogens = |projected: &Topology| {
        let mut perception = Perception::empty(projected);
        perceive_valence(projected, &mut perception, permissive).map_err(error::perception)?;
        Ok::<_, ChemistryError>(perception)
    };
    // The projection keeps the frame's ring basis. Valence comes first:
    // installing it drops aromaticity.
    let mut perception = frame.perception().clone();
    perceive_valence(&projected, &mut perception, permissive).map_err(error::perception)?;
    // The default model, so that the text is what `smiles::write` gives for
    // the published tautomer.
    perceive_aromaticity_in_place(&projected, &mut perception, AromaticityModel::RdkitLike)
        .map_err(error::perception)?;
    let mut ends = Vec::new();
    if keeps_stereo || marked {
        let aromatic = perception
            .aromaticity()
            .expect("aromaticity is perceived")
            .clone();
        ends.extend(
            (aromatic.bonds()).map(|bond| projected.bond(bond).expect("live bond").endpoints()),
        );
        let mut editor = projected.into_editor();
        // The projection states every hydrogen count itself.
        editor.set_settles(false);
        for &id in cleared.iter().filter(|_| keeps_stereo) {
            editor
                .remove_stereo_element(id)
                .expect("a cleared element is live");
        }
        if marked {
            mark_unwritable_bonds(&mut editor);
        }
        projected = crate::normalization::finish_draft(editor)
            .map_err(error::publication)?
            .0;
        perception = perceive_hydrogens(&projected)?;
        restore_aromaticity(&projected, &mut perception, &ends);
    }
    let write = |molecule: &Topology, perception: &Perception| {
        smiles::write(
            Perceived::unchecked(molecule, perception),
            SmilesWriteOptions::canonical(),
        )
        .map(|(text, _)| text)
        .map_err(error::identity)
    };
    let has_directions = (projected.stereo_elements())
        .any(|(_, element)| matches!(element.kind, StereoElementKind::DoubleBond(_)));
    match write(&projected, &perception) {
        Err(_) if has_directions => {
            let heavy = projected.atom_count();
            crate::hydrogens::add_hydrogens(
                &mut projected,
                &perception,
                AddHydrogensOptions::default(),
            )
            .map_err(error::hydrogens)?;
            perception = perceive_hydrogens(&projected)?;
            restore_aromaticity(&projected, &mut perception, &ends);
            // Ordinary hydrogen atoms would be written as counts again.
            for index in heavy..projected.atom_count() {
                let id = AtomIndex::new(index as u32);
                let atom = projected.atom_mut_unchecked(id).expect("live atom");
                *atom = atom.clone().with_isotope(NonZeroU16::new(999));
            }
            let text = write(&projected, &perception)?;
            Ok(Key {
                text,
                is_smiles: false,
            })
        }
        written => Ok(Key {
            text: written?,
            is_smiles: !marked,
        }),
    }
}

/// Installs the aromatic bonds between `ends` after an edit. Atoms keep their
/// IDs, but replaced bonds renumber the others.
fn restore_aromaticity(
    molecule: &Topology,
    perception: &mut Perception,
    ends: &[(AtomIndex, AtomIndex)],
) {
    perception.begin_aromaticity();
    for &(a, b) in ends {
        let bond = molecule.bond_between(a, b).expect("a kept bond");
        perception.set_atom_aromatic(a, true);
        perception.set_atom_aromatic(b, true);
        perception.set_bond_aromatic(bond, true);
    }
}

fn has_unwritable_bonds(molecule: &Topology) -> bool {
    molecule
        .bonds()
        .any(|(_, bond)| matches!(bond.order(), BondOrder::Zero | BondOrder::Dative))
}

/// Replaces every zero-order bond by a marker atom and every dative bond by
/// two that tell donor from acceptor.
fn mark_unwritable_bonds(editor: &mut TopologyEditor) {
    let bonds = editor
        .bonds()
        .filter(|(_, bond)| matches!(bond.order(), BondOrder::Zero | BondOrder::Dative))
        .map(|(id, bond)| (id, bond.a(), bond.b(), bond.order()))
        .collect::<Vec<_>>();
    let oganesson = Element::from_atomic_number(118).expect("element 118");
    for (id, a, b, order) in bonds {
        editor.delete_bond(id).expect("live bond");
        let marks: &[u16] = if order == BondOrder::Dative {
            &[1, 2]
        } else {
            &[3]
        };
        let mut last = a;
        for &mark in marks {
            let marker = Atom::new(oganesson)
                .with_isotope(NonZeroU16::new(mark))
                .with_hydrogens(ImplicitHydrogens::Fixed(0));
            let marker = editor.add_atom(marker).expect("room for a marker atom");
            editor
                .add_bond(last, marker, BondOrder::Single)
                .expect("a new bond");
            last = marker;
        }
        editor
            .add_bond(last, b, BondOrder::Single)
            .expect("a new bond");
    }
}
