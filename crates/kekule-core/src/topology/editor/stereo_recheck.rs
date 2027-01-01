//! The recheck of a draft's stored stereo after chemistry edits.
//!
//! A chemistry edit (an element, charge, radical, hydrogen declaration, or
//! bond order) records the graph as it was, once, while the draft holds
//! stereo. The recheck compares the draft with that baseline. The editor
//! decides what a topology can structurally carry: an element whose
//! implicit-hydrogen carriers no longer match their atoms goes, and a center
//! that gained or lost its implicit hydrogen trades it with a lone pair.
//! Whether an element is still stereogenic is chemistry, judged from the two
//! topologies [`TopologyEditor::stereo_recheck`] gives, as
//! `kekule::stereo::cleanup::prune_ineligible_stereo` does.

use super::{PrunedStereo, TopologyEditor};
use crate::diagnostics::EditError;
use crate::molecule::valence_model::rdkit_inferred_hydrogen_count_in;
use crate::molecule::ImplicitHydrogens;
use crate::stereo::{
    AlleneStereo, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementId,
    StereoElementKind,
};
use crate::topology::{AtomIndex, Topology};

/// The stored stereo a pending recheck covers, as dense topologies: the draft
/// now and as it was before the chemistry edits since the last check.
///
/// [`TopologyEditor::stereo_recheck`] builds it.
#[derive(Debug, Clone)]
pub struct StereoRecheck {
    /// The live stereo elements of the draft, in ascending order.
    pub elements: Vec<StereoElementId>,
    /// The draft as a dense topology, each center that gained or lost its
    /// implicit hydrogen holding it, or a lone pair, where the other stood.
    pub after: Topology,
    /// Each of [`Self::elements`] in [`Self::after`].
    pub after_elements: Vec<StereoElementId>,
    /// The draft before the chemistry edits, as a dense topology.
    pub before: Topology,
    /// Each of [`Self::elements`] in [`Self::before`], or `None` for an element
    /// added since.
    pub before_elements: Vec<Option<StereoElementId>>,
}

impl TopologyEditor {
    /// What the pending stereo recheck covers, or `None` when no chemistry
    /// edit since the last check scheduled one.
    #[doc(hidden)]
    pub fn stereo_recheck(&self) -> Option<StereoRecheck> {
        let baseline = self.stereo_baseline()?;
        let elements = self.stereo_element_ids().collect::<Vec<_>>();
        let (after, after_elements) = self.traded_topology(&elements);
        let (before, before_compaction) = baseline.0.to_topology(&baseline.1);
        let before_elements = elements
            .iter()
            .map(|id| {
                before_compaction
                    .stereo_elements
                    .get(id.index())
                    .copied()
                    .flatten()
            })
            .collect();
        Some(StereoRecheck {
            elements,
            after,
            after_elements,
            before,
            before_elements,
        })
    }

    /// Completes the pending stereo recheck: removes the elements of
    /// `removed` together with every element the draft can no longer carry
    /// (its implicit-hydrogen carriers do not match their atoms), records
    /// them in [`Self::pruned_stereo`], gives each remaining center that
    /// gained or lost its implicit hydrogen the lone pair or hydrogen in the
    /// other's place, and clears the pending check. Returns the elements it
    /// removed, in removal order. Without a pending check it changes nothing.
    ///
    /// [`Self::finish`], [`Self::validate`], and [`Self::take_pruned_stereo`]
    /// complete a pending check with no further removals.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingStereoElement`](crate::diagnostics::EditErrorKind::MissingStereoElement)
    /// when `removed` names a stereo element the draft does not hold; the
    /// draft is unchanged.
    #[doc(hidden)]
    pub fn complete_stereo_recheck(
        &mut self,
        removed: &[StereoElementId],
    ) -> Result<Vec<PrunedStereo>, EditError> {
        for &id in removed {
            self.require_stereo_element(id)?;
        }
        if self.stereo_baseline().is_none() {
            return Ok(Vec::new());
        }
        let (traded, mut removed_ids) = self.structural_check();
        removed_ids.extend_from_slice(removed);
        removed_ids.sort_unstable();
        removed_ids.dedup();
        self.clear_stereo_baseline();
        for (id, element) in traded {
            if removed_ids.binary_search(&id).is_err() {
                self.set_stereo_element_unchecked(id, element);
            }
        }
        let first = self.pruned_values.len();
        if !removed_ids.is_empty() {
            self.remove_pruned_stereo(removed_ids);
        }
        Ok(self.pruned_values[first..]
            .iter()
            .map(PrunedStereo::of)
            .collect())
    }

    /// Trades the implicit hydrogen and lone pair carriers of each center that
    /// gained or lost its implicit hydrogen since the last check, as
    /// [`Self::complete_stereo_recheck`] does, so that steps that place
    /// hydrogens meanwhile find them where the stereo puts them. A trade that
    /// would leave an element invalid waits for the check. Without a pending
    /// check it changes nothing.
    pub fn trade_stereo_carriers(&mut self) {
        if self.stereo_baseline().is_none() {
            return;
        }
        for (id, element) in self.carrier_trades() {
            let _ = self.replace_stereo_element(id, element);
        }
    }

    /// Whether chemistry edits scheduled a stereo check that has not run.
    pub(crate) fn has_pending_stereo_recheck(&self) -> bool {
        self.stereo_baseline().is_some()
    }

    /// Completes a pending recheck with no further removals.
    pub(crate) fn complete_structural_recheck(&mut self) {
        self.complete_stereo_recheck(&[])
            .expect("no removals name a missing element");
    }

    /// Whether completing the pending recheck with no further removals would
    /// change stored stereo.
    pub(crate) fn structural_recheck_changes(&self) -> bool {
        if self.stereo_baseline().is_none() {
            return false;
        }
        let (traded, removed) = self.structural_check();
        !traded.is_empty() || !removed.is_empty()
    }

    /// The carrier trades that hold on the dense draft, and the elements whose
    /// implicit-hydrogen carriers do not match their atoms there.
    fn structural_check(&self) -> (Vec<(StereoElementId, StereoElement)>, Vec<StereoElementId>) {
        let elements = self.stereo_element_ids().collect::<Vec<_>>();
        if elements.is_empty() {
            return (Vec::new(), Vec::new());
        }
        let (after, dense, traded) = self.traded_draft(&elements);
        let removed = elements
            .iter()
            .zip(&dense)
            .filter(|(_, &local)| {
                let element = after.stereo_element(local).expect("a live element");
                !implicit_carriers_match(&after, element)
            })
            .map(|(&id, _)| id)
            .collect::<Vec<_>>();
        let traded = traded
            .into_iter()
            .filter(|(id, _)| !removed.contains(id))
            .collect();
        (traded, removed)
    }

    /// The draft as a dense topology with the carrier trades applied, and
    /// `elements` in it.
    fn traded_topology(&self, elements: &[StereoElementId]) -> (Topology, Vec<StereoElementId>) {
        let (topology, dense, _) = self.traded_draft(elements);
        (topology, dense)
    }

    /// The draft as a dense topology with the carrier trades applied,
    /// `elements` in it, and the trades that held.
    fn traded_draft(
        &self,
        elements: &[StereoElementId],
    ) -> (
        Topology,
        Vec<StereoElementId>,
        Vec<(StereoElementId, StereoElement)>,
    ) {
        let (mut molecule, compaction) = self.stored_graph().to_topology(&self.removed);
        let dense = elements
            .iter()
            .map(|id| compaction.stereo_elements[id.index()].expect("a live element"))
            .collect::<Vec<_>>();
        let mut held = Vec::new();
        let trades = self.carrier_trades();
        if !trades.is_empty() {
            let mut editor = molecule.edit();
            for (id, element) in trades {
                let local = compaction.stereo_elements[id.index()].expect("a live element");
                let mut dense_element = molecule
                    .stereo_element(local)
                    .expect("a live element")
                    .clone();
                dense_element.kind = match (&dense_element.kind, &element.kind) {
                    (
                        StereoElementKind::Tetrahedral(dense),
                        StereoElementKind::Tetrahedral(draft),
                    ) => {
                        let mut traded = dense.clone();
                        for (held, draft) in traded.carriers.iter_mut().zip(draft.carriers) {
                            if !matches!(draft, StereoCarrier::Atom(_)) {
                                *held = draft;
                            }
                        }
                        StereoElementKind::Tetrahedral(traded)
                    }
                    (kind, _) => kind.clone(),
                };
                if editor.replace_stereo_element(local, dense_element).is_ok() {
                    held.push((id, element));
                }
            }
            // Only stereo changed, so the dense IDs stay.
            molecule = editor.snapshot().0;
        }
        (molecule, dense, held)
    }

    /// The elements whose center traded an implicit hydrogen and a lone
    /// pair, as they hold them now ([`traded_carrier`]).
    fn carrier_trades(&self) -> Vec<(StereoElementId, StereoElement)> {
        self.stereo_elements()
            .filter_map(|(id, element)| {
                let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                    return None;
                };
                let value = self.atom(stereo.center)?;
                let implicit = match value.hydrogens {
                    ImplicitHydrogens::Fixed(count) => count,
                    ImplicitHydrogens::Inferred => {
                        rdkit_inferred_hydrogen_count_in(self.stored_graph(), stereo.center, value)
                    }
                };
                let (had, holds) = traded_carrier(element, usize::from(implicit))?;
                Some((id, traded(element, had, holds)))
            })
            .collect()
    }
}

/// The carrier `element`'s center traded, as `(had, holds)`, when it has
/// `implicit_hydrogens` implicit hydrogens now: an implicit
/// hydrogen it gained where it had a lone pair carrier stands there, as a
/// new bond at a lone pair does, and a lone pair stands where the implicit
/// hydrogen it lost was. `None` when its implicit-hydrogen carriers match or
/// no such trade makes them match.
fn traded_carrier(
    element: &StereoElement,
    implicit_hydrogens: usize,
) -> Option<(StereoCarrier, StereoCarrier)> {
    let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
        return None;
    };
    let count = |carrier: StereoCarrier| {
        stereo
            .carriers
            .iter()
            .filter(|held| **held == carrier)
            .count()
    };
    let hydrogens = count(StereoCarrier::ImplicitHydrogen);
    let lone_pairs = count(StereoCarrier::ImplicitLonePair);
    match (implicit_hydrogens, hydrogens, lone_pairs) {
        (1, 0, 1) => Some((
            StereoCarrier::ImplicitLonePair,
            StereoCarrier::ImplicitHydrogen,
        )),
        (0, 1, 0) => Some((
            StereoCarrier::ImplicitHydrogen,
            StereoCarrier::ImplicitLonePair,
        )),
        _ => None,
    }
}

/// `element` with its carrier `had` replaced by `holds`.
fn traded(element: &StereoElement, had: StereoCarrier, holds: StereoCarrier) -> StereoElement {
    let mut element = element.clone();
    if let StereoElementKind::Tetrahedral(stereo) = &mut element.kind {
        if let Some(carrier) = stereo.carriers.iter_mut().find(|carrier| **carrier == had) {
            *carrier = holds;
        }
    }
    element
}

/// Whether the implicit-hydrogen carriers of `element` match the implicit
/// hydrogens of their atoms in `mol`.
fn implicit_carriers_match(mol: &Topology, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let carried = stereo
                .carriers
                .iter()
                .filter(|carrier| **carrier == StereoCarrier::ImplicitHydrogen)
                .count();
            implicit_hydrogens(mol, stereo.center) == Some(carried)
        }
        StereoElementKind::DoubleBond(DoubleBondStereo {
            left,
            right,
            left_carrier,
            right_carrier,
            ..
        })
        | StereoElementKind::Allene(AlleneStereo {
            left,
            right,
            left_carrier,
            right_carrier,
            ..
        }) => [(*left, *left_carrier), (*right, *right_carrier)]
            .into_iter()
            .all(|(endpoint, carrier)| {
                carrier != StereoCarrier::ImplicitHydrogen
                    || implicit_hydrogens(mol, endpoint) == Some(1)
            }),
        StereoElementKind::Axis(_) => true,
    }
}

/// The implicit hydrogens of `atom` without perception: its fixed count or
/// the valence model's inference on the graph.
fn implicit_hydrogens(mol: &Topology, atom: AtomIndex) -> Option<usize> {
    let value = mol.atom(atom)?;
    Some(match value.hydrogens {
        ImplicitHydrogens::Fixed(count) => usize::from(count),
        ImplicitHydrogens::Inferred => {
            usize::from(rdkit_inferred_hydrogen_count_in(mol.graph(), atom, value))
        }
    })
}
