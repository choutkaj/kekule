//! The recheck of a draft's stored stereo after chemistry edits, which
//! publication and the editor's own record of pruned stereo run.
use super::edits::{stereo_standing, traded_carrier, Standing};
use crate::molecule::valence_model::rdkit_inferred_hydrogen_count;
use crate::molecule::*;
use crate::topology::{TopologyEditError, TopologyEditor};

impl TopologyEditor {
    /// Removes and records the stored stereo that chemistry edits since the
    /// last check made non-stereogenic. Each element is judged in the draft
    /// as it was before those edits and as it is now, by perception's local
    /// candidate rules and the full symmetry analysis of
    /// [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo); it goes
    /// when the edits took its stereo focus away:
    ///
    /// - Its implicit-hydrogen carriers no longer match their atoms'
    ///   implicit hydrogens, as a center left with no hydrogen for its
    ///   implicit-hydrogen carrier.
    /// - It was a stereo focus, or undecided, before, and is not now: a
    ///   focus atom is in no valence state its element and charge allow, as
    ///   a carbinol carbon whose C–O bond was made double keeping its
    ///   hydrogen; the local candidate rules refuse it with its carriers, as
    ///   a carbinol carbon made a carbonyl or an alkene end made the middle
    ///   of an allene; or the full symmetry analysis proves it degenerate,
    ///   as the center of hexan-3-ol made pentan-3-ol, or an atropisomer
    ///   axis whose ring an element edit makes symmetric, however far from
    ///   it the edit was.
    ///
    /// An element the rules refused before the edits stays, so an edit never
    /// removes stereo for reasons that have nothing to do with it, and so
    /// does one while the draft's valence cannot be perceived. Elements
    /// added since the last check are left to the checks of graph edits. Edits between two checks are not judged one by one, so a
    /// conversion that passes through a state outside the allowed valences,
    /// as a sulfoxide whose S=O bond is made single before the charges that
    /// make it a sulfonium, keeps its stereo when it is complete at the
    /// check.
    ///
    /// [`Self::finish`], [`Self::try_finish`], and
    /// [`Self::take_pruned_stereo_elements`] run it first, and
    /// [`Self::validate`] checks the draft as it leaves it. Hydrogen
    /// transforms, which change how hydrogens are represented and carry
    /// stereo across themselves, trigger no check.
    pub fn prune_ineligible_stereo(&mut self) {
        let check = self.stereo_check();
        self.clear_stereo_baseline();
        for (id, element) in check.traded {
            self.set_stereo_element_unchecked(id, element);
        }
        if !check.removed.is_empty() {
            self.remove_pruned_stereo(check.removed);
        }
    }

    /// Whether chemistry edits scheduled a stereo check that
    /// [`Self::prune_ineligible_stereo`] has not run yet.
    pub(crate) fn has_pending_stereo_recheck(&self) -> bool {
        self.stereo_baseline().is_some()
    }

    /// Whether [`Self::prune_ineligible_stereo`] would change stored stereo.
    pub(crate) fn stereo_check_changes(&self) -> bool {
        let check = self.stereo_check();
        !check.traded.is_empty() || !check.removed.is_empty()
    }

    /// What [`Self::prune_ineligible_stereo`] would change: the elements
    /// whose center traded an implicit hydrogen and a lone pair, and the
    /// elements it would remove.
    fn stereo_check(&self) -> StereoCheck {
        let mut check = StereoCheck::default();
        let Some(baseline) = self.stereo_baseline() else {
            return check;
        };
        let ids = self.graph().stereo_element_ids().collect::<Vec<_>>();
        if ids.is_empty() {
            return check;
        }
        let (mut molecule, compaction) = self.graph().to_molecule();
        let dense = ids
            .iter()
            .map(|id| compaction.stereo_elements[id.index()].expect("a live element"))
            .collect::<Vec<_>>();
        // A center that gained or lost its implicit hydrogen holds it, or a
        // lone pair, where the other stood.
        let trades = self.carrier_trades();
        if !trades.is_empty() {
            let mut editor = molecule.to_editor();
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
                    check.traded.push((id, element));
                }
            }
            // Only stereo changed, so the dense IDs stay.
            molecule = editor.snapshot().0;
        }
        let after = stereo_standing(&molecule, &dense);
        let lost = |standing| matches!(standing, Standing::Degenerate | Standing::OutsideValence);
        let mut refused = Vec::new();
        for (&id, standing) in ids.iter().zip(after) {
            match standing {
                Standing::Unrepresentable => check.removed.push(id),
                standing if lost(standing) => refused.push(id),
                _ => {}
            }
        }
        // A refused element goes when it was not refused before.
        let (before_molecule, before_compaction) = baseline.to_molecule();
        let held = refused
            .into_iter()
            .filter_map(|id| {
                let dense = before_compaction
                    .stereo_elements
                    .get(id.index())
                    .copied()??;
                Some((id, dense))
            })
            .collect::<Vec<_>>();
        if !held.is_empty() {
            let dense = held.iter().map(|(_, dense)| *dense).collect::<Vec<_>>();
            let before = stereo_standing(&before_molecule, &dense);
            check.removed.extend(
                held.iter()
                    .zip(before)
                    .filter_map(|((id, _), before)| (!lost(before)).then_some(*id)),
            );
        }
        check.removed.sort_unstable();
        check.traded.retain(|(id, _)| !check.removed.contains(id));
        check
    }

    /// Trades the implicit hydrogen and lone pair carriers of each center that
    /// gained or lost its implicit hydrogen since the last check, as
    /// [`Self::prune_ineligible_stereo`] does, so that steps that place
    /// hydrogens meanwhile find them where the stereo puts them.
    pub(crate) fn trade_stereo_carriers(&mut self) {
        if self.stereo_baseline().is_none() {
            return;
        }
        for (id, element) in self.carrier_trades() {
            // A trade that leaves the element invalid waits for the check.
            let _ = self.replace_stereo_element(id, element);
        }
    }

    /// The elements whose center traded an implicit hydrogen and a lone
    /// pair, as they hold them now
    /// ([`traded_carrier`]).
    fn carrier_trades(&self) -> Vec<(StereoElementId, StereoElement)> {
        self.graph()
            .stereo_elements()
            .filter_map(|(id, element)| {
                let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                    return None;
                };
                let value = self.graph().atom(stereo.center)?;
                let implicit = match value.hydrogens {
                    ImplicitHydrogens::Fixed(count) => count,
                    ImplicitHydrogens::Inferred => {
                        rdkit_inferred_hydrogen_count(self.graph(), stereo.center, value)
                    }
                };
                let (had, holds) = traded_carrier(element, usize::from(implicit))?;
                Some((id, traded(element, had, holds)))
            })
            .collect()
    }

    /// Runs [`Self::prune_ineligible_stereo`], then returns
    /// [`Self::pruned_stereo_elements`] and clears the record, so a caller can
    /// check one edit at a time.
    pub fn take_pruned_stereo_elements(&mut self) -> Vec<StereoElementId> {
        self.prune_ineligible_stereo();
        self.take_pruned_record()
    }
}

/// Whether each of the stereo elements has no meaning in `mol`: its focus is
/// degenerate, outside its valences, or lacks a carrier the element names.
pub(crate) fn stereo_is_stale(mol: &Topology, elements: &[StereoElementId]) -> Vec<bool> {
    stereo_standing(mol, elements)
        .into_iter()
        .map(|standing| {
            matches!(
                standing,
                Standing::Degenerate | Standing::OutsideValence | Standing::Unrepresentable
            )
        })
        .collect()
}

/// What a stereo check changes; see [`TopologyEditor::prune_ineligible_stereo`].
#[derive(Debug, Default)]
struct StereoCheck {
    traded: Vec<(StereoElementId, StereoElement)>,
    removed: Vec<StereoElementId>,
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
