//! The chemistry half of the recheck of a draft's stored stereo after
//! chemistry edits: which elements the edits left non-stereogenic.
use super::edits::{stereo_standing, Standing};
use crate::perception::Perceived;
use kekule_core::stereo::StereoElementId;
use kekule_core::topology::{PrunedStereo, TopologyEditor};

/// Removes and records the stored stereo that chemistry edits since the last
/// check left without a stereo focus, and returns it in removal order: an
/// element that was a focus before the edits and is not now, because a focus
/// atom is in no valence state its element and charge allow, perception's
/// local candidate rules refuse it with its carriers, or the full symmetry
/// analysis of [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo)
/// proves it degenerate, however far from it the edit was. Completes the
/// editor's pending recheck
/// ([`TopologyEditor::complete_stereo_recheck`]), which also removes what
/// the draft can no longer carry; the editor lists every removal in
/// [`TopologyEditor::pruned_stereo`].
///
/// Each molecule is judged on its own, and only the state at the check
/// counts, not the steps between checks. An element stays while its
/// molecule's valence cannot be perceived, and so does one the rules refused
/// before the edits. Elements added since the last check are left to the
/// checks of graph edits. Without a pending recheck
/// ([`TopologyEditor::stereo_recheck`]) nothing changes.
///
/// [`TopologyEditor::finish`] keeps such elements, so a caller that changed
/// chemistry runs this first.
///
/// ```
/// use kekule::molecule::BondOrder;
/// use kekule::smiles;
/// use kekule::stereo::cleanup::prune_ineligible_stereo;
/// use kekule::topology::{AtomIndex, PrunedStereo};
/// // (R)-butan-2-ol made butan-2-one: the carbonyl carbon is no center.
/// let alcohol = smiles::read("C[C@@H](O)CC", &Default::default())?.topology;
/// let (center, oxygen) = (AtomIndex::new(1), AtomIndex::new(2));
/// let bond = alcohol.bond_between(center, oxygen).unwrap();
/// let mut editor = alcohol.edit();
/// editor.set_bond_order(bond, BondOrder::Double)?;
/// assert_eq!(
///     prune_ineligible_stereo(&mut editor),
///     [PrunedStereo::Tetrahedral { center }]
/// );
/// let (ketone, _) = editor.finish()?;
/// assert_eq!(ketone.stereo_elements().count(), 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn prune_ineligible_stereo(editor: &mut TopologyEditor) -> Vec<PrunedStereo> {
    let Some(recheck) = editor.stereo_recheck() else {
        return Vec::new();
    };
    let mut removed = Vec::new();
    if !recheck.elements.is_empty() {
        let after = stereo_standing(&recheck.after, &recheck.after_elements);
        let lost = |standing| matches!(standing, Standing::Degenerate | Standing::OutsideValence);
        // A refused element goes when it was not refused before.
        let held = (recheck.elements.iter())
            .zip(after)
            .zip(&recheck.before_elements)
            .filter(|((_, standing), _)| lost(*standing))
            .filter_map(|((&id, _), &before)| Some((id, before?)))
            .collect::<Vec<_>>();
        if !held.is_empty() {
            let dense = held.iter().map(|(_, dense)| *dense).collect::<Vec<_>>();
            let before = stereo_standing(&recheck.before, &dense);
            removed.extend(
                held.iter()
                    .zip(before)
                    .filter_map(|((id, _), before)| (!lost(before)).then_some(*id)),
            );
        }
    }
    editor
        .complete_stereo_recheck(&removed)
        .expect("the recheck names live elements")
}

/// Whether each of the stereo elements has no meaning in `mol`: its focus is
/// degenerate, outside its valences, or lacks a carrier the element names.
pub(crate) fn stereo_is_stale(mol: Perceived<'_>, elements: &[StereoElementId]) -> Vec<bool> {
    stereo_standing(&mol, elements)
        .into_iter()
        .map(|standing| {
            matches!(
                standing,
                Standing::Degenerate | Standing::OutsideValence | Standing::Unrepresentable
            )
        })
        .collect()
}
