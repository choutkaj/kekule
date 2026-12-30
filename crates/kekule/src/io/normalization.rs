//! Publication of interpreted chemistry: the rewrites of source chemistry
//! that readers apply to their drafts before finishing them.
use std::collections::BTreeSet;

use crate::molecule::{StereoElement, StereoElementId, StereoElementKind};
use crate::perception::aromaticity::{localize_aromatic_bonds, AromaticLocalizationError};
use crate::stereo::cleanup::plan_stereo_cleanup;
use crate::stereo::marks::{
    keeps_source_stereo, stereo_from_marks, AtomPositionSource, BondMark, MarkError, MarkIssue,
    MarkWarning, MarkedStereo,
};
use crate::topology::{BondIndex, EditMap, Topology, TopologyEditError, TopologyEditor};

/// What publication did beyond canonicalizing.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct NormalizationReport {
    /// The stereo elements created from source bond marks.
    pub created_stereo_elements: Vec<StereoElementId>,
    pub warnings: Vec<MarkWarning>,
}

/// Normalizes a reader's oxohalogens and adds the stereo `source_stereo`
/// marks state, so that interpretation publishes represented chemistry
/// only. Callers discard the draft on failure.
pub(crate) fn canonicalize_molecule_for_publication(
    molecule: &mut TopologyEditor,
    geometry: Option<&dyn AtomPositionSource>,
    source_stereo: &[BondMark],
) -> Result<NormalizationReport, MarkError> {
    molecule.normalize_oxohalogens();
    normalize_source_stereo(molecule, geometry, source_stereo)
}

/// Adds the stereo elements [`stereo_from_marks`] reads from `marks` to
/// `editor`, as readers do and writers check their marks by.
pub(crate) fn normalize_source_stereo(
    editor: &mut TopologyEditor,
    geometry: Option<&dyn AtomPositionSource>,
    marks: &[BondMark],
) -> Result<NormalizationReport, MarkError> {
    let working = working_topology(editor);
    let MarkedStereo { elements, warnings } = stereo_from_marks(working, geometry, marks)?;
    let mut created_stereo_elements = Vec::with_capacity(elements.len());
    for element in elements {
        let id = editor
            .add_stereo_element(element)
            .map_err(|error| MarkError {
                issues: vec![MarkIssue::CouldNotCreateStereoElement(error)],
            })?;
        created_stereo_elements.push(id);
    }
    // Each element was checked against the valid stereo before it.
    debug_assert!(editor.as_topology().is_some_and(|working| {
        crate::molecule::validate_represented_stereo(working.graph()).is_ok()
    }));
    Ok(NormalizationReport {
        created_stereo_elements,
        warnings,
    })
}

/// The working state of a reader's draft as a topology, for the kernels
/// that read one. Readers remove no atoms or bonds before they finish.
pub(crate) fn working_topology(editor: &mut TopologyEditor) -> &Topology {
    editor
        .as_topology()
        .expect("readers remove no atoms or bonds")
}

/// Finishes a reader's draft. A reader drops the draft on failure, so it
/// prunes ineligible stereo in place first, which spares `finish` a copy.
pub(crate) fn finish_draft(
    mut editor: TopologyEditor,
) -> Result<(Topology, EditMap), TopologyEditError> {
    editor.prune_ineligible_stereo();
    editor.finish().map_err(|error| error.into_parts().0)
}

/// Sets the Kekulé orders [`localize_aromatic_bonds`] gives a reader's
/// source-aromatic bonds. Callers discard the draft on failure.
pub(crate) fn localize_source_aromatic_bonds(
    editor: &mut TopologyEditor,
    aromatic_bonds: &BTreeSet<BondIndex>,
) -> Result<(), AromaticLocalizationError> {
    if aromatic_bonds.is_empty() {
        return Ok(());
    }
    let working = working_topology(editor);
    for (bond, order) in localize_aromatic_bonds(working, aromatic_bonds)? {
        editor
            .set_bond_order(bond, order)
            .expect("a bond of the draft the orders were read from");
    }
    Ok(())
}

/// Removes the elements [`keeps_source_stereo`] does not keep from `editor`
/// and from `created`, and returns their double bonds in element order.
pub(crate) fn remove_unkept_source_stereo(
    editor: &mut TopologyEditor,
    e_z_double_bonds: &BTreeSet<BondIndex>,
    created: &mut Vec<crate::molecule::StereoElementId>,
) -> Vec<BondIndex> {
    let unkept = editor
        .stereo_elements()
        .filter_map(|(id, element)| match &element.kind {
            StereoElementKind::DoubleBond(stereo)
                if !keeps_source_stereo(element, Some(e_z_double_bonds)) =>
            {
                Some((id, stereo.bond))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    for (id, _) in &unkept {
        editor
            .remove_stereo_element(*id)
            .expect("collected live stereo element");
    }
    created.retain(|id| unkept.iter().all(|(unkept, _)| unkept != id));
    unkept.into_iter().map(|(_, bond)| bond).collect()
}

/// Removes from `editor` and `created` every specified tetrahedral,
/// double-bond, cumulene or allene configuration a source asserts where the
/// molecule has no stereocenter, stereogenic double bond or cumulene, by the
/// rules of
/// [`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates):
/// a phosphate phosphorus, an inverting nitrogen, a norbornane bridgehead, a
/// double bond or allene with two equivalent substituents at one end. Such a
/// configuration describes nothing, and keeping it would give one molecule
/// several descriptors and canonical SMILES. Unknown configurations, axes
/// and centers outside the stereo model stay, and so does every assertion
/// of a graph the analysis cannot classify. Returns the removed elements in
/// element order.
pub(crate) fn remove_nonstereogenic_source_stereo(
    editor: &mut TopologyEditor,
    created: &mut Vec<crate::molecule::StereoElementId>,
) -> Vec<StereoElement> {
    let specified = |element: &StereoElement| match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => stereo.orientation.is_some(),
        StereoElementKind::DoubleBond(stereo) => stereo.orientation.is_some(),
        StereoElementKind::Allene(stereo) => stereo.orientation.is_some(),
        StereoElementKind::Axis(_) => false,
    };
    if !editor
        .stereo_elements()
        .any(|(_, element)| specified(element))
    {
        return Vec::new();
    }
    // The working state numbers stereo densely once the draft removed some.
    let ids = editor.stereo_element_ids().collect::<Vec<_>>();
    let working = working_topology(editor);
    let Ok(plan) = plan_stereo_cleanup(working, Default::default()) else {
        return Vec::new();
    };
    let mut removed = Vec::new();
    for id in plan
        .removed_elements()
        .iter()
        .map(|dense| ids[dense.index()])
    {
        let element = editor
            .stereo_element(id)
            .expect("planned elements are live")
            .clone();
        if specified(&element) {
            editor
                .remove_stereo_element(id)
                .expect("planned elements are live");
            created.retain(|created| *created != id);
            removed.push(element);
        }
    }
    removed
}

#[cfg(test)]
mod tests;
