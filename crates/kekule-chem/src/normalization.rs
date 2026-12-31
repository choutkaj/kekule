//! Publication of interpreted chemistry: the rewrites of source chemistry
//! that readers apply to their drafts before finishing them. Not part of the
//! API.
use std::collections::BTreeSet;

use crate::diagnostics::ChemistryError;
use kekule_core::diagnostics::EditError;
use crate::perception::aromaticity::localize_aromatic_bonds;
use crate::stereo::cleanup::plan_stereo_cleanup;
use crate::stereo::marks::{
    could_not_create_stereo_element, keeps_source_stereo, stereo_from_marks, AtomPositionSource,
    BondMark, MarkWarning, MarkedStereo,
};
use kekule_core::stereo::{StereoElement, StereoElementId, StereoElementKind};
use kekule_core::topology::{BondIndex, EditMap, Topology, TopologyEditor};

/// What publication did beyond canonicalizing.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[doc(hidden)]
pub struct NormalizationReport {
    /// The stereo elements created from source bond marks.
    pub created_stereo_elements: Vec<StereoElementId>,
    pub warnings: Vec<MarkWarning>,
}

/// Normalizes a reader's oxohalogens and adds the stereo `source_stereo`
/// marks state, so that interpretation publishes represented chemistry
/// only. Callers discard the draft on failure.
#[doc(hidden)]
pub fn canonicalize_molecule_for_publication(
    molecule: &mut TopologyEditor,
    geometry: Option<&dyn AtomPositionSource>,
    source_stereo: &[BondMark],
) -> Result<NormalizationReport, ChemistryError> {
    molecule.normalize_oxohalogens();
    normalize_source_stereo(molecule, geometry, source_stereo)
}

/// Adds the stereo elements [`stereo_from_marks`] reads from `marks` to
/// `editor`, as readers do and writers check their marks by.
#[doc(hidden)]
pub fn normalize_source_stereo(
    editor: &mut TopologyEditor,
    geometry: Option<&dyn AtomPositionSource>,
    marks: &[BondMark],
) -> Result<NormalizationReport, ChemistryError> {
    let working = working_topology(editor);
    let MarkedStereo { elements, warnings } = stereo_from_marks(working, geometry, marks)?;
    let mut created_stereo_elements = Vec::with_capacity(elements.len());
    for element in elements {
        let id = editor
            .add_stereo_element(element)
            .map_err(could_not_create_stereo_element)?;
        created_stereo_elements.push(id);
    }
    // Each element was checked against the valid stereo before it.
    debug_assert!(editor
        .as_topology()
        .is_some_and(|working| { kekule_core::topology::validate_represented_stereo(working).is_ok() }));
    Ok(NormalizationReport {
        created_stereo_elements,
        warnings,
    })
}

/// The working state of a reader's draft as a topology, for the kernels
/// that read one. Readers remove no atoms or bonds before they finish.
#[doc(hidden)]
pub fn working_topology(editor: &mut TopologyEditor) -> &Topology {
    editor
        .as_topology()
        .expect("readers remove no atoms or bonds")
}

/// Finishes a reader's draft. A reader drops the draft on failure, so it
/// prunes ineligible stereo in place first, which spares `finish` a copy.
#[doc(hidden)]
pub fn finish_draft(mut editor: TopologyEditor) -> Result<(Topology, EditMap), EditError> {
    crate::stereo::cleanup::prune_ineligible_stereo(&mut editor);
    editor.finish().map_err(|error| error.into_parts().0)
}

/// Sets the Kekulé orders [`localize_aromatic_bonds`] gives a reader's
/// source-aromatic bonds. Callers discard the draft on failure.
#[doc(hidden)]
pub fn localize_source_aromatic_bonds(
    editor: &mut TopologyEditor,
    aromatic_bonds: &BTreeSet<BondIndex>,
) -> Result<(), ChemistryError> {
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
#[doc(hidden)]
pub fn remove_unkept_source_stereo(
    editor: &mut TopologyEditor,
    e_z_double_bonds: &BTreeSet<BondIndex>,
    created: &mut Vec<kekule_core::stereo::StereoElementId>,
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
#[doc(hidden)]
pub fn remove_nonstereogenic_source_stereo(
    editor: &mut TopologyEditor,
    created: &mut Vec<kekule_core::stereo::StereoElementId>,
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
    for id in plan.removed_elements.iter().map(|dense| ids[dense.index()]) {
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
