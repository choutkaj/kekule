//! Stereo inferred from positions, and its materialization.

use crate::perception::Perceived;
use kekule_core::stereo::has_allene_stereo;
use kekule_core::stereo::has_double_bond_stereo;
use kekule_core::stereo::has_tetrahedral_stereo;
use kekule_core::stereo::AlleneStereo;
use kekule_core::stereo::AxisStereo;
use kekule_core::stereo::DoubleBondStereo;
use kekule_core::stereo::StereoCarrier;
use kekule_core::stereo::StereoElement;
use kekule_core::stereo::StereoElementId;
use kekule_core::stereo::StereoElementKind;
use kekule_core::stereo::TetrahedralStereo;
use std::collections::BTreeMap;

use crate::diagnostics::ChemistryError;
use crate::stereo::cleanup::{
    allene_orientation_at, axis_orientation_in, coordinates_contradict,
    detect_stereo_candidates_with, double_bond_orientation_at, mapped_stereo_elements,
    perceived_for_stereo, plan_stereo_cleanup, stereogenic_axes, tetrahedral_orientation_at,
    StereoCandidate, StereoDetectionOptions, StereoSearchOptions,
};
use crate::stereo::marks::AtomPositionSource;
use kekule_core::diagnostics::{Countable, LengthMismatch};
use kekule_core::math::Point3;
use kekule_core::structure::Positions;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::{EditMap, Topology, TopologyEditor};

mod stated;
pub use stated::{state_coordinate_stereo, CoordinateStereoStatement};

/// Options for read-only coordinate-derived stereo inference.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CoordinateStereoOptions {
    /// Infer the conservative coordinate-axis subset in addition to
    /// tetrahedral and double-bond stereo.
    pub infer_axes: bool,
}

/// Coordinate-derived stereo for the foci the molecule leaves unasserted, and
/// the asserted stereo the coordinates contradict.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoResult {
    /// New elements for stereocenters, double bonds, and (when enabled) axes
    /// without a stereo element, ready to materialize.
    pub elements: Vec<StereoElement>,
    /// Existing specified elements whose configuration is the opposite of the
    /// one their carriers have in the coordinates, in element order. Unknown
    /// configurations and degenerate or flat geometry are never contradictions.
    pub disagreements: Vec<StereoElementId>,
}

/// Stereo elements created by an explicit coordinate-stereo materialization.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoMaterializationReport {
    /// The stereo elements added, by their IDs in the new topology, in
    /// creation order.
    pub created_elements: Vec<StereoElementId>,
    /// Existing elements the coordinates contradict, by their IDs in the
    /// source molecule; materialization leaves them unchanged. See
    /// [`CoordinateStereoResult::disagreements`].
    pub disagreements: Vec<StereoElementId>,
}

/// Infers coordinate-derived stereo without changing the molecule.
///
/// Only foci without a stereo element are inferred: an asserted center,
/// double bond, or axis keeps its element, including an explicitly unknown
/// configuration, so the result can be materialized as is. A configuration
/// the others fix, as at the bridgeheads of a chiral
/// bicyclo[2.2.2]octane-2,6-diol, is not inferred, as interpretation drops
/// it. Asserted
/// configurations the coordinates contradict are reported in
/// [`CoordinateStereoResult::disagreements`] rather than overridden.
///
/// `options` selects whether axes are inferred. Asserted axes are compared
/// with the coordinates whether or not axis inference is enabled.
///
/// `positions` must be dense and follow the molecule's atom iteration order.
///
/// # Errors
///
/// - [`ChemistryErrorKind::LengthMismatch`](crate::diagnostics::ChemistryErrorKind::LengthMismatch) when `positions` does
///   not hold one position per atom.
/// - [`ChemistryErrorKind::InvalidStereo`](crate::diagnostics::ChemistryErrorKind::InvalidStereo) when represented stereo fails
///   stereo validation.
/// - The errors of [`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates) when perceiving a temporary
///   copy or detecting candidates fails.
pub fn infer_coordinate_stereo(
    mol: &Topology,
    positions: &Positions,
    options: &CoordinateStereoOptions,
) -> Result<CoordinateStereoResult, ChemistryError> {
    if positions.len() != mol.atom_count() {
        return Err(ChemistryError::length_mismatch(LengthMismatch::new(
            Countable::Position,
            mol.atom_count(),
            positions.len(),
        )));
    }
    kekule_core::topology::validate_represented_stereo(mol)
        .map_err(crate::stereo::cleanup::error::invalid_stereo)?;
    let perception = perceived_for_stereo(mol)?;
    let mol = Perceived::unchecked(mol, &perception);
    let candidates = detect_stereo_candidates_with(
        mol.topology(),
        &StereoDetectionOptions {
            perception: Some(&perception),
            ..StereoDetectionOptions::default()
        },
    )?;
    let axes = if options.infer_axes {
        stereogenic_axes(mol, StereoSearchOptions::default())?
    } else {
        Vec::new()
    };
    let source = MoleculePositions::new(&mol, positions);
    let disagreements = mol
        .stereo_elements()
        .filter(|(_, element)| coordinates_contradict(&mol, &source, &element.kind))
        .map(|(id, _)| id)
        .collect();
    let elements = infer_coordinate_stereo_elements(&mol, &source, &axes, &candidates);
    Ok(CoordinateStereoResult {
        elements: without_dependent_configurations(&mol, elements, StereoSearchOptions::default()),
        disagreements,
    })
}

/// Drops the inferred configurations that the others fix, as interpretation
/// drops such assertions: the bridgeheads of a chiral
/// bicyclo[2.2.2]octane-2,6-diol follow its carbinols. So a molecule read from
/// coordinates has the canonical SMILES of the molecule read from its
/// SMILES. Keeps every inference when the analysis fails.
fn without_dependent_configurations(
    mol: &Topology,
    elements: Vec<StereoElement>,
    options: StereoSearchOptions,
) -> Vec<StereoElement> {
    if elements.is_empty() {
        return elements;
    }
    let mut staged = mol.edit();
    let mut ids = Vec::with_capacity(elements.len());
    for element in &elements {
        match staged.add_stereo_element(element.clone()) {
            Ok(id) => ids.push(id),
            Err(_) => return elements,
        }
    }
    let working = staged.as_topology().expect("the draft only adds stereo");
    let Ok(plan) = plan_stereo_cleanup(working, &options) else {
        return elements;
    };
    elements
        .into_iter()
        .zip(ids)
        .filter(|(_, id)| !plan.removed_elements.contains(id))
        .map(|(element, _)| element)
        .collect()
}

/// Materializes inferred coordinate stereo as represented chemistry: a new
/// topology with the stereo, its [`EditMap`] from `molecule`, and what was
/// added.
///
/// Adds elements only for unasserted foci; asserted stereo, including
/// configurations the coordinates contradict, is left unchanged and the
/// contradictions are reported. See [`infer_coordinate_stereo`]. The new
/// topology is finished as [`TopologyEditor::finish`] finishes any edit, so
/// it keeps no added element that publication prunes as ineligible.
///
/// `options` selects whether axes are inferred, as for
/// [`infer_coordinate_stereo`].
///
/// `positions` must be dense and follow `molecule`'s atom iteration order.
///
/// # Errors
///
/// The errors of [`infer_coordinate_stereo`];
/// [`ChemistryErrorKind::Edit`](crate::diagnostics::ChemistryErrorKind::Edit) when an inferred element cannot be
/// added; [`ChemistryErrorKind::InvalidStereo`](crate::diagnostics::ChemistryErrorKind::InvalidStereo) when the result fails stereo
/// validation; and [`ChemistryErrorKind::Edit`](crate::diagnostics::ChemistryErrorKind::Edit) when the topology with
/// it cannot be finished.
pub fn materialize_coordinate_stereo(
    molecule: &Topology,
    positions: &Positions,
    options: &CoordinateStereoOptions,
) -> Result<(Topology, EditMap, CoordinateStereoMaterializationReport), ChemistryError> {
    let inferred = infer_coordinate_stereo(molecule, positions, options)?;
    let mut editor = molecule.edit();
    let created_elements = add_inferred(&mut editor, inferred.elements)?;
    editor
        .validate_stereo()
        .map_err(crate::stereo::cleanup::error::invalid_stereo)?;
    let (published, map, ids) = publish_stereo_edit(editor)?;
    Ok((
        published,
        map,
        CoordinateStereoMaterializationReport {
            created_elements: created_elements.into_iter().filter_map(&ids).collect(),
            disagreements: inferred.disagreements,
        },
    ))
}

/// Adds inferred stereo elements to `editor`, returning their IDs.
fn add_inferred(
    editor: &mut TopologyEditor,
    elements: Vec<StereoElement>,
) -> Result<Vec<StereoElementId>, ChemistryError> {
    elements
        .into_iter()
        .map(|element| {
            editor
                .add_stereo_element(element)
                .map_err(crate::stereo::cleanup::error::could_not_create_element)
        })
        .collect()
}

/// Finishes an editor whose edit changed only stereo, with the published ID
/// of each of its stereo elements that publication keeps.
///
/// Publication keeps atoms and bonds and keeps the order of the stereo
/// elements it keeps, so it can renumber only past an element it prunes.
pub(super) fn publish_stereo_edit(
    editor: TopologyEditor,
) -> Result<
    (
        Topology,
        EditMap,
        impl Fn(StereoElementId) -> Option<StereoElementId>,
    ),
    ChemistryError,
> {
    let before = editor
        .stereo_elements()
        .map(|(id, element)| (id, element.clone()))
        .collect::<Vec<_>>();
    let (published, map) = crate::normalization::finish_draft(editor)
        .map_err(crate::stereo::cleanup::error::could_not_finish)?;
    let ids = mapped_stereo_elements(
        before.iter().map(|(id, element)| (*id, element)),
        &map,
        &published,
    )
    .into_iter()
    .collect::<BTreeMap<_, _>>();
    Ok((published, map, move |id| ids.get(&id).copied()))
}

struct MoleculePositions<'a> {
    atom_to_dense: Vec<Option<usize>>,
    positions: &'a Positions,
}

impl<'a> MoleculePositions<'a> {
    fn new(molecule: &Topology, positions: &'a Positions) -> Self {
        debug_assert_eq!(molecule.atom_count(), positions.len());
        let capacity = molecule
            .atom_ids()
            .map(AtomIndex::index)
            .max()
            .map_or(0, |index| index + 1);
        let mut atom_to_dense = vec![None; capacity];
        for (dense_index, atom) in molecule.atom_ids().enumerate() {
            atom_to_dense[atom.index()] = Some(dense_index);
        }
        Self {
            atom_to_dense,
            positions,
        }
    }
}

impl AtomPositionSource for MoleculePositions<'_> {
    fn position_value(&self, atom: AtomIndex) -> Option<Point3> {
        let index = self.atom_to_dense.get(atom.index()).copied().flatten()?;
        self.positions.get(index)
    }
}

fn infer_coordinate_stereo_elements(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    axes: &[StereoCandidate],
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    assigned.extend(infer_coordinate_tetrahedral(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_double_bonds(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_allenes(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_axes(mol, coordinates, axes));
    assigned
}

fn infer_coordinate_allenes(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates {
        let StereoCandidate::Allene {
            center,
            left,
            right,
            left_carriers,
            right_carriers,
        } = candidate
        else {
            continue;
        };
        if has_allene_stereo(mol, *center) {
            continue;
        }
        let (Some(left_carrier), Some(right_carrier)) = (
            first_atom_carrier(left_carriers),
            first_atom_carrier(right_carriers),
        ) else {
            continue;
        };
        let mut stereo = AlleneStereo {
            center: *center,
            left: *left,
            right: *right,
            left_carrier: StereoCarrier::Atom(left_carrier),
            right_carrier: StereoCarrier::Atom(right_carrier),
            orientation: None,
        };
        stereo.orientation = allene_orientation_at(mol, coordinates, &stereo);
        if stereo.orientation.is_some() {
            assigned.push(StereoElement::new(StereoElementKind::Allene(stereo)));
        }
    }
    assigned
}

fn infer_coordinate_tetrahedral(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates.iter().cloned() {
        let StereoCandidate::Tetrahedral { center, carriers } = candidate else {
            continue;
        };
        if has_tetrahedral_stereo(mol, center) {
            continue;
        }
        let Some(orientation) = tetrahedral_orientation_at(mol, coordinates, center, &carriers)
        else {
            continue;
        };
        assigned.push(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: carriers
                    .try_into()
                    .expect("tetrahedral candidates have four carriers"),
                orientation: Some(orientation),
            },
        )));
    }
    assigned
}

fn infer_coordinate_double_bonds(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates.iter().cloned() {
        let StereoCandidate::DoubleBond {
            bond,
            left,
            right,
            left_carriers,
            right_carriers,
        } = candidate
        else {
            continue;
        };
        if has_double_bond_stereo(mol, bond) {
            continue;
        }
        let Some(left_carrier) = first_atom_carrier(&left_carriers) else {
            continue;
        };
        let Some(right_carrier) = first_atom_carrier(&right_carriers) else {
            continue;
        };
        let mut stereo = DoubleBondStereo {
            bond,
            left,
            right,
            left_carrier: StereoCarrier::Atom(left_carrier),
            right_carrier: StereoCarrier::Atom(right_carrier),
            orientation: None,
        };
        stereo.orientation = double_bond_orientation_at(mol, coordinates, &stereo);
        if stereo.orientation.is_some() {
            assigned.push(StereoElement::new(StereoElementKind::DoubleBond(stereo)));
        }
    }
    assigned
}

fn infer_coordinate_axes(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    axes: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in axes {
        let StereoCandidate::DoubleBond {
            bond: axis,
            left_carriers,
            right_carriers,
            ..
        } = candidate
        else {
            continue;
        };
        let (Some(left_reference), Some(right_reference)) = (
            first_atom_carrier(left_carriers),
            first_atom_carrier(right_carriers),
        ) else {
            continue;
        };
        let Some(orientation) = mol.bond(*axis).and_then(|bond| {
            axis_orientation_in(mol, coordinates, bond, left_reference, right_reference)
        }) else {
            continue;
        };
        assigned.push(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis: *axis,
            carriers: [
                StereoCarrier::Atom(left_reference),
                StereoCarrier::Atom(right_reference),
            ],
            orientation: Some(orientation),
        })));
    }
    assigned
}

fn first_atom_carrier(carriers: &[StereoCarrier]) -> Option<AtomIndex> {
    carriers.iter().find_map(|carrier| match carrier {
        StereoCarrier::Atom(atom) => Some(*atom),
        StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => None,
    })
}

#[cfg(test)]
mod tests;
