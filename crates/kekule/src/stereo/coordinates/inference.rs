//! Stereo inferred from positions, and its materialization.
use std::fmt;

use crate::algorithms::{
    allene_orientation_at, axis_orientation_in, coordinates_contradict, detect_stereo_candidates,
    double_bond_orientation_at, perceived_for_stereo, stereo_cleanup_plan, stereogenic_axes,
    tetrahedral_orientation_at, AtomPositionSource, StereoCandidate, StereoSearchError,
    StereoSearchOptions,
};
use crate::failure::{Countable, LengthMismatch};
use crate::math::Point3;
use crate::molecule::*;
use crate::structure::Positions;

mod stated;
pub use stated::{state_coordinate_stereo, CoordinateStereoStatement};

/// Options for read-only coordinate-derived stereo inference.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CoordinateStereoOptions {
    infer_axes: bool,
    perception: StereoSearchOptions,
}

impl CoordinateStereoOptions {
    /// Infer the conservative coordinate-axis subset in addition to
    /// tetrahedral and double-bond stereo.
    pub const fn infer_axes(&self) -> bool {
        self.infer_axes
    }

    /// Sets [`Self::infer_axes`].
    #[must_use]
    pub const fn with_infer_axes(mut self, infer_axes: bool) -> Self {
        self.infer_axes = infer_axes;
        self
    }

    /// Bounds for chemical candidate perception before coordinate inference.
    pub const fn perception(&self) -> StereoSearchOptions {
        self.perception
    }

    /// Sets [`Self::perception`].
    #[must_use]
    pub const fn with_perception(mut self, perception: StereoSearchOptions) -> Self {
        self.perception = perception;
        self
    }
}

/// Coordinate-derived stereo for the foci the molecule leaves unasserted, and
/// the asserted stereo the coordinates contradict.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoResult {
    pub(crate) elements: Vec<StereoElement>,
    pub(crate) disagreements: Vec<StereoElementId>,
}

impl CoordinateStereoResult {
    /// New elements for stereocenters, double bonds, and (when enabled) axes
    /// without a stereo element, ready to materialize.
    pub fn elements(&self) -> &[StereoElement] {
        &self.elements
    }

    /// Existing specified elements whose configuration is the opposite of the
    /// one their carriers have in the coordinates, in element order. Unknown
    /// configurations and degenerate or flat geometry are never contradictions.
    pub fn disagreements(&self) -> &[StereoElementId] {
        &self.disagreements
    }
}

/// Stereo elements created by an explicit coordinate-stereo materialization.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoMaterializationReport {
    pub(crate) created_elements: Vec<StereoElementId>,
    pub(crate) disagreements: Vec<StereoElementId>,
}

impl CoordinateStereoMaterializationReport {
    /// The stereo elements added to the editor, in creation order.
    pub fn created_elements(&self) -> &[StereoElementId] {
        &self.created_elements
    }

    /// Existing elements the coordinates contradict; materialization leaves
    /// them unchanged. See [`CoordinateStereoResult::disagreements`].
    pub fn disagreements(&self) -> &[StereoElementId] {
        &self.disagreements
    }
}

/// Failure while inferring or explicitly materializing coordinate stereo.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum CoordinateStereoError {
    /// Stereo candidate detection failed; see the source.
    Perception(StereoSearchError),
    /// `positions` does not hold one position per atom.
    PositionCountMismatch(LengthMismatch),
    /// Represented stereo fails validation before or after materialization;
    /// see the source.
    InvalidStereo(StereoValidationError),
    /// Adding an inferred stereo element to the editor failed; see the source.
    CouldNotCreateElement(MoleculeError),
}

impl fmt::Display for CoordinateStereoError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Perception(_) => {
                formatter.write_str("Cannot find the stereo elements of the molecule.")
            }
            Self::PositionCountMismatch(error) => error.fmt(formatter),
            Self::InvalidStereo(_) => formatter.write_str("The represented stereo is invalid."),
            Self::CouldNotCreateElement(_) => {
                formatter.write_str("Cannot add a stereo element perceived from coordinates.")
            }
        }
    }
}

impl std::error::Error for CoordinateStereoError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception(error) => Some(error),
            Self::PositionCountMismatch { .. } => None,
            Self::InvalidStereo(error) => Some(error),
            Self::CouldNotCreateElement(error) => Some(error),
        }
    }
}

impl From<StereoValidationError> for CoordinateStereoError {
    fn from(error: StereoValidationError) -> Self {
        Self::InvalidStereo(error)
    }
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
/// - [`CoordinateStereoError::PositionCountMismatch`] when `positions` does
///   not hold one position per atom.
/// - [`CoordinateStereoError::InvalidStereo`] when represented stereo fails
///   stereo validation.
/// - [`CoordinateStereoError::Perception`] when perceiving a temporary copy or
///   detecting candidates fails; see [`detect_stereo_candidates`].
pub fn infer_coordinate_stereo(
    mol: &Molecule,
    positions: &Positions,
    options: CoordinateStereoOptions,
) -> Result<CoordinateStereoResult, CoordinateStereoError> {
    if positions.len() != mol.atom_count() {
        return Err(CoordinateStereoError::PositionCountMismatch(
            LengthMismatch::new(Countable::Position, mol.atom_count(), positions.len()),
        ));
    }
    crate::molecule::validate_represented_stereo(mol.graph())?;
    let perceived = perceived_for_stereo(mol).map_err(CoordinateStereoError::Perception)?;
    let mol = perceived.as_ref();
    let candidates = detect_stereo_candidates(mol, options.perception)
        .map_err(CoordinateStereoError::Perception)?;
    let axes = if options.infer_axes {
        stereogenic_axes(mol, options.perception).map_err(CoordinateStereoError::Perception)?
    } else {
        Vec::new()
    };
    let source = MoleculePositions::new(mol, positions);
    let disagreements = mol
        .stereo_elements()
        .filter(|(_, element)| coordinates_contradict(mol, &source, &element.kind))
        .map(|(id, _)| id)
        .collect();
    let elements = infer_coordinate_stereo_elements(mol, &source, &axes, &candidates);
    Ok(CoordinateStereoResult {
        elements: without_dependent_configurations(mol, elements, options.perception),
        disagreements,
    })
}

/// Drops the inferred configurations that the others fix, as interpretation
/// drops such assertions: the bridgeheads of a chiral
/// bicyclo[2.2.2]octane-2,6-diol follow its carbinols. So a molecule read from
/// coordinates has the canonical SMILES of the molecule read from its
/// SMILES. Keeps every inference when the analysis fails.
fn without_dependent_configurations(
    mol: &Molecule,
    elements: Vec<StereoElement>,
    options: StereoSearchOptions,
) -> Vec<StereoElement> {
    if elements.is_empty() {
        return elements;
    }
    let mut staged = mol.to_editor();
    let mut ids = Vec::with_capacity(elements.len());
    for element in &elements {
        match staged.add_stereo_element(element.clone()) {
            Ok(id) => ids.push(id),
            Err(_) => return elements,
        }
    }
    let Ok(plan) = stereo_cleanup_plan(&staged, options) else {
        return elements;
    };
    elements
        .into_iter()
        .zip(ids)
        .filter(|(_, id)| !plan.removed_elements().contains(id))
        .map(|(element, _)| element)
        .collect()
}

/// Materializes inferred coordinate stereo as represented chemistry.
///
/// Adds elements only for unasserted foci; asserted stereo, including
/// configurations the coordinates contradict, is left unchanged and the
/// contradictions are reported. See [`infer_coordinate_stereo`].
///
/// `options` selects whether axes are inferred, as for
/// [`infer_coordinate_stereo`].
///
/// `positions` must be dense and follow the edited molecule's atom iteration
/// order. The operation is transactional: on failure the editor is unchanged.
///
/// # Errors
///
/// The errors of [`infer_coordinate_stereo`];
/// [`CoordinateStereoError::CouldNotCreateElement`] when the editor rejects an
/// inferred element; and [`CoordinateStereoError::InvalidStereo`] when the
/// result fails stereo validation.
pub fn materialize_coordinate_stereo(
    editor: &mut MoleculeEditor,
    positions: &Positions,
    options: CoordinateStereoOptions,
) -> Result<CoordinateStereoMaterializationReport, CoordinateStereoError> {
    let (snapshot, compaction) = editor.snapshot();
    let inferred = infer_coordinate_stereo(&snapshot, positions, options)?;
    let mut staged = editor.clone();
    let mut created_elements = Vec::with_capacity(inferred.elements.len());
    for mut element in inferred.elements {
        compaction.restore_draft_references(&mut element);
        let id = staged
            .add_stereo_element(element)
            .map_err(CoordinateStereoError::CouldNotCreateElement)?;
        created_elements.push(id);
    }
    crate::molecule::validate_represented_stereo(staged.graph())?;
    *editor = staged;
    Ok(CoordinateStereoMaterializationReport {
        created_elements,
        disagreements: inferred
            .disagreements
            .into_iter()
            .map(|id| compaction.draft_stereo_element(id))
            .collect(),
    })
}

struct MoleculePositions<'a> {
    atom_to_dense: Vec<Option<usize>>,
    positions: &'a Positions,
}

impl<'a> MoleculePositions<'a> {
    fn new(molecule: &Molecule, positions: &'a Positions) -> Self {
        debug_assert_eq!(molecule.atom_count(), positions.len());
        let capacity = molecule
            .atom_ids()
            .map(AtomId::index)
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
    fn position_value(&self, atom: AtomId) -> Option<Point3> {
        let index = self.atom_to_dense.get(atom.index()).copied().flatten()?;
        self.positions.get(index).map(|point| point.into_value())
    }
}

fn infer_coordinate_stereo_elements(
    mol: &Molecule,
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
    mol: &Molecule,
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
        if has_allene_stereo(mol.graph(), *center) {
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
        stereo.orientation = allene_orientation_at(mol.graph(), coordinates, &stereo);
        if stereo.orientation.is_some() {
            assigned.push(StereoElement::new(StereoElementKind::Allene(stereo)));
        }
    }
    assigned
}

fn infer_coordinate_tetrahedral(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates.iter().cloned() {
        let StereoCandidate::Tetrahedral { center, carriers } = candidate else {
            continue;
        };
        if has_tetrahedral_stereo(mol.graph(), center) {
            continue;
        }
        let Some(orientation) =
            tetrahedral_orientation_at(mol.graph(), coordinates, center, &carriers)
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
    mol: &Molecule,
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
        if has_double_bond_stereo(mol.graph(), bond) {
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
        stereo.orientation = double_bond_orientation_at(mol.graph(), coordinates, &stereo);
        if stereo.orientation.is_some() {
            assigned.push(StereoElement::new(StereoElementKind::DoubleBond(stereo)));
        }
    }
    assigned
}

fn infer_coordinate_axes(
    mol: &Molecule,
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

fn first_atom_carrier(carriers: &[StereoCarrier]) -> Option<AtomId> {
    carriers.iter().find_map(|carrier| match carrier {
        StereoCarrier::Atom(atom) => Some(*atom),
        StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => None,
    })
}

#[cfg(test)]
mod tests;
