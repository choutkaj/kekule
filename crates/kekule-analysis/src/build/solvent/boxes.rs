use super::center;
use super::packing::not_fully_periodic;
use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::structure::Structure;
use kekule_core::{
    math::{Lattice, PeriodicCell, Vector3},
    units::Length,
};

/// The cell shape for [`BoxSizing::Padding`]. Every shape has the same
/// minimum image distance, the computed width.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum BoxShape {
    /// A cubic cell, the default.
    #[default]
    Cube,
    /// A rhombic dodecahedron with a square xy face, about 71% of the cube volume.
    Dodecahedron,
    /// A truncated octahedron, about 77% of the cube volume.
    Octahedron,
}
/// How [`add_periodic_box`] sizes the box.
#[derive(Debug, Clone)]
pub enum BoxSizing {
    /// An orthorhombic box with these edge lengths, in nm.
    Dimensions(Vector3),
    /// An explicit cell, which must be periodic along all three axes.
    Cell(PeriodicCell),
    /// A box of `shape` sized from the solute; see [`add_periodic_box`].
    Padding {
        /// Minimum separation between periodic solute copies; finite and
        /// positive.
        padding: Length,
        /// The cell shape.
        shape: BoxShape,
    },
}
/// Sets or replaces a fully periodic box without moving atoms or changing
/// the topology.
///
/// The box is centered on the solute's bounding-box midpoint: its origin,
/// an explicit [`BoxSizing::Cell`]'s too, is that midpoint less half the sum
/// of its vectors. Padding sizes the box from the smallest sphere about that
/// midpoint holding the solute: for diameter D and padding p the width is
/// max(D + p, 2p), so p is the minimum separation between periodic solute
/// copies, not a margin on each face. Make wrapped solutes whole before
/// sizing by padding. Explicit dimensions and cells promise no clearance.
///
/// # Errors
///
/// Nothing changes on error: [`AnalysisErrorKind::InvalidOption`] for a
/// padding that is not finite and positive, [`AnalysisErrorKind::Geometry`] when
/// the box vectors form no valid cell or the cell geometry fails
/// numerically, and [`AnalysisErrorKind::NotFullyPeriodic`] for a
/// [`BoxSizing::Cell`] that is not periodic along all three axes.
pub fn add_periodic_box(
    structure: &mut Structure,
    options: &BoxSizing,
) -> Result<(), AnalysisError> {
    let points = structure.positions().values();
    let center = center(points).map_err(AnalysisError::geometry)?;
    let cell = match options {
        BoxSizing::Dimensions(lengths) => {
            PeriodicCell::orthorhombic(*lengths, [true; 3]).map_err(AnalysisError::geometry)?
        }
        BoxSizing::Cell(cell) => *cell,
        BoxSizing::Padding { padding, shape } => {
            let padding = padding.as_nm();
            if !padding.is_finite() || padding <= 0.0 {
                return Err(AnalysisError::new(
                    AnalysisErrorKind::InvalidOption,
                    "The padding is not finite and positive.",
                ));
            }
            let radius = points
                .iter()
                .map(|p| (*p - center).norm())
                .fold(0.0_f64, f64::max);
            let width = (2.0 * radius + padding).max(2.0 * padding);
            let vectors = match shape {
                BoxShape::Cube => [
                    Vector3::new(1.0, 0.0, 0.0),
                    Vector3::new(0.0, 1.0, 0.0),
                    Vector3::new(0.0, 0.0, 1.0),
                ],
                BoxShape::Dodecahedron => [
                    Vector3::new(1.0, 0.0, 0.0),
                    Vector3::new(0.0, 1.0, 0.0),
                    Vector3::new(0.5, 0.5, 0.5 * 2.0_f64.sqrt()),
                ],
                BoxShape::Octahedron => [
                    Vector3::new(1.0, 0.0, 0.0),
                    Vector3::new(1.0 / 3.0, 2.0 * 2.0_f64.sqrt() / 3.0, 0.0),
                    Vector3::new(-1.0 / 3.0, 2.0_f64.sqrt() / 3.0, 6.0_f64.sqrt() / 3.0),
                ],
            }
            .map(|v| v * width);
            PeriodicCell::new(vectors, [true; 3]).map_err(AnalysisError::geometry)?
        }
    };
    if cell.periodic_axes() != [true; 3] {
        return Err(not_fully_periodic());
    }
    let [a, b, c] = cell.vectors();
    let cell = cell
        .with_origin(center - (a + b + c) * 0.5)
        .map_err(AnalysisError::geometry)?;
    Lattice::new(cell).map_err(AnalysisError::geometry)?;
    structure.geometry_mut().set_cell(Some(cell));
    Ok(())
}
