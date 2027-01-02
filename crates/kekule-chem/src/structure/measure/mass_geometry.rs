//! Mass-weighted geometry: [`center_of_mass`] and [`radius_of_gyration`].

use kekule_core::diagnostics::GeometryError;
use kekule_core::math::Point3;
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, AtomSelection};
use kekule_core::units::Length;

use crate::descriptors::atom_masses;
use crate::diagnostics::ChemistryError;

#[cfg(doc)]
use crate::diagnostics::ChemistryErrorKind;
use crate::perception::{Perceived, Perception};

/// The mass-weighted center of `view`'s atoms in nm, as the structure's
/// positions are: the mean of their positions weighted by atomic mass, every
/// hydrogen included, as
/// [`average_mass`](crate::descriptors::average_mass) weighs them. An
/// implicit hydrogen has no position, so its mass sits at its atom.
///
/// [`center_of_mass_of`] takes a selection, such as one ligand's atoms.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::perception::Perception;
/// use kekule::structure::{measure::center_of_mass, Positions, Structure};
///
/// // Carbon monoxide along x, in Å.
/// let topology = kekule::smiles::read("[C-]#[O+]")?;
/// let perception = Perception::perceive(&topology)?;
/// let positions = Positions::from_angstrom([Point3::origin(), Point3::new(1.13, 0.0, 0.0)])?;
/// let structure = Structure::new(topology, positions)?;
/// let center = center_of_mass(&structure, &perception)?;
/// // In nm, nearer the heavier oxygen than the midpoint at 0.0565 nm.
/// assert!((center.x - 0.0645).abs() < 1e-3, "{center:?}");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`ChemistryErrorKind::TopologyMismatch`] when `perception` was computed
/// for another topology, the mass errors of
/// [`average_mass`](crate::descriptors::average_mass), and
/// [`ChemistryErrorKind::Geometry`] for a structure without atoms, whose
/// center is undefined.
pub fn center_of_mass<'v>(
    view: impl Into<StructureView<'v>>,
    perception: &Perception,
) -> Result<Point3, ChemistryError> {
    let view = view.into();
    let weighted = weighted_points(view, perception, None)?;
    centroid(&weighted)
}

/// [`center_of_mass`] over `selection`'s atoms alone.
///
/// # Errors
///
/// As [`center_of_mass`], with
/// [`ChemistryErrorKind::TopologyMismatch`] when `selection` names another
/// topology and [`ChemistryErrorKind::Geometry`] for an empty selection.
pub fn center_of_mass_of<'v>(
    view: impl Into<StructureView<'v>>,
    perception: &Perception,
    selection: &AtomSelection,
) -> Result<Point3, ChemistryError> {
    let view = view.into();
    let weighted = weighted_points(view, perception, Some(selection))?;
    centroid(&weighted)
}

/// The mass-weighted radius of gyration of `view`'s atoms, the
/// root-mean-square distance of their mass from [`center_of_mass`]. It
/// measures how far a molecule's mass spreads, and is zero for a single
/// atom.
///
/// Every hydrogen counts, an implicit one at its atom's position. Cells are
/// ignored, so image a periodic structure first.
///
/// [`radius_of_gyration_of`] takes a selection.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::perception::Perception;
/// use kekule::structure::{measure::radius_of_gyration, Positions, Structure};
///
/// // Molecular hydrogen: each atom is half the bond length from the centre.
/// let topology = kekule::smiles::read("[H][H]")?;
/// let perception = Perception::perceive(&topology)?;
/// let positions = Positions::from_angstrom([Point3::origin(), Point3::new(0.74, 0.0, 0.0)])?;
/// let structure = Structure::new(topology, positions)?;
/// let radius = radius_of_gyration(&structure, &perception)?;
/// assert!((radius.as_angstrom() - 0.37).abs() < 1e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// As [`center_of_mass`].
pub fn radius_of_gyration<'v>(
    view: impl Into<StructureView<'v>>,
    perception: &Perception,
) -> Result<Length, ChemistryError> {
    let view = view.into();
    let weighted = weighted_points(view, perception, None)?;
    gyration(&weighted)
}

/// [`radius_of_gyration`] over `selection`'s atoms alone.
///
/// # Errors
///
/// As [`center_of_mass_of`].
pub fn radius_of_gyration_of<'v>(
    view: impl Into<StructureView<'v>>,
    perception: &Perception,
    selection: &AtomSelection,
) -> Result<Length, ChemistryError> {
    let view = view.into();
    let weighted = weighted_points(view, perception, Some(selection))?;
    gyration(&weighted)
}

/// The mass and position of each atom in scope, in atom order.
fn weighted_points(
    view: StructureView<'_>,
    perception: &Perception,
    selection: Option<&AtomSelection>,
) -> Result<Vec<(f64, Point3)>, ChemistryError> {
    let topology = view.topology();
    let molecule = Perceived::paired(topology, perception)?;
    if let Some(selection) = selection {
        selection
            .ensure_compatible(&view.shared_topology())
            .map_err(|_| {
                ChemistryError::topology_mismatch(
                    kekule_core::diagnostics::TopologyMismatch::Selection,
                )
            })?;
    }
    let atoms = match selection {
        Some(selection) => selection.indices().to_vec(),
        None => topology.atom_indices().collect(),
    };
    // Only the atoms measured: an atom left out of a selection need not
    // have a known mass.
    let mut wanted = vec![false; topology.atom_count()];
    for &atom in &atoms {
        wanted[atom.index()] = true;
    }
    let masses = atom_masses(molecule, &wanted)?;
    atoms
        .into_iter()
        .map(|atom| Ok((masses[atom.index()], position(view, atom)?)))
        .collect()
}

fn position(view: StructureView<'_>, atom: AtomIndex) -> Result<Point3, ChemistryError> {
    view.position(atom)
        .ok_or_else(|| ChemistryError::geometry(GeometryError::missing_atom(atom)))
}

/// The mass-weighted center of `weighted`.
fn centroid(weighted: &[(f64, Point3)]) -> Result<Point3, ChemistryError> {
    let total = total_mass(weighted)?;
    let mut center = Point3::origin();
    for &(mass, point) in weighted {
        center.x += mass * point.x;
        center.y += mass * point.y;
        center.z += mass * point.z;
    }
    let center = Point3::new(center.x / total, center.y / total, center.z / total);
    if !center.is_finite() {
        return Err(ChemistryError::geometry(GeometryError::numerical_failure()));
    }
    Ok(center)
}

/// The mass-weighted radius of gyration of `weighted`.
fn gyration(weighted: &[(f64, Point3)]) -> Result<Length, ChemistryError> {
    let total = total_mass(weighted)?;
    let center = centroid(weighted)?;
    let spread = weighted
        .iter()
        .map(|&(mass, point)| mass * (point - center).norm_squared())
        .sum::<f64>();
    let radius = (spread / total).sqrt();
    if !radius.is_finite() {
        return Err(ChemistryError::geometry(GeometryError::numerical_failure()));
    }
    Ok(Length::from_nm(radius))
}

/// The total mass of `weighted`, which must be positive.
fn total_mass(weighted: &[(f64, Point3)]) -> Result<f64, ChemistryError> {
    let total = weighted.iter().map(|&(mass, _)| mass).sum::<f64>();
    if weighted.is_empty() || total <= 0.0 || !total.is_finite() {
        return Err(ChemistryError::geometry(
            GeometryError::degenerate_geometry(),
        ));
    }
    Ok(total)
}
