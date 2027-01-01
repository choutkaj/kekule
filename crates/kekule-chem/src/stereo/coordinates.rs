//! Read-only stereo inference from coordinates, its explicit
//! materialization into represented stereo, and represented stereo restated
//! as the coordinates show it. [`stereo_from_coordinates`] does it for a
//! structure in one call.
mod inference;

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::structure::Structure;

pub use inference::{
    infer_coordinate_stereo, materialize_coordinate_stereo, state_coordinate_stereo,
    CoordinateStereoMaterializationReport, CoordinateStereoOptions, CoordinateStereoResult,
    CoordinateStereoStatement,
};

/// `structure` with the stereo its coordinates show stated in its topology:
/// [`materialize_coordinate_stereo`] on its topology and positions, with its
/// geometry carried over. Centers and double bonds that already state a
/// configuration keep it, and those the coordinates contradict are
/// reported.
///
/// A structure read from mmCIF, PDB, or XYZ states no stereo, so a Molfile
/// or SD file written from it marks every center as unknown; this states
/// the configurations first.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::stereo::coordinates::stereo_from_coordinates;
/// use kekule::structure::{Positions, Structure};
///
/// // (S)-CHFClBr, drawn in 3D without stereo in its SMILES.
/// let topology = kekule::smiles::read("[H]C(F)(Cl)Br")?;
/// let positions = Positions::from_angstrom([
///     Point3::new(0.0, 0.0, 1.09),
///     Point3::origin(),
///     Point3::new(1.03, 0.0, -0.36),
///     Point3::new(-0.88, 1.45, -0.59),
///     Point3::new(-0.95, -1.65, -0.64),
/// ])?;
/// let structure = Structure::new(topology, positions)?;
/// assert_eq!(structure.topology().stereo_elements().count(), 0);
/// let (stated, report) = stereo_from_coordinates(&structure)?;
/// assert_eq!(report.created_elements.len(), 1);
/// assert_eq!(stated.topology().stereo_elements().count(), 1);
/// assert_eq!(stated.positions(), structure.positions());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`materialize_coordinate_stereo`], and
/// [`ChemistryErrorKind::Edit`] when the geometry cannot be carried over, as
/// for a structure with velocities whose topology gains stereo hydrogens.
pub fn stereo_from_coordinates(
    structure: &Structure,
) -> Result<(Structure, CoordinateStereoMaterializationReport), ChemistryError> {
    let rewrite = materialize_coordinate_stereo(
        structure.topology(),
        structure.positions(),
        &CoordinateStereoOptions::default(),
    )?;
    let stated = structure
        .edited(rewrite.topology, &rewrite.edit_map, &[])
        .map_err(|error| {
            ChemistryError::new(
                ChemistryErrorKind::Edit,
                "Cannot carry the structure's coordinates over to its stated stereo.",
            )
            .with_source(error)
        })?;
    Ok((stated, rewrite.report))
}
