//! What writers share: the write failures of the molecule-encoding writers
//! (SMILES and Molfile CTABs), and the checks of geometry state a format
//! cannot carry.
use kekule_core::diagnostics::{
    frame_fields, property_fields, structure_omission, DiagnosticKind, Format, FormatError,
    FormatErrorDetail, GeometryField, Omissions, StatePolicies, UnrepresentablePolicy, WriteErrors,
    WriteOmission,
};
use kekule_core::structure::{StructureSet, StructureView};

pub(crate) const MOLFILE_WRITE: WriteErrors = WriteErrors::new(Format::Molfile);

/// Checks the state of the lone structure `view` that `format` cannot carry
/// ([`StatePolicies::check`]).
pub(crate) fn check_geometry_state(
    format: Format,
    view: StructureView<'_>,
    policies: StatePolicies,
) -> Result<Vec<WriteOmission>, FormatError> {
    policies.check(view).map_err(|field| {
        let verb = field.verb();
        let message = format!("The {field} of the structure {verb} no {format} representation.");
        FormatError::write(format, DiagnosticKind::Unsupported, message)
            .with_detail(FormatErrorDetail::UnrepresentableState(field))
    })
}

/// Records or rejects the properties of `set` and of its geometries that a
/// multi-model format cannot carry: the set's own properties, then each
/// geometry's per-atom and own properties. With
/// [`UnrepresentablePolicy::Fail`], returns the 1-based number of the first
/// geometry with such properties and the field, geometry 1 for the set's
/// properties. With [`UnrepresentablePolicy::Omit`], records the omissions,
/// the set's properties counting every geometry.
pub(crate) fn record_structure_set_properties(
    set: &StructureSet,
    policy: UnrepresentablePolicy,
    omissions: &mut Omissions,
) -> Result<(), (usize, GeometryField)> {
    let set_properties = !set.is_empty() && !set.properties().is_empty();
    if policy == UnrepresentablePolicy::Fail {
        if set_properties {
            return Err((1, GeometryField::SetProperties));
        }
        for (index, geometry) in set.iter().enumerate() {
            if let Some(field) = property_fields(geometry).next() {
                return Err((index + 1, field));
            }
        }
        return Ok(());
    }
    if set_properties {
        omissions.record(WriteOmission::GeometryState {
            field: GeometryField::SetProperties,
            geometries: set.len(),
        });
    }
    for geometry in set {
        for field in property_fields(geometry) {
            omissions.record(structure_omission(field, 1));
        }
    }
    Ok(())
}

/// Records or rejects the state of `set` that a multi-model format cannot
/// carry: the geometries' times, steps, velocities, and forces. Its cell
/// records start at the coordinate origin, so the origins of the
/// geometries' cells are recorded under every policy.
///
/// With [`UnrepresentablePolicy::Fail`], returns the 1-based number of the
/// first geometry with such state and the field, checked for each geometry in
/// the order above. With [`UnrepresentablePolicy::Omit`], records the
/// omissions.
pub(crate) fn record_multi_model_structure_set(
    set: &StructureSet,
    policy: UnrepresentablePolicy,
    omissions: &mut Omissions,
) -> Result<(), (usize, GeometryField)> {
    omissions.record(WriteOmission::GeometryState {
        field: GeometryField::CellOrigin,
        geometries: set
            .iter()
            .filter(|view| {
                view.cell()
                    .is_some_and(|cell| !cell.is_at_coordinate_origin())
            })
            .count(),
    });
    if policy == UnrepresentablePolicy::Fail {
        for (index, view) in set.iter().enumerate() {
            if let Some(field) = frame_fields(view).next() {
                return Err((index + 1, field));
            }
        }
        return Ok(());
    }
    for field in [
        GeometryField::Time,
        GeometryField::Step,
        GeometryField::Velocities,
        GeometryField::Forces,
    ] {
        let geometries = set
            .iter()
            .filter(|view| frame_fields(*view).any(|lost| lost == field))
            .count();
        omissions.record(WriteOmission::GeometryState { field, geometries });
    }
    Ok(())
}
