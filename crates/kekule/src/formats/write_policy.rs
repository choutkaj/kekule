//! What writers share: the write failures of the molecule-encoding writers
//! (SMILES and Molfile CTABs), and the checks of geometry state a format
//! cannot carry.
use crate::diagnostics::{
    frame_fields, property_fields, structure_omission, DiagnosticKind, Format, FormatError,
    FormatErrorDetail, GeometryField, LimitExceeded, Omissions, StatePolicies,
    UnrepresentablePolicy, WriteOmission,
};
use crate::perception::{Perceived, Perception};
use crate::structure::{StructureSet, StructureView};
use crate::topology::Topology;

/// Constructors of write-stage [`FormatError`]s for one format, following the
/// writer failure taxonomy: cannot encode, missing perception, limit,
/// inconsistent source, and sink.
#[derive(Debug, Clone, Copy)]
pub(crate) struct WriteErrors(Format);

pub(crate) const SMILES_WRITE: WriteErrors = WriteErrors(Format::Smiles);
pub(crate) const MOLFILE_WRITE: WriteErrors = WriteErrors(Format::Molfile);

impl WriteErrors {
    /// The format, or the requested format version, cannot encode valid
    /// source content without losing or changing it.
    pub(crate) fn unsupported(self, message: impl Into<String>) -> FormatError {
        FormatError::write(self.0, DiagnosticKind::Unsupported, message)
    }

    /// The source lacks perception the writer requires.
    pub(crate) fn missing_perception(self, message: impl Into<String>) -> FormatError {
        FormatError::write(self.0, DiagnosticKind::MissingPerception, message)
    }

    /// A bounded writer calculation could not complete within `limit`;
    /// `subject` starts the sentence, such as `Canonical labeling`.
    pub(crate) fn resource_limit(self, subject: &str, limit: LimitExceeded) -> FormatError {
        FormatError::write(
            self.0,
            DiagnosticKind::Limit,
            format!("{subject} exceeded its {}.", limit.describe()),
        )
        .exceeding(limit)
    }

    /// The source is internally inconsistent or incomplete, for example a
    /// structure without positions for every atom.
    pub(crate) fn invalid_structure(self, message: impl Into<String>) -> FormatError {
        FormatError::write(self.0, DiagnosticKind::Inconsistent, message)
    }

    /// The output sink failed.
    pub(crate) fn io(self, error: std::io::Error) -> FormatError {
        FormatError::sink(self.0, error)
    }
}

/// Fails unless `perception`, when a writer's source names one, was computed
/// for the layout of `topology`: an [`DiagnosticKind::Inconsistent`] write
/// error with the [`TopologyMismatch::Perception`](crate::diagnostics::TopologyMismatch::Perception)
/// as its source.
pub(crate) fn check_perception(
    format: Format,
    topology: &Topology,
    perception: Option<&Perception>,
) -> Result<(), FormatError> {
    match perception {
        Some(perception) => Perceived::new(topology, perception)
            .map(|_| ())
            .map_err(|mismatch| {
                FormatError::write(format, DiagnosticKind::Inconsistent, "").with_source(mismatch)
            }),
        None => Ok(()),
    }
}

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
