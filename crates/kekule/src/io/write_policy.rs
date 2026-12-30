//! Failures of the molecule-encoding writers (SMILES and Molfile CTABs).
use crate::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, GeometryField, LimitExceeded,
    Omissions, UnrepresentablePolicy, WriteOmission,
};
use crate::structure::{StructureSet, StructureView};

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

/// The geometry state a format carries beyond positions, for
/// [`StatePolicies`]. Per-atom and set properties are never carried.
///
/// Start from [`Self::POSITIONS`] and add what the format carries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Carries {
    pub(crate) cell: bool,
    pub(crate) time: bool,
    pub(crate) step: bool,
    pub(crate) velocities: bool,
    pub(crate) forces: bool,
    /// Occupancies and B factors.
    pub(crate) sites: bool,
    /// A geometry's or frame's own properties.
    pub(crate) properties: bool,
}

impl Carries {
    /// A format of positions alone.
    pub const POSITIONS: Self = Self {
        cell: false,
        time: false,
        step: false,
        velocities: false,
        forces: false,
        sites: false,
        properties: false,
    };

    /// Whether the format carries a periodic cell.
    #[must_use]
    pub const fn with_cell(mut self, carried: bool) -> Self {
        self.cell = carried;
        self
    }

    /// Whether the format carries a time.
    #[must_use]
    pub const fn with_time(mut self, carried: bool) -> Self {
        self.time = carried;
        self
    }

    /// Whether the format carries an MD step.
    #[must_use]
    pub const fn with_step(mut self, carried: bool) -> Self {
        self.step = carried;
        self
    }

    /// Whether the format carries velocities.
    #[must_use]
    pub const fn with_velocities(mut self, carried: bool) -> Self {
        self.velocities = carried;
        self
    }

    /// Whether the format carries forces.
    #[must_use]
    pub const fn with_forces(mut self, carried: bool) -> Self {
        self.forces = carried;
        self
    }

    /// Whether the format carries occupancies and B factors.
    #[must_use]
    pub const fn with_sites(mut self, carried: bool) -> Self {
        self.sites = carried;
        self
    }

    /// Whether the format carries a geometry's own properties.
    #[must_use]
    pub const fn with_properties(mut self, carried: bool) -> Self {
        self.properties = carried;
        self
    }
}

/// What a writer does with the geometry state its format cannot carry: the
/// format's [`Carries`] and the caller's policies, named as the writers'
/// options name them. [`Self::check`] applies them to one structure,
/// geometry, or frame before it is written.
///
/// ```
/// use kekule::diagnostics::{Carries, GeometryField, StatePolicies, UnrepresentablePolicy};
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::structure::{Positions, Structure};
/// use kekule::units::Time;
///
/// let positions = Positions::from_nm([Point3::new(0.0, 0.0, 0.0)])?;
/// let mut structure = Structure::new(smiles::to_topology("O")?, positions)?;
/// structure.geometry_mut().set_time(Some(Time::from_ps(1.0)))?;
///
/// // A format of positions alone fails on the time, or omits it.
/// let policies = StatePolicies::new(Carries::POSITIONS);
/// let view = structure.as_structure_view();
/// assert_eq!(policies.check(view), Err(GeometryField::Time));
/// let omitting = policies.with_geometry_metadata(UnrepresentablePolicy::Omit);
/// assert_eq!(omitting.check(view).unwrap().len(), 1);
/// // A format that carries times loses nothing.
/// let carried = StatePolicies::new(Carries::POSITIONS.with_time(true));
/// assert!(carried.check(view).unwrap().is_empty());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct StatePolicies {
    pub(crate) carries: Carries,
    /// Times, MD steps, velocities, forces, occupancies, and B factors.
    pub(crate) geometry_metadata: UnrepresentablePolicy,
    /// Per-atom, own, and set properties.
    pub(crate) properties: UnrepresentablePolicy,
    pub(crate) cell: UnrepresentablePolicy,
}

impl StatePolicies {
    /// The policies of a format that carries `carries`, failing on every
    /// state it cannot carry.
    #[must_use]
    pub const fn new(carries: Carries) -> Self {
        Self {
            carries,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            cell: UnrepresentablePolicy::Fail,
        }
    }

    /// The policy for times, MD steps, velocities, forces, occupancies, and
    /// B factors.
    #[must_use]
    pub const fn with_geometry_metadata(mut self, policy: UnrepresentablePolicy) -> Self {
        self.geometry_metadata = policy;
        self
    }

    /// The policy for per-atom, own, and set properties.
    #[must_use]
    pub const fn with_properties(mut self, policy: UnrepresentablePolicy) -> Self {
        self.properties = policy;
        self
    }

    /// The policy for a periodic cell.
    #[must_use]
    pub const fn with_cell(mut self, policy: UnrepresentablePolicy) -> Self {
        self.cell = policy;
        self
    }

    /// The policy that decides about `field`.
    const fn of(self, field: GeometryField) -> UnrepresentablePolicy {
        match field {
            GeometryField::Cell => self.cell,
            // Formats state a cell from the coordinate origin, and the atoms
            // keep their positions, so the origin is reported, never refused.
            GeometryField::CellOrigin => UnrepresentablePolicy::Omit,
            GeometryField::AtomProperties
            | GeometryField::Properties
            | GeometryField::SetProperties => self.properties,
            _ => self.geometry_metadata,
        }
    }

    /// The state of the structure, geometry, or frame `view` that the format
    /// cannot carry, whatever the policies decide about it, in checking
    /// order: its cell, or the origin of a cell it carries; its time and MD
    /// step; its velocities and forces; its occupancies and B factors; and
    /// its per-atom and own properties.
    fn lost(self, view: StructureView<'_>) -> Vec<GeometryField> {
        let carries = self.carries;
        let mut fields = Vec::new();
        match view.cell() {
            Some(_) if !carries.cell => fields.push(GeometryField::Cell),
            Some(cell) if !cell.is_at_coordinate_origin() => {
                fields.push(GeometryField::CellOrigin);
            }
            _ => {}
        }
        for (lost, field) in [
            (view.time().is_some() && !carries.time, GeometryField::Time),
            (view.step().is_some() && !carries.step, GeometryField::Step),
            (
                view.velocities().is_some() && !carries.velocities,
                GeometryField::Velocities,
            ),
            (
                view.forces().is_some() && !carries.forces,
                GeometryField::Forces,
            ),
        ] {
            if lost {
                fields.push(field);
            }
        }
        if !carries.sites {
            fields.extend(site_fields(view));
        }
        fields.extend(
            property_fields(view)
                .filter(|&field| field != GeometryField::Properties || !carries.properties),
        );
        fields
    }

    /// Checks the state `view` has that the format cannot carry, in this
    /// order: its cell, or the origin of a cell it carries; its time and MD
    /// step; its velocities and forces; its occupancies and B factors; and
    /// its per-atom and own properties. The first such field under
    /// [`UnrepresentablePolicy::Fail`] is the error. Otherwise the result is
    /// the omissions for the writer's report once `view` is written; a cell
    /// origin is always reported, never refused, since formats state cells
    /// from the coordinate origin.
    ///
    /// # Errors
    ///
    /// The first field the format cannot carry whose policy fails.
    pub fn check(self, view: StructureView<'_>) -> Result<Vec<WriteOmission>, GeometryField> {
        let lost = self.lost(view);
        if let Some(&field) = lost
            .iter()
            .find(|&&field| self.of(field) == UnrepresentablePolicy::Fail)
        {
            return Err(field);
        }
        Ok(lost
            .into_iter()
            .map(|field| structure_omission(field, 1))
            .collect())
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

/// The omission of `field` from `structures` structures: cells, occupancies,
/// and B factors have omissions of their own.
fn structure_omission(field: GeometryField, structures: usize) -> WriteOmission {
    match field {
        GeometryField::Cell => WriteOmission::Cell { structures },
        GeometryField::Occupancies => WriteOmission::Occupancies { structures },
        GeometryField::BFactors => WriteOmission::BFactors { structures },
        field => WriteOmission::GeometryState {
            field,
            geometries: structures,
        },
    }
}

/// The occupancies and B factors `view` records.
fn site_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> {
    [
        (
            view.occupancies()
                .is_some_and(|values| values.iter().any(Option::is_some)),
            GeometryField::Occupancies,
        ),
        (
            view.b_factors()
                .is_some_and(|values| values.iter().any(Option::is_some)),
            GeometryField::BFactors,
        ),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// The per-atom and own properties `view` has, in that order.
fn property_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> {
    let properties = view.properties();
    [
        (properties.atoms().has_data(), GeometryField::AtomProperties),
        (!properties.owner().is_empty(), GeometryField::Properties),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// The time, MD step, velocities, and forces of the geometry `view` that
/// are present, in that order.
fn frame_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> {
    [
        (view.time().is_some(), GeometryField::Time),
        (view.step().is_some(), GeometryField::Step),
        (view.velocities().is_some(), GeometryField::Velocities),
        (view.forces().is_some(), GeometryField::Forces),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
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
