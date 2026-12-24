//! Failures of the molecule-encoding writers (SMILES and Molfile CTABs).
use crate::diagnostics::{
    unrepresentable_state, DiagnosticKind, Format, FormatError, FormatErrorDetail, GeometryField,
    LimitExceeded, Omissions, UnrepresentablePolicy, WriteOmission,
};
use crate::structure::{Order, OrderPlace, SetContext, StructureKind, StructureSet, StructureView};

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

/// The geometry state a format carries beyond positions; every writer has
/// one constant for its format. Per-atom, per-bond, and set properties and
/// set columns are never carried.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Carries {
    pub(crate) cell: bool,
    /// A geometry's step or coordinate place.
    pub(crate) place: bool,
    pub(crate) time: bool,
    pub(crate) step: bool,
    pub(crate) velocities: bool,
    pub(crate) forces: bool,
    /// Occupancies and B factors.
    pub(crate) sites: bool,
    /// A geometry's or frame's own properties.
    pub(crate) properties: bool,
    /// A set geometry's row of the set's columns. A writer that carries it
    /// reports the cells it leaves out itself.
    pub(crate) columns: bool,
}

impl Carries {
    /// A format of positions alone.
    pub(crate) const POSITIONS: Self = Self {
        cell: false,
        place: false,
        time: false,
        step: false,
        velocities: false,
        forces: false,
        sites: false,
        properties: false,
        columns: false,
    };
}

/// What a writer does with the state its format cannot carry: the format's
/// [`Carries`] and the caller's policies, named as the writers' options name
/// them.
#[derive(Debug, Clone, Copy)]
pub(crate) struct StatePolicies {
    pub(crate) carries: Carries,
    /// Places, times, MD steps, velocities, forces, occupancies, and B
    /// factors.
    pub(crate) geometry_metadata: UnrepresentablePolicy,
    /// Per-atom, per-bond, own, and set properties, and set columns.
    pub(crate) properties: UnrepresentablePolicy,
    pub(crate) cell: UnrepresentablePolicy,
}

impl StatePolicies {
    /// The policy that decides about `field`.
    const fn of(self, field: GeometryField) -> UnrepresentablePolicy {
        match field {
            GeometryField::Cell => self.cell,
            // Formats state a cell from the coordinate origin, and the atoms
            // keep their positions, so the origin is reported, never refused.
            GeometryField::CellOrigin => UnrepresentablePolicy::Omit,
            GeometryField::AtomProperties
            | GeometryField::BondProperties
            | GeometryField::Properties
            | GeometryField::SetProperties
            | GeometryField::SetColumns
            | GeometryField::SetSampling
            | GeometryField::SetPeriods => self.properties,
            _ => self.geometry_metadata,
        }
    }

    /// The state of the structure, geometry, or frame `view` that the format
    /// cannot carry, whatever the policies decide about it, in checking
    /// order: its cell, or the origin of a cell it carries; its step or
    /// coordinate place; its time and MD step;
    /// its velocities and forces; its occupancies and B factors; and its
    /// per-atom, per-bond, and own properties, then its set's properties,
    /// columns, sampling record, and column periods.
    fn lost(self, view: StructureView<'_>) -> Vec<GeometryField> {
        let carries = self.carries;
        let context = set_context(view);
        let mut fields = Vec::new();
        match view.cell() {
            Some(_) if !carries.cell => fields.push(GeometryField::Cell),
            Some(cell) if !cell.is_at_coordinate_origin() => {
                fields.push(GeometryField::CellOrigin);
            }
            _ => {}
        }
        if !carries.place {
            fields.extend(context.and_then(place_field));
        }
        let (time, step) = time_fields(view);
        for (lost, field) in [
            (time && !carries.time, GeometryField::Time),
            (step && !carries.step, GeometryField::Step),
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
        if context
            .and_then(SetContext::set_properties)
            .is_some_and(|properties| !properties.is_empty())
        {
            fields.push(GeometryField::SetProperties);
        }
        if !carries.columns
            && context
                .and_then(SetContext::row)
                .is_some_and(|row| !row.is_empty())
        {
            fields.push(GeometryField::SetColumns);
        }
        if context.and_then(SetContext::set_sampling).is_some() {
            fields.push(GeometryField::SetSampling);
        }
        if context.is_some_and(|context| !context.set_periods().is_empty()) {
            fields.push(GeometryField::SetPeriods);
        }
        fields
    }

    /// Checks the state `view` has that the format cannot carry, in the order
    /// of [`Self::lost`]: the first such field under
    /// [`UnrepresentablePolicy::Fail`] is the error, and otherwise the
    /// omissions are for the report once `view` is written.
    pub(crate) fn check(
        self,
        view: StructureView<'_>,
    ) -> Result<Vec<WriteOmission>, GeometryField> {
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
/// ([`StatePolicies::check`]), failing with a sentence about the geometry
/// for a geometry or a frame and about the structure otherwise.
pub(crate) fn check_geometry_state(
    format: Format,
    view: StructureView<'_>,
    policies: StatePolicies,
) -> Result<Vec<WriteOmission>, FormatError> {
    policies.check(view).map_err(|field| {
        let message = match view.kind() {
            StructureKind::InSet(_) => unrepresentable_state(format, field, None),
            StructureKind::Standalone => {
                let verb = field.verb();
                format!("The {field} of the structure {verb} no {format} representation.")
            }
        };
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
                .is_some_and(|values| values.value().iter().any(Option::is_some)),
            GeometryField::BFactors,
        ),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// The per-atom, per-bond, and own properties `view` has, in that order.
fn property_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> {
    let properties = view.properties();
    [
        (properties.atoms().has_data(), GeometryField::AtomProperties),
        (properties.bonds().has_data(), GeometryField::BondProperties),
        (!properties.owner().is_empty(), GeometryField::Properties),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// What the set of the geometry `view` borrows records about it, if `view`
/// borrows one.
const fn set_context(view: StructureView<'_>) -> Option<SetContext<'_>> {
    match view.kind() {
        StructureKind::InSet(context) => Some(context),
        StructureKind::Standalone => None,
    }
}

/// The field a geometry's step or coordinate place is written as, if it has
/// one.
fn place_field(context: SetContext<'_>) -> Option<GeometryField> {
    match context.place() {
        Some(OrderPlace::Step(_)) => Some(GeometryField::OrderStep),
        Some(OrderPlace::Coordinate(_)) => Some(GeometryField::OrderCoordinate),
        _ => None,
    }
}

/// Whether the geometry or frame `view` has a time and an MD step.
fn time_fields(view: StructureView<'_>) -> (bool, bool) {
    match set_context(view).and_then(SetContext::place) {
        Some(OrderPlace::Time { time, step }) => (time.is_some(), step.is_some()),
        _ => (false, false),
    }
}

/// The time, MD step, velocities, and forces of the geometry or structure
/// `view` that are present, in that order.
fn frame_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> {
    let (time, step) = time_fields(view);
    [
        (time, GeometryField::Time),
        (step, GeometryField::Step),
        (view.velocities().is_some(), GeometryField::Velocities),
        (view.forces().is_some(), GeometryField::Forces),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// The set-wide state of `set` that a multi-model format cannot carry, in
/// checking order: its properties, its columns, its sampling record, and its
/// column periods. An empty set has none.
pub(crate) fn set_fields(set: &StructureSet) -> Vec<GeometryField> {
    if set.is_empty() {
        return Vec::new();
    }
    [
        (!set.properties().is_empty(), GeometryField::SetProperties),
        (set.columns().has_data(), GeometryField::SetColumns),
        (set.sampling().is_some(), GeometryField::SetSampling),
        (!set.periods().is_empty(), GeometryField::SetPeriods),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
    .collect()
}

/// The indices of the geometries of `set` whose rows have cells.
pub(crate) fn geometries_with_cells(set: &StructureSet) -> impl Iterator<Item = usize> + '_ {
    (0..set.len()).filter(|&index| set.row(index).is_some_and(|row| !row.is_empty()))
}

/// Records or rejects the properties of `set` and of its geometries that a
/// multi-model format cannot carry: the set's own properties and columns,
/// then each geometry's per-atom, per-bond, and own properties. With
/// [`UnrepresentablePolicy::Fail`], returns the 1-based number of the first
/// geometry with such properties and the field: the first geometry with
/// cells for the columns, and geometry 1 for the set's other state.
/// With [`UnrepresentablePolicy::Omit`], records the omissions, the set's
/// properties counting every geometry and its columns every geometry with
/// cells.
pub(crate) fn record_structure_set_properties(
    set: &StructureSet,
    policy: UnrepresentablePolicy,
    omissions: &mut Omissions,
) -> Result<(), (usize, GeometryField)> {
    let set_fields = set_fields(set);
    if policy == UnrepresentablePolicy::Fail {
        if let Some(&field) = set_fields.first() {
            let geometry = match field {
                GeometryField::SetColumns => geometries_with_cells(set).next().unwrap_or(0),
                _ => 0,
            };
            return Err((geometry + 1, field));
        }
        for (index, geometry) in set.iter().enumerate() {
            if let Some(field) = property_fields(geometry.as_structure_view()).next() {
                return Err((index + 1, field));
            }
        }
        return Ok(());
    }
    for field in set_fields {
        // Columns count the geometries with cells, as each geometry's check
        // counts them.
        let geometries = match field {
            GeometryField::SetColumns => geometries_with_cells(set).count(),
            _ => set.len(),
        };
        omissions.record(WriteOmission::GeometryState { field, geometries });
    }
    for geometry in set {
        for field in property_fields(geometry.as_structure_view()) {
            omissions.record(structure_omission(field, 1));
        }
    }
    Ok(())
}

/// Records or rejects the state of `set` that a multi-model format cannot
/// carry. Its readers give geometries without an order, so the geometries'
/// places, velocities, and forces, and a time order without times or steps,
/// are lost. Its cell records start at the coordinate origin, so the
/// origins of the geometries' cells are recorded under every policy.
///
/// With [`UnrepresentablePolicy::Fail`], returns the 1-based number of the
/// first geometry with such state and the field, checked for each geometry in
/// the order above. The time order is the first geometry's and is checked
/// last. With [`UnrepresentablePolicy::Omit`], records the omissions.
pub(crate) fn record_multi_model_structure_set(
    set: &StructureSet,
    policy: UnrepresentablePolicy,
    omissions: &mut Omissions,
) -> Result<(), (usize, GeometryField)> {
    let views = set.iter().map(|geometry| geometry.as_structure_view());
    omissions.record(WriteOmission::GeometryState {
        field: GeometryField::CellOrigin,
        geometries: views
            .clone()
            .filter(|view| {
                view.cell()
                    .is_some_and(|cell| !cell.is_at_coordinate_origin())
            })
            .count(),
    });
    // The state of one geometry that is lost, in checking order.
    let lost = |view: StructureView<'_>| {
        let mut fields = Vec::new();
        fields.extend(set_context(view).and_then(place_field));
        fields.extend(frame_fields(view));
        fields
    };
    let bare_order = matches!(
        set.order(),
        Some(Order::Time(axis)) if axis.times().is_none() && axis.steps().is_none()
    );
    if policy == UnrepresentablePolicy::Fail {
        for (index, view) in views.enumerate() {
            if let Some(&field) = lost(view).first() {
                return Err((index + 1, field));
            }
        }
        if bare_order && !set.is_empty() {
            return Err((1, GeometryField::Order));
        }
        return Ok(());
    }
    let count = |field: GeometryField| {
        views
            .clone()
            .filter(|view| lost(*view).contains(&field))
            .count()
    };
    for (field, geometries) in [
        (GeometryField::Order, if bare_order { set.len() } else { 0 }),
        (GeometryField::Time, count(GeometryField::Time)),
        (GeometryField::Step, count(GeometryField::Step)),
        (GeometryField::OrderStep, count(GeometryField::OrderStep)),
        (
            GeometryField::OrderCoordinate,
            count(GeometryField::OrderCoordinate),
        ),
        (GeometryField::Velocities, count(GeometryField::Velocities)),
        (GeometryField::Forces, count(GeometryField::Forces)),
    ] {
        omissions.record(WriteOmission::GeometryState { field, geometries });
    }
    Ok(())
}
