//! Failures of the molecule-encoding writers (SMILES and Molfile CTABs).
use crate::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, GeometryField, LimitExceeded,
};
use crate::structure::{Order, Place, SetContext, StructureKind, StructureSet, StructureView};
use crate::topology::InstanceAtomId;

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

/// What a structure writer does with state its format cannot represent, such
/// as a periodic cell in a Molfile. Representable state is always written.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum UnrepresentablePolicy {
    /// Fail rather than write a record that silently lacks the state.
    #[default]
    Fail,
    /// Write the record without the state.
    Omit,
}

/// What a structure writer left out of its output: content the caller chose
/// [`UnrepresentablePolicy::Omit`] for, and content a writer gives no such
/// choice for because its format can never carry it, such as the bonds of
/// the XYZ writer of [`crate::traj::io::xyz`].
///
/// A writer reports every omission it makes, once per kind, with the number
/// of entities it affects summed over everything one call writes. An empty
/// report means the output holds everything the source does that the format
/// can carry.
///
/// Collecting omissions into a report merges repeated kinds by summing their
/// counts and drops zero counts, as writers do.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WriteReport {
    omissions: Vec<WriteOmission>,
}

impl WriteReport {
    /// The report of a writer that omitted nothing.
    pub(crate) const fn empty() -> Self {
        Self {
            omissions: Vec::new(),
        }
    }

    /// The omissions, in the order the writer first made each kind.
    pub fn omissions(&self) -> &[WriteOmission] {
        &self.omissions
    }

    /// Whether the writer omitted nothing.
    pub fn is_empty(&self) -> bool {
        self.omissions.is_empty()
    }
}

impl FromIterator<WriteOmission> for WriteReport {
    fn from_iter<I: IntoIterator<Item = WriteOmission>>(omissions: I) -> Self {
        let mut collected = Omissions::default();
        for omission in omissions {
            collected.record(omission);
        }
        collected.into_report()
    }
}

/// One kind of content a writer omitted, with how much of it.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum WriteOmission {
    /// Implicit-hydrogen counts of this many atoms that readers of the format
    /// do not recover: PDB and mmCIF readers infer counts from valence in
    /// place of fixed ones, and XYZ readers fix every count at zero.
    ImplicitHydrogens {
        /// The atoms whose counts were left out.
        atoms: usize,
    },
    /// Formal charges of this many atoms that readers do not give back. XYZ
    /// has no charges. PDB and mmCIF readers derive the charges of residues
    /// their templates cover and ignore a stated 0 in a residue without
    /// hydrogens, so a neutral lysine `NZ` without hydrogens reads as +1.
    FormalCharges {
        /// The atoms whose charges readers do not give back.
        atoms: usize,
        /// The first such atom in written order.
        first: Option<InstanceAtomId>,
    },
    /// Isotopes the format cannot name, of this many atoms.
    Isotopes {
        /// The atoms written as their element alone.
        atoms: usize,
    },
    /// Radical electrons of this many atoms.
    Radicals {
        /// The atoms written without their radicals.
        atoms: usize,
    },
    /// Atom-map numbers of this many atoms.
    AtomMaps {
        /// The atoms written without their atom maps.
        atoms: usize,
    },
    /// Represented stereo of this many molecule instances.
    Stereo {
        /// The molecule instances written without their stereo.
        molecules: usize,
    },
    /// Named hierarchy atom sites of this many atoms: their atom names and
    /// their residues and chains.
    AtomSites {
        /// The atoms written without their sites.
        atoms: usize,
    },
    /// Bonds the format's connectivity records cannot state, left out.
    Bonds {
        /// The bonds left out.
        bonds: usize,
    },
    /// Metal coordination records of the source's provenance, of this many
    /// records, that the output does not state: records that no longer
    /// match the written structure, and, in PDB, records that not every
    /// geometry or item states, that name a chain written as a segment
    /// identifier, whose partners are not one metal and one non-metal, or
    /// whose partner identifiers also name another atom. A record that
    /// several geometries state counts once.
    Coordination {
        /// The records left out.
        records: usize,
    },
    /// Dative bonds between residues, of this many bonds, written as metal
    /// coordination (mmCIF `metalc`, PDB `CONECT`), which macromolecular
    /// readers record in the provenance rather than as bonds.
    CoordinationBonds {
        /// The bonds written so.
        bonds: usize,
    },
    /// Residues whose bonds differ from the component dictionary that
    /// readers apply to them, so readers will see the dictionary's bonds.
    DictionaryBonds {
        /// The residues affected.
        residues: usize,
    },
    /// Bonds the structure lacks that readers make from distance, between
    /// this many atom pairs: a standard polymer link between residues
    /// adjacent along a chain, or a disulfide between cysteine `SG` atoms,
    /// whose atoms lie within bonding distance. PDB and mmCIF have no record
    /// that keeps two atoms unbonded.
    InferredBonds {
        /// The atom pairs readers bond.
        bonds: usize,
    },
    /// A periodic cell the format cannot carry, of this many written
    /// structures or blocks.
    Cell {
        /// The structures or blocks written without their cell.
        structures: usize,
    },
    /// Crystallographic occupancies of this many written structures.
    Occupancies {
        /// The structures written without their occupancies.
        structures: usize,
    },
    /// Crystallographic B factors of this many written structures.
    BFactors {
        /// The structures written without their B factors.
        structures: usize,
    },
    /// Chain identifiers the format's chain field cannot hold, of this many
    /// chains, written in another field that readers taking chains from the
    /// chain field alone do not see: PDB segment identifiers
    /// ([`crate::pdb::PdbChainIdPolicy::SegmentId`]).
    ChainIds {
        /// The chains written so.
        chains: usize,
    },
    /// Geometry or trajectory frame state the format cannot carry.
    GeometryState {
        /// The state left out.
        field: GeometryField,
        /// The geometries or frames whose state was left out.
        geometries: usize,
    },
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

/// The sentence for the `field` of a geometry that `format` cannot carry: of
/// the 1-based geometry `geometry` of a set, or of a lone geometry for `None`. The
/// order belongs to the whole set.
pub(crate) fn unrepresentable_state(
    format: impl std::fmt::Display,
    field: GeometryField,
    geometry: Option<usize>,
) -> String {
    match (field, geometry) {
        (GeometryField::Order, _) => format!("The geometry order has no {format} representation."),
        // Set columns are a geometry's cells: they name the geometry when
        // a set's writer knows it.
        (
            GeometryField::SetProperties | GeometryField::SetSampling | GeometryField::SetPeriods,
            _,
        )
        | (GeometryField::SetColumns, None) => {
            let verb = verb(field);
            format!("The {field} {verb} no {format} representation.")
        }
        (field, Some(geometry)) => {
            let verb = verb(field);
            format!("The {field} of geometry {geometry} {verb} no {format} representation.")
        }
        (field, None) => {
            let verb = verb(field);
            format!("The {field} of the geometry {verb} no {format} representation.")
        }
    }
}

/// The verb for `field` as the subject: "have" for a plural field, "has"
/// otherwise.
const fn verb(field: GeometryField) -> &'static str {
    match field {
        GeometryField::Velocities
        | GeometryField::Forces
        | GeometryField::AtomProperties
        | GeometryField::BondProperties
        | GeometryField::Properties
        | GeometryField::SetProperties
        | GeometryField::SetColumns
        | GeometryField::SetPeriods
        | GeometryField::Occupancies
        | GeometryField::BFactors => "have",
        _ => "has",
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
                let verb = verb(field);
                format!("The {field} of the structure {verb} no {format} representation.")
            }
        };
        FormatError::write(format, DiagnosticKind::Unsupported, message)
            .with_detail(FormatErrorDetail::UnrepresentableState(field))
    })
}

/// Collects a writer's omissions, merging repeated kinds by summing counts.
#[derive(Debug, Default)]
pub(crate) struct Omissions(Vec<WriteOmission>);

impl Omissions {
    /// Records `omission`, adding its count to an earlier one of its kind.
    /// Zero counts record nothing.
    pub(crate) fn record(&mut self, omission: WriteOmission) {
        use WriteOmission as O;
        let count = |omission: &WriteOmission| match *omission {
            O::ImplicitHydrogens { atoms }
            | O::FormalCharges { atoms, .. }
            | O::Isotopes { atoms }
            | O::Radicals { atoms }
            | O::AtomMaps { atoms }
            | O::AtomSites { atoms } => atoms,
            O::Stereo { molecules } => molecules,
            O::Bonds { bonds } => bonds,
            O::Coordination { records } => records,
            O::CoordinationBonds { bonds } => bonds,
            O::DictionaryBonds { residues } => residues,
            O::InferredBonds { bonds } => bonds,
            O::ChainIds { chains } => chains,
            O::Cell { structures }
            | O::Occupancies { structures }
            | O::BFactors { structures }
            | O::GeometryState {
                geometries: structures,
                ..
            } => structures,
        };
        let added = count(&omission);
        if added == 0 {
            return;
        }
        let same_kind = |existing: &WriteOmission| match (existing, &omission) {
            (O::GeometryState { field: a, .. }, O::GeometryState { field: b, .. }) => a == b,
            _ => std::mem::discriminant(existing) == std::mem::discriminant(&omission),
        };
        let Some(existing) = self.0.iter_mut().find(|existing| same_kind(existing)) else {
            self.0.push(omission);
            return;
        };
        match existing {
            O::FormalCharges { atoms, first } => {
                *atoms += added;
                if let O::FormalCharges { first: other, .. } = omission {
                    *first = first.or(other);
                }
            }
            O::ImplicitHydrogens { atoms }
            | O::Isotopes { atoms }
            | O::Radicals { atoms }
            | O::AtomMaps { atoms }
            | O::AtomSites { atoms } => *atoms += added,
            O::Stereo { molecules } => *molecules += added,
            O::Bonds { bonds } => *bonds += added,
            O::Coordination { records } => *records += added,
            O::CoordinationBonds { bonds } => *bonds += added,
            O::DictionaryBonds { residues } => *residues += added,
            O::InferredBonds { bonds } => *bonds += added,
            O::ChainIds { chains } => *chains += added,
            O::Cell { structures }
            | O::Occupancies { structures }
            | O::BFactors { structures }
            | O::GeometryState {
                geometries: structures,
                ..
            } => *structures += added,
        }
    }

    /// Records each of `omissions` in turn.
    pub(crate) fn extend(&mut self, omissions: impl IntoIterator<Item = WriteOmission>) {
        for omission in omissions {
            self.record(omission);
        }
    }

    pub(crate) fn into_report(self) -> WriteReport {
        WriteReport { omissions: self.0 }
    }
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
        Some(Place::Step(_)) => Some(GeometryField::OrderStep),
        Some(Place::Coordinate(_)) => Some(GeometryField::OrderCoordinate),
        _ => None,
    }
}

/// Whether the geometry or frame `view` has a time and an MD step.
fn time_fields(view: StructureView<'_>) -> (bool, bool) {
    match set_context(view).and_then(SetContext::place) {
        Some(Place::Time { time, step }) => (time.is_some(), step.is_some()),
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
