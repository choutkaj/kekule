//! XYZ writing: one frame per structure or per geometry of a structure set.

use crate::molecule::{Perceived, Perception};
use std::borrow::Cow;
use std::io::Write;
use std::sync::Arc;

use crate::diagnostics::{
    unrepresentable_state, DiagnosticKind, Format, FormatError, FormatErrorDetail, GeometryField,
    LimitExceeded, Omissions, Resource, TopologyMismatch, UnrepresentablePolicy, WriteOmission,
    WriteReport,
};
use crate::io::write_policy::{
    check_geometry_state, record_multi_model_structure_set, Carries, StatePolicies,
};
use crate::math::Point3;
use crate::structure::{AsStructureView, Structure, StructureSet, StructureView};
use crate::topology::Topology;
use crate::units::LengthUnit;

const MAX_WRITER_COMMENT_BYTES: usize = 1_048_576;

/// What a structure written by [`write_xyz_to`] carries beyond positions: its
/// occupancies and B factors, which are left out and reported under every
/// policy.
const STRUCTURE_CARRIES: Carries = Carries {
    sites: true,
    ..Carries::POSITIONS
};

/// What [`write_xyz_to`] checks of each geometry of a set: its cell and
/// properties. The set checks the geometries' other state.
const GEOMETRY_CARRIES: Carries = Carries {
    time: true,
    step: true,
    velocities: true,
    forces: true,
    sites: true,
    ..Carries::POSITIONS
};

/// The topology content an XYZ file of `topology` leaves out, as
/// [`write()`](crate::xyz::write) reports it. Without `perception` an
/// inferred hydrogen count is unknown, so possibly omitted.
fn topology_omissions(topology: &Topology, perception: Option<&Perception>) -> WriteReport {
    let perception = match perception {
        Some(perception) => Cow::Borrowed(perception),
        None => Cow::Owned(Perception::empty(topology)),
    };
    let topology = Perceived::unchecked(topology, &perception);
    let (mut hydrogens, mut charges, mut isotopes, mut radicals, mut maps, mut sites) =
        (0, 0, 0, 0, 0, 0);
    let mut first_charged = None;
    for (atom_id, atom) in topology.atoms() {
        hydrogens += usize::from(topology.implicit_hydrogens(atom_id) != Some(0));
        if atom.formal_charge() != 0 {
            charges += 1;
            first_charged.get_or_insert(atom_id);
        }
        isotopes += usize::from(atom.isotope().is_some());
        radicals += usize::from(atom.radical().is_some());
        maps += usize::from(atom.atom_map().is_some());
        sites += usize::from(
            topology.label_atom_name(atom_id).is_some()
                || topology.author_atom_name(atom_id).is_some(),
        );
    }
    let stereo = topology
        .molecules()
        .filter(|molecule| !molecule.stereo_ids().is_empty())
        .count();
    [
        WriteOmission::Bonds {
            bonds: topology.bond_count(),
        },
        WriteOmission::ImplicitHydrogens { atoms: hydrogens },
        WriteOmission::FormalCharges {
            atoms: charges,
            first: first_charged,
        },
        WriteOmission::Isotopes { atoms: isotopes },
        WriteOmission::Radicals { atoms: radicals },
        WriteOmission::AtomMaps { atoms: maps },
        WriteOmission::AtomSites { atoms: sites },
        WriteOmission::Stereo { molecules: stereo },
    ]
    .into_iter()
    .collect()
}

/// Options of [`write()`](crate::xyz::write) and of the XYZ trajectory
/// writer of the `kekule-traj` crate.
///
/// The default fails on every cell, frame state, and structure set state XYZ
/// cannot carry.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzWriteOptions {
    length_unit: LengthUnit,
    decimal_places: usize,
    comment: String,
    cell: UnrepresentablePolicy,
    geometry_metadata: UnrepresentablePolicy,
    properties: UnrepresentablePolicy,
}

impl Default for XyzWriteOptions {
    fn default() -> Self {
        Self {
            length_unit: LengthUnit::Angstrom,
            decimal_places: 8,
            comment: "written by kekule".into(),
            cell: UnrepresentablePolicy::Fail,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
        }
    }
}

/// A write-stage XYZ error without a place.
fn fail(kind: DiagnosticKind, message: impl Into<String>) -> FormatError {
    FormatError::write(Format::Xyz, kind, message)
}

impl XyzWriteOptions {
    /// Sets [`Self::length_unit`].
    #[must_use]
    pub const fn with_length_unit(mut self, length_unit: LengthUnit) -> Self {
        self.length_unit = length_unit;
        self
    }

    /// Sets [`Self::decimal_places`].
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] of kind [`DiagnosticKind::InvalidValue`] for
    /// more than 17 places.
    pub fn with_decimal_places(mut self, decimal_places: usize) -> Result<Self, FormatError> {
        if decimal_places > 17 {
            return Err(fail(
                DiagnosticKind::InvalidValue,
                format!("The decimal precision is {decimal_places} places, more than 17."),
            ));
        }
        self.decimal_places = decimal_places;
        Ok(self)
    }

    /// Sets [`Self::comment`].
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] of kind [`DiagnosticKind::InvalidValue`] when
    /// `comment` contains a line break, and of kind [`DiagnosticKind::Limit`]
    /// when it exceeds 1 MiB.
    pub fn with_comment(mut self, comment: impl Into<String>) -> Result<Self, FormatError> {
        let comment = comment.into();
        if comment.contains(['\r', '\n']) {
            return Err(fail(
                DiagnosticKind::InvalidValue,
                "The comment contains a line break.",
            ));
        }
        if comment.len() > MAX_WRITER_COMMENT_BYTES {
            let limit = LimitExceeded::new(
                Resource::ValueBytes,
                MAX_WRITER_COMMENT_BYTES,
                comment.len(),
            );
            return Err(fail(
                DiagnosticKind::Limit,
                format!("The comment exceeds its {}.", limit.describe()),
            )
            .exceeding(limit));
        }
        self.comment = comment;
        Ok(self)
    }

    /// Sets [`Self::cell`].
    #[must_use]
    pub const fn with_cell(mut self, cell: UnrepresentablePolicy) -> Self {
        self.cell = cell;
        self
    }

    /// Sets [`Self::geometry_metadata`].
    #[must_use]
    pub const fn with_geometry_metadata(mut self, policy: UnrepresentablePolicy) -> Self {
        self.geometry_metadata = policy;
        self
    }

    /// Sets [`Self::properties`].
    #[must_use]
    pub const fn with_properties(mut self, policy: UnrepresentablePolicy) -> Self {
        self.properties = policy;
        self
    }

    /// The length unit coordinates are written in; angstrom by default.
    pub const fn length_unit(&self) -> LengthUnit {
        self.length_unit
    }

    /// Fixed decimal places per coordinate, at most 17; 8 by default.
    pub const fn decimal_places(&self) -> usize {
        self.decimal_places
    }

    /// The comment line written in every frame, without line breaks and at
    /// most 1 MiB; `"written by kekule"` by default.
    pub fn comment(&self) -> &str {
        &self.comment
    }

    /// The periodic cell of a structure, geometry, or frame, which XYZ cannot
    /// carry; by default one with a cell fails to write.
    pub const fn cell(&self) -> UnrepresentablePolicy {
        self.cell
    }

    /// The state of a geometry or frame beyond positions, cells, and
    /// properties, which XYZ cannot carry: its time, step, velocities, and
    /// forces, and a frame's occupancies and B factors. By default one with
    /// any of them fails to write. [`write()`](crate::xyz::write)
    /// leaves the occupancies and B factors of structures and geometries out
    /// under every policy.
    pub const fn geometry_metadata(&self) -> UnrepresentablePolicy {
        self.geometry_metadata
    }

    /// The atom, bond, and own properties of a structure, geometry, or frame,
    /// which XYZ cannot carry; by default one with any of them fails to
    /// write. So do a structure set's own properties, which an omission
    /// counts once per geometry.
    pub const fn properties(&self) -> UnrepresentablePolicy {
        self.properties
    }

    /// The policies of the shared check for a format that carries `carries`.
    const fn state_policies(&self, carries: Carries) -> StatePolicies {
        StatePolicies {
            carries,
            geometry_metadata: self.geometry_metadata,
            properties: self.properties,
            cell: self.cell,
        }
    }
}

/// What [`write()`](crate::xyz::write) writes: one structure as one frame, or
/// a structure set as one frame per geometry, in geometry order, and an
/// optional perception of its topology that the report reads inferred
/// hydrogen counts from.
#[derive(Debug, Clone, Copy)]
pub struct XyzSource<'a> {
    content: Content<'a>,
    perception: Option<&'a Perception>,
}

#[derive(Debug, Clone, Copy)]
enum Content<'a> {
    Structure(StructureView<'a>),
    StructureSet(&'a StructureSet),
}

impl<'a> XyzSource<'a> {
    /// One structure, or any borrowed structure view such as a geometry of a
    /// set, as one frame.
    pub fn structure(structure: &'a (impl AsStructureView + ?Sized)) -> Self {
        Self::of(Content::Structure(structure.as_structure_view()))
    }

    /// A structure set, one frame per geometry.
    pub fn structure_set(set: &'a StructureSet) -> Self {
        Self::of(Content::StructureSet(set))
    }

    const fn of(content: Content<'a>) -> Self {
        Self {
            content,
            perception: None,
        }
    }

    /// Reads inferred hydrogen counts from `perception`, so that
    /// [`WriteOmission::ImplicitHydrogens`] counts only the atoms that have
    /// hydrogens. Without one an inferred count is unknown and every atom
    /// with one is counted. The text written is the same either way.
    ///
    /// ```
    /// use kekule::diagnostics::WriteOmission;
    /// use kekule::math::Point3;
    /// use kekule::perception::Perception;
    /// use kekule::structure::{Positions, Structure};
    /// use kekule::xyz::{self, XyzSource};
    ///
    /// let topology = kekule::smiles::to_topology("C=O")?;
    /// let positions = Positions::from_nm([Point3::new(0.0, 0.0, 0.0); 2])?;
    /// let structure = Structure::new(topology, positions)?;
    /// let perception = Perception::of(structure.topology())?;
    /// let source = XyzSource::structure(&structure).with_perception(&perception)?;
    /// let (_, report) = xyz::write(source, Default::default())?;
    /// // Only the carbon has hydrogens.
    /// assert!(report.omissions().contains(&WriteOmission::ImplicitHydrogens { atoms: 1 }));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`TopologyMismatch::Perception`] when `perception` was computed for
    /// another topology layout.
    pub fn with_perception(mut self, perception: &'a Perception) -> Result<Self, TopologyMismatch> {
        let topology = match self.content {
            Content::Structure(view) => view.topology(),
            Content::StructureSet(set) => set.topology(),
        };
        Perceived::new(topology, perception)?;
        self.perception = Some(perception);
        Ok(self)
    }
}

impl<'a> From<&'a Structure> for XyzSource<'a> {
    fn from(structure: &'a Structure) -> Self {
        Self::structure(structure)
    }
}

impl<'a> From<&'a StructureSet> for XyzSource<'a> {
    fn from(set: &'a StructureSet) -> Self {
        Self::structure_set(set)
    }
}

impl<'a> From<StructureView<'a>> for XyzSource<'a> {
    fn from(view: StructureView<'a>) -> Self {
        Self::of(Content::Structure(view))
    }
}

/// Writes `view` as one frame: the atom count, the comment of `options`, and
/// one element and three coordinates in the output unit per atom.
fn write_frame(
    writer: &mut impl Write,
    view: StructureView<'_>,
    options: &XyzWriteOptions,
) -> Result<(), FormatError> {
    let topology = view.topology();
    let factor = options.length_unit.unit_per_nm();
    let mut write = || -> std::io::Result<()> {
        writeln!(writer, "{}", topology.atom_count())?;
        writeln!(writer, "{}", options.comment)?;
        for (point, (_, atom)) in view.positions().values().iter().zip(topology.atoms()) {
            writeln!(
                writer,
                "{} {x:.precision$} {y:.precision$} {z:.precision$}",
                atom.element().symbol(),
                x = point.x * factor,
                y = point.y * factor,
                z = point.z * factor,
                precision = options.decimal_places,
            )?;
        }
        Ok(())
    };
    write().map_err(|error| FormatError::sink(Format::Xyz, error))
}

/// The error for the `field` of geometry `geometry` (1-based) of a set,
/// which XYZ cannot carry.
fn unrepresentable(field: GeometryField, geometry: usize) -> FormatError {
    let error = fail(
        DiagnosticKind::Unsupported,
        unrepresentable_state(Format::Xyz, field, None),
    )
    .with_detail(FormatErrorDetail::UnrepresentableState(field));
    match field {
        GeometryField::SetProperties => error,
        _ => error.in_record(geometry),
    }
}

/// Writes `source` to a string. See [`write_xyz_to`].
pub(crate) fn write_xyz<'a>(
    source: impl Into<XyzSource<'a>>,
    options: XyzWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let mut output = Vec::new();
    let report = write_xyz_to(&mut output, source, options)?;
    Ok((
        String::from_utf8(output).expect("the XYZ writer emits UTF-8"),
        report,
    ))
}

/// Checks the whole source, then streams its frames into `writer`.
pub(crate) fn write_xyz_to<'a>(
    writer: &mut impl Write,
    source: impl Into<XyzSource<'a>>,
    options: XyzWriteOptions,
) -> Result<WriteReport, FormatError> {
    let source = source.into();
    let set = match source.content {
        Content::Structure(view) => {
            let mut frames = XyzFrameWriter::new(view.shared_topology(), options)?;
            if let Some(perception) = source.perception {
                frames.topology_omissions = topology_omissions(view.topology(), Some(perception));
            }
            let omitted = frames.write_frame(writer, view)?;
            return Ok(frames
                .topology_omissions()
                .omissions()
                .iter()
                .chain(omitted.omissions())
                .copied()
                .collect());
        }
        Content::StructureSet(set) => set,
    };
    require_atoms(set.topology())?;
    if set.is_empty() {
        return Err(fail(
            DiagnosticKind::Inconsistent,
            "The structure set has no geometries.",
        ));
    }
    // The set's properties fail or are left out once for the set.
    let mut omitted = Vec::new();
    if !set.properties().is_empty() {
        if options.properties == UnrepresentablePolicy::Fail {
            return Err(unrepresentable(GeometryField::SetProperties, 1));
        }
        omitted.push(WriteOmission::GeometryState {
            field: GeometryField::SetProperties,
            geometries: set.len(),
        });
    }
    // The set-level check below decides about the rest.
    for (record, view) in (1..).zip(set.iter()) {
        omitted.extend(
            check_geometry_state(Format::Xyz, view, options.state_policies(GEOMETRY_CARRIES))
                .map_err(|error| error.in_record(record))?,
        );
        check_finite(view, &options).map_err(|error| error.in_record(record))?;
    }
    let mut state = Omissions::default();
    record_multi_model_structure_set(set, options.geometry_metadata, &mut state)
        .map_err(|(geometry, field)| unrepresentable(field, geometry))?;
    let mut omissions = state.into_report().omissions().to_vec();
    omissions.extend(omitted);
    omissions.extend(site_omissions(set.iter()));
    for view in set.iter() {
        write_frame(writer, view, &options)?;
    }
    Ok(topology_omissions(set.topology(), source.perception)
        .omissions()
        .iter()
        .copied()
        .chain(omissions)
        .collect())
}

/// Fails for a topology without atoms, which XYZ cannot write.
fn require_atoms(topology: &Topology) -> Result<(), FormatError> {
    if topology.atom_count() == 0 {
        return Err(fail(
            DiagnosticKind::Unsupported,
            "The topology has no atoms.",
        ));
    }
    Ok(())
}

/// Fails unless every coordinate of `view` stays finite in the output unit.
fn check_finite(view: StructureView<'_>, options: &XyzWriteOptions) -> Result<(), FormatError> {
    let factor = options.length_unit.unit_per_nm();
    if view
        .positions()
        .values()
        .iter()
        .all(|point| Point3::new(point.x * factor, point.y * factor, point.z * factor).is_finite())
    {
        return Ok(());
    }
    Err(fail(
        DiagnosticKind::Unsupported,
        "A coordinate is not finite in the output unit.",
    ))
}

/// The occupancies and B factors of `views`, which XYZ always leaves out.
fn site_omissions<'v>(views: impl Iterator<Item = StructureView<'v>>) -> [WriteOmission; 2] {
    let stated = |values: Option<&[Option<f64>]>| {
        values.is_some_and(|values| values.iter().any(Option::is_some))
    };
    let (mut occupancies, mut b_factors) = (0, 0);
    for view in views {
        occupancies += usize::from(stated(view.occupancies()));
        b_factors += usize::from(stated(view.b_factors()));
    }
    [
        WriteOmission::Occupancies {
            structures: occupancies,
        },
        WriteOmission::BFactors {
            structures: b_factors,
        },
    ]
}

/// Writes XYZ frames of one topology one at a time, each checked as
/// [`write()`](crate::xyz::write) checks a structure, for a writer that
/// streams frames. The topology content XYZ leaves out is decided once, for
/// the stream ([`Self::topology_omissions`]); each frame reports the frame
/// state the options leave out.
///
/// ```
/// use kekule::diagnostics::{UnrepresentablePolicy, WriteOmission};
/// use kekule::math::{PeriodicCell, Point3, Vector3};
/// use kekule::smiles;
/// use kekule::structure::{Positions, Structure};
/// use kekule::xyz::{XyzFrameWriter, XyzWriteOptions};
///
/// let positions = Positions::from_nm([Point3::new(0.1, 0.0, 0.0)])?;
/// let mut structure = Structure::new(smiles::to_topology("[He]")?, positions)?;
/// let frames = XyzFrameWriter::new(structure.shared_topology(), XyzWriteOptions::default())?;
/// let mut text = Vec::new();
/// for _ in 0..2 {
///     assert!(frames.write_frame(&mut text, structure.as_structure_view())?.is_empty());
/// }
/// assert_eq!(String::from_utf8(text)?.lines().count(), 6);
///
/// // A cell fails under the default options, and omitting it is reported.
/// let cell = PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3])?;
/// structure.geometry_mut().set_cell(Some(cell));
/// assert!(frames.write_frame(&mut Vec::new(), structure.as_structure_view()).is_err());
/// let omit = XyzWriteOptions::default().with_cell(UnrepresentablePolicy::Omit);
/// let frames = XyzFrameWriter::new(structure.shared_topology(), omit)?;
/// let report = frames.write_frame(&mut Vec::new(), structure.as_structure_view())?;
/// assert_eq!(report.omissions(), [WriteOmission::Cell { structures: 1 }]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct XyzFrameWriter {
    topology: Arc<Topology>,
    options: XyzWriteOptions,
    topology_omissions: WriteReport,
}

impl XyzFrameWriter {
    /// A writer of frames of `topology` under `options`.
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::Unsupported`] for a topology without atoms.
    pub fn new(
        topology: impl Into<Arc<Topology>>,
        options: XyzWriteOptions,
    ) -> Result<Self, FormatError> {
        let topology = topology.into();
        require_atoms(&topology)?;
        let topology_omissions = topology_omissions(&topology, None);
        Ok(Self {
            topology,
            options,
            topology_omissions,
        })
    }

    /// Reads inferred hydrogen counts from `perception` for
    /// [`Self::topology_omissions`], as [`XyzSource::with_perception`] does.
    ///
    /// # Errors
    ///
    /// [`TopologyMismatch::Perception`] when `perception` was computed for
    /// another topology layout.
    pub fn with_perception(mut self, perception: &Perception) -> Result<Self, TopologyMismatch> {
        Perceived::new(&self.topology, perception)?;
        self.topology_omissions = topology_omissions(&self.topology, Some(perception));
        Ok(self)
    }

    /// The topology content every frame leaves out, as
    /// [`write()`](crate::xyz::write) reports it: once for the stream.
    pub fn topology_omissions(&self) -> &WriteReport {
        &self.topology_omissions
    }

    /// Checks `view` and writes it as one frame: the frame state the
    /// options leave out, or fails before anything is written.
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::Inconsistent`] when `view` has another topology
    /// than the writer, the errors of [`write()`](crate::xyz::write) for
    /// state the options refuse and for a coordinate that is not finite in
    /// the output unit, and [`DiagnosticKind::Io`] when `writer` fails.
    pub fn write_frame(
        &self,
        writer: &mut impl Write,
        view: StructureView<'_>,
    ) -> Result<WriteReport, FormatError> {
        if !view.topology().shares_layout(&self.topology) {
            return Err(fail(
                DiagnosticKind::Inconsistent,
                "The structure has another topology than the frames before it.",
            ));
        }
        let options = &self.options;
        let mut omitted =
            check_geometry_state(Format::Xyz, view, options.state_policies(STRUCTURE_CARRIES))?;
        check_finite(view, options)?;
        omitted.extend(site_omissions(std::iter::once(view)));
        write_frame(writer, view, options)?;
        Ok(omitted.into_iter().collect())
    }
}
