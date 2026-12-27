//! SDF writing: independent Molfile records, each with a title and data fields.
use std::collections::BTreeSet;
use std::io::Write;

use crate::properties::{PropertyValueRef, MAX_PROPERTY_KEY_LEN};
use crate::structure::{
    AsStructureView, GeometryView, OrderPlace, RowView, Structure, StructureKind, StructureView,
};
use crate::units::{named_unit, DIMENSIONLESS};

use super::document::{SdfDataField, SdfRecordInterpretation};
use crate::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, GeometryField, Omissions,
    UnrepresentablePolicy, WriteOmission, WriteReport,
};
use crate::io::molfile::write::render_structure;
use crate::io::write_policy::{check_geometry_state, Carries};
use crate::io::MolfileWriteOptions;

/// Options of SDF writing: the [`MolfileWriteOptions`] each record's CTAB is
/// written with. The policies apply per record, and the report counts the
/// records written without each kind of state, except that a geometry's step
/// or coordinate and its row of the set's columns are written as data
/// fields ([`SdfRecordSource`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SdfWriteOptions {
    molfile: MolfileWriteOptions,
}

impl SdfWriteOptions {
    /// The options of each record's CTAB.
    pub const fn molfile(&self) -> MolfileWriteOptions {
        self.molfile
    }

    /// Sets [`Self::molfile`].
    #[must_use]
    pub const fn with_molfile(mut self, molfile: MolfileWriteOptions) -> Self {
        self.molfile = molfile;
        self
    }
}

impl From<MolfileWriteOptions> for SdfWriteOptions {
    fn from(molfile: MolfileWriteOptions) -> Self {
        Self { molfile }
    }
}

/// The data field a geometry's step in a step order is written to.
pub const SDF_STEP_FIELD: &str = "kekule.step";
/// The data field a geometry's coordinate in a coordinate order is written
/// to, in the order's unit, which [`SDF_COORDINATE_UNIT_FIELD`] names.
pub const SDF_COORDINATE_FIELD: &str = "kekule.coordinate";
/// The data field naming the unit of [`SDF_COORDINATE_FIELD`], as the
/// unit displays itself: its symbol, such as `A` or `deg`, `1` for a
/// dimensionless coordinate, or its scale and dimension.
pub const SDF_COORDINATE_UNIT_FIELD: &str = "kekule.coordinate.unit";
/// The data field, and structure-set column, that holds a geometry's
/// energy by convention: a real of an energy unit, written as any real
/// column is, beside a `kekule.energy.unit` field naming its unit, such as
/// `kJ/mol` ([`CANONICAL_ENERGY_UNIT`](crate::units::CANONICAL_ENERGY_UNIT)).
/// Kekule neither requires nor reserves it: it is the one name for hosts
/// that exchange energies through SDF, so that their files agree.
pub const SDF_ENERGY_FIELD: &str = "kekule.energy";

/// An SDF record carries a geometry's step or coordinate place as data
/// fields.
const SDF_CARRIES: Carries = Carries {
    place: true,
    columns: true,
    ..Carries::POSITIONS
};

/// The data fields a geometry's step or coordinate place uses.
const PLACE_FIELDS: [&str; 3] = [
    SDF_STEP_FIELD,
    SDF_COORDINATE_FIELD,
    SDF_COORDINATE_UNIT_FIELD,
];

/// One SDF record: a structure view with an optional title and data fields.
///
/// Convert from `&Structure`, a borrowed geometry of a structure set, a trajectory
/// frame, or `&SdfRecordInterpretation` (which keeps its title and data
/// fields); `sdf::write(&set, options)` writes a record per geometry. A
/// geometry's row of the set's columns follows its data fields, a field per
/// cell named by the column's key: an integer or a boolean (`true`,
/// `false`) as text, a real in the shortest decimal text that reads back to
/// the same value, with a `<key>.unit` field naming a unit other than
/// dimensionless, and a string as it is. A geometry's step place follows as
/// [`SDF_STEP_FIELD`], and
/// a coordinate place as [`SDF_COORDINATE_FIELD`] with
/// [`SDF_COORDINATE_UNIT_FIELD`]. A coordinate
/// unit must be one of the unit constants of [`crate::units`], which the
/// reader knows by symbol; another fails to write unless
/// [`MolfileWriteOptions::geometry_metadata`] omits the coordinate. A geometry's
/// time and MD step, and the velocities, forces, occupancies, and B factors
/// of a geometry or structure, fail to write unless
/// [`MolfileWriteOptions::geometry_metadata`] omits them; structure and set
/// properties, and a cell SDF cannot carry (a real of a unit that is no
/// unit constant of [`crate::units`], or an empty string, a string padded
/// with spaces, or one SDF cannot frame, or a real with a unit whose key
/// leaves no room for `.unit` in a property key), fail unless
/// [`MolfileWriteOptions::properties`] omits them. A cell named like a
/// place field, another field of the record, or the `<key>.unit` field of a
/// real cell fails with `Inconsistent`. A missing cell writes no field.
/// SDF carries no types: a text cell that reads as a number or a boolean
/// reads back as one, and a text cell `NaN`, `N/A`, or `NA` among numbers
/// reads back as a missing cell. A geometry of a
/// TRR file (`StructureSet<IndexedFile>`) holds its lambda as a codec
/// value, not a column, so it counts as an own property, which the
/// `properties` policy refuses or omits. Add other values a record should
/// carry as data fields.
#[derive(Debug, Clone, Copy)]
pub struct SdfRecordSource<'a> {
    structure: StructureView<'a>,
    title: &'a str,
    data_fields: &'a [SdfDataField],
}

impl<'a> SdfRecordSource<'a> {
    /// A record of any structure view, with an empty title and no data fields.
    pub fn structure(structure: &'a (impl AsStructureView + ?Sized)) -> Self {
        Self::view(structure.as_structure_view())
    }

    pub(crate) const fn view(structure: StructureView<'a>) -> Self {
        Self {
            structure,
            title: "",
            data_fields: &[],
        }
    }

    /// Sets the Molfile title line of the record. Writing fails with
    /// `Unsupported` for a title containing a line break or equal to `$$$$`.
    #[must_use]
    pub fn with_title(mut self, title: &'a str) -> Self {
        self.title = title;
        self
    }

    /// Sets the data fields, written in order; a geometry's place fields
    /// still follow them. Writing fails with `Unsupported`
    /// for a field SDF cannot frame (an empty, untrimmed, or bracketed name,
    /// or a value with a carriage return, blank line, or `$$$$` line) and
    /// with `Inconsistent` for a field named like the geometry metadata.
    #[must_use]
    pub fn with_data_fields(mut self, data_fields: &'a [SdfDataField]) -> Self {
        self.data_fields = data_fields;
        self
    }
}

impl<'a> From<&'a Structure> for SdfRecordSource<'a> {
    fn from(structure: &'a Structure) -> Self {
        Self::structure(structure)
    }
}

impl<'a, R: ?Sized> From<GeometryView<'a, R>> for SdfRecordSource<'a> {
    fn from(geometry: GeometryView<'a, R>) -> Self {
        Self::view(geometry.as_structure_view())
    }
}

impl<'a> From<&'a SdfRecordInterpretation> for SdfRecordSource<'a> {
    fn from(record: &'a SdfRecordInterpretation) -> Self {
        Self::structure(record.structure())
            .with_title(record.title())
            .with_data_fields(record.data_fields())
    }
}

/// Writes records to a string. See [`write_sdf_to`].
pub(crate) fn write_sdf<'a, R: Into<SdfRecordSource<'a>>>(
    records: impl IntoIterator<Item = R>,
    options: SdfWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let mut output = Vec::new();
    let report = write_sdf_to(&mut output, records, options)?;
    let text = String::from_utf8(output).expect("SDF writer emits UTF-8");
    Ok((text, report))
}

/// Writes independent records in input order and reports what they leave
/// out. A structure set writes one record per geometry (`sdf::write(&set,
/// options)`).
pub(crate) fn write_sdf_to<'a, R: Into<SdfRecordSource<'a>>>(
    writer: &mut impl Write,
    records: impl IntoIterator<Item = R>,
    options: SdfWriteOptions,
) -> Result<WriteReport, FormatError> {
    let mut omissions = Omissions::default();
    for (number, record) in (1..).zip(records) {
        write_record(writer, record.into(), options, &mut omissions)
            .map_err(|error| error.in_record(number))?;
    }
    Ok(omissions.into_report())
}

fn write_record(
    writer: &mut impl Write,
    record: SdfRecordSource<'_>,
    options: SdfWriteOptions,
    omissions: &mut Omissions,
) -> Result<(), FormatError> {
    validate_title(record.title)?;
    let options = options.molfile;
    let omitted = check_geometry_state(
        Format::Sdf,
        record.structure,
        options.state_policies(SDF_CARRIES),
    )?;
    // A geometry's step or coordinate place, which travels as data fields.
    let place = match record.structure.kind() {
        StructureKind::InSet(context) => context
            .place()
            .filter(|place| matches!(place, OrderPlace::Step(_) | OrderPlace::Coordinate(_))),
        StructureKind::Standalone => None,
    };
    // Whether a geometry's own data uses the name.
    let reserved = |name: &str| place.is_some() && PLACE_FIELDS.contains(&name);
    // A coordinate unit travels as the symbol of a unit constant, which the
    // reader turns back into that unit.
    let written_place = match place {
        Some(OrderPlace::Coordinate(coordinate))
            if named_unit(&coordinate.unit().to_string()) != Some(coordinate.unit()) =>
        {
            if options.geometry_metadata() == UnrepresentablePolicy::Fail {
                return Err(FormatError::write(
                    Format::Sdf,
                    DiagnosticKind::Unsupported,
                    format!(
                        "SDF cannot represent the coordinate unit {}.",
                        coordinate.unit()
                    ),
                )
                .with_detail(FormatErrorDetail::UnrepresentableState(
                    GeometryField::OrderCoordinate,
                )));
            }
            omissions.record(WriteOmission::GeometryState {
                field: GeometryField::OrderCoordinate,
                geometries: 1,
            });
            None
        }
        place => place,
    };
    let row = match record.structure.kind() {
        StructureKind::InSet(context) => context.row(),
        StructureKind::Standalone => None,
    };
    let row_fields = match row {
        Some(row) => row_fields(row, options.properties(), omissions)?,
        None => Vec::new(),
    };
    for field in record.data_fields {
        validate_data_field(field)?;
        // A placed geometry owns these names, so a caller's field never
        // adds a second place.
        if reserved(field.name()) {
            return Err(FormatError::write(
                Format::Sdf,
                DiagnosticKind::Inconsistent,
                format!(
                    "The data field {:?} is reserved for the data of the geometry.",
                    field.name()
                ),
            )
            .with_detail(FormatErrorDetail::DataField {
                name: field.name().to_owned(),
            }));
        }
    }
    // The reader takes a cell's field back as a cell only when no other
    // field of the record has its name.
    let mut names = record
        .data_fields
        .iter()
        .map(SdfDataField::name)
        .collect::<BTreeSet<_>>();
    for field in &row_fields {
        if PLACE_FIELDS.contains(&field.name()) || !names.insert(field.name()) {
            return Err(FormatError::write(
                Format::Sdf,
                DiagnosticKind::Inconsistent,
                format!(
                    "The data field {:?} of the geometry's columns is already in the record.",
                    field.name()
                ),
            )
            .with_detail(FormatErrorDetail::DataField {
                name: field.name().to_owned(),
            }));
        }
    }
    let mut own_fields = row_fields;
    own_fields.extend(written_place.map_or_else(Vec::new, place_fields));
    let molfile = |error: FormatError| error.in_format(Format::Sdf);
    let ctab =
        render_structure(record.structure, record.title, options.version()).map_err(molfile)?;
    omissions.extend(omitted);
    let sink = |error| FormatError::sink(Format::Sdf, error);
    writer.write_all(ctab.as_bytes()).map_err(sink)?;
    for field in record.data_fields.iter().chain(&own_fields) {
        writeln!(writer, ">  <{}>\n{}\n", field.name(), field.value()).map_err(sink)?;
    }
    writer.write_all(b"$$$$\n").map_err(sink)
}

/// The suffix of the data field naming a real cell's unit.
const UNIT_SUFFIX: &str = ".unit";

/// The cells of a geometry's row as data fields, in key order. A cell SDF
/// cannot carry fails under [`UnrepresentablePolicy::Fail`] and is
/// otherwise left out, the record counting once. A cell named like the unit
/// field of a real cell fails with `Inconsistent`, as the reader would take
/// it for that unit.
fn row_fields(
    row: RowView<'_>,
    policy: UnrepresentablePolicy,
    omissions: &mut Omissions,
) -> Result<Vec<SdfDataField>, FormatError> {
    let reals = row
        .iter()
        .filter(|(_, value)| matches!(value, PropertyValueRef::Real { .. }))
        .map(|(key, _)| key.as_str())
        .collect::<BTreeSet<_>>();
    if let Some((key, _)) = row.iter().find(|(key, _)| {
        key.as_str()
            .strip_suffix(UNIT_SUFFIX)
            .is_some_and(|base| reals.contains(base))
    }) {
        return Err(FormatError::write(
            Format::Sdf,
            DiagnosticKind::Inconsistent,
            format!("The value {key:?} of the geometry's columns has the name of a unit field."),
        )
        .with_detail(FormatErrorDetail::DataField {
            name: key.as_str().to_owned(),
        }));
    }
    let mut fields = Vec::new();
    let mut omitted = false;
    for (key, value) in row.iter() {
        let name = key.as_str();
        let cell = match value {
            PropertyValueRef::Bool(value) => Some(vec![SdfDataField::new(name, value.to_string())]),
            PropertyValueRef::Int(value) => Some(vec![SdfDataField::new(name, value.to_string())]),
            PropertyValueRef::Real { value, unit } => {
                // `{:?}` keeps a decimal point or an exponent, so the reader
                // takes the value back as a real.
                let number = SdfDataField::new(name, format!("{value:?}"));
                if unit == DIMENSIONLESS {
                    Some(vec![number])
                } else {
                    // The reader takes the unit field back only under a
                    // name that is a property key.
                    let symbol = unit.to_string();
                    let named = named_unit(&symbol) == Some(unit);
                    let fits = name.len() + UNIT_SUFFIX.len() <= MAX_PROPERTY_KEY_LEN;
                    (named && fits).then(|| {
                        vec![
                            number,
                            SdfDataField::new(format!("{name}{UNIT_SUFFIX}"), symbol),
                        ]
                    })
                }
            }
            PropertyValueRef::String(value) => {
                let field = SdfDataField::new(name, value);
                let framed = validate_data_field(&field).is_ok();
                (framed && !value.is_empty() && value.trim() == value).then(|| vec![field])
            }
        };
        match cell {
            Some(cell) => fields.extend(cell),
            None if policy == UnrepresentablePolicy::Fail => {
                return Err(FormatError::write(
                    Format::Sdf,
                    DiagnosticKind::Unsupported,
                    format!("SDF cannot represent the value {name:?} of the geometry's columns."),
                )
                .with_detail(FormatErrorDetail::UnrepresentableState(
                    GeometryField::SetColumns,
                )));
            }
            None => omitted = true,
        }
    }
    if omitted {
        omissions.record(WriteOmission::GeometryState {
            field: GeometryField::SetColumns,
            geometries: 1,
        });
    }
    Ok(fields)
}

/// A geometry's step, or its coordinate and the coordinate's unit, as data
/// fields, the number in the shortest decimal text that reads back to the
/// same value.
fn place_fields(place: OrderPlace) -> Vec<SdfDataField> {
    match place {
        OrderPlace::Step(step) => vec![SdfDataField::new(SDF_STEP_FIELD, step.to_string())],
        OrderPlace::Coordinate(coordinate) => vec![
            SdfDataField::new(SDF_COORDINATE_FIELD, coordinate.value().to_string()),
            SdfDataField::new(SDF_COORDINATE_UNIT_FIELD, coordinate.unit().to_string()),
        ],
        _ => Vec::new(),
    }
}

fn validate_title(title: &str) -> Result<(), FormatError> {
    let invalid = |message: &str| {
        Err(
            FormatError::write(Format::Sdf, DiagnosticKind::Unsupported, message)
                .with_detail(FormatErrorDetail::Title),
        )
    };
    if title.contains(['\r', '\n']) {
        return invalid("The title contains a line break.");
    }
    if title.trim() == "$$$$" {
        return invalid("The title is \"$$$$\".");
    }
    Ok(())
}

fn validate_data_field(field: &SdfDataField) -> Result<(), FormatError> {
    let invalid = |message: String| {
        Err(
            FormatError::write(Format::Sdf, DiagnosticKind::Unsupported, message).with_detail(
                FormatErrorDetail::DataField {
                    name: field.name().to_owned(),
                },
            ),
        )
    };
    let name = field.name();
    if name.is_empty() || name.trim() != name || name.contains(['<', '>', '\r', '\n']) {
        return invalid(format!(
            "The data field name {name:?} is empty, padded, or holds angle brackets or line breaks."
        ));
    }
    let value = field.value();
    if value.contains('\r') {
        return invalid(format!(
            "The value of data field {name:?} contains a carriage return."
        ));
    }
    if !value.is_empty() && value.split('\n').any(str::is_empty) {
        return invalid(format!(
            "The value of data field {name:?} contains a blank line."
        ));
    }
    if value.lines().any(|line| line.trim() == "$$$$") {
        return invalid(format!(
            "The value of data field {name:?} contains a \"$$$$\" line."
        ));
    }
    Ok(())
}
