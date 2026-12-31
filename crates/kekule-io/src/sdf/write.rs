//! SDF writing: independent Molfile records, each with a title and data fields.
use std::collections::BTreeSet;
use std::io::Write;

use kekule_core::properties::{OwnerProperties, PropertyUnit, PropertyValue, MAX_PROPERTY_KEY_LEN};
use kekule_core::structure::{AsStructureView, Structure, StructureSet, StructureView};

use super::document::{SdfDataField, SdfRead};
use crate::formats::write_policy::check_geometry_state;
use crate::molfile::write::render_structure;
use crate::molfile::MolfileWriteOptions;
use kekule_core::diagnostics::Carries;
use kekule_core::diagnostics::{
    unrepresentable_state, DiagnosticKind, Format, FormatError, FormatErrorDetail, GeometryField,
    Omissions, UnrepresentablePolicy, WriteOmission, WriteReport,
};

/// Options of SDF writing: the [`MolfileWriteOptions`] each record's CTAB is
/// written with. The policies apply per record, and the report counts the
/// records written without each kind of state, except that a geometry's own
/// properties are written as data fields ([`SdfRecordSource`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SdfWriteOptions {
    /// The options of each record's CTAB.
    pub molfile: MolfileWriteOptions,
}

impl From<MolfileWriteOptions> for SdfWriteOptions {
    fn from(molfile: MolfileWriteOptions) -> Self {
        Self { molfile }
    }
}

/// The data field, and geometry property, that holds a geometry's energy by
/// convention: a real of an energy unit, written as any real property is,
/// beside a `kekule.energy.unit` field naming its unit, such as `kJ/mol`
/// ([`PropertyUnit::KilojoulePerMole`](kekule_core::properties::PropertyUnit::KilojoulePerMole)).
/// Kekule neither requires nor reserves it: it is the one name for hosts
/// that exchange energies through SDF, so that their files agree.
pub const ENERGY_FIELD: &str = "kekule.energy";

/// An SDF record carries a geometry's own properties as data fields.
const SDF_CARRIES: Carries = Carries {
    properties: true,
    ..Carries::POSITIONS
};

/// One SDF record: a structure view with an optional title and data fields.
///
/// Convert from `&Structure` or `&SdfRead`, which keeps its title and data
/// fields, or build one with [`Self::structure`] or, for a
/// view such as a geometry of a structure set, [`Self::view`];
/// `sdf::write_with(&set, &options)` writes a record per geometry.
///
/// The geometry's own properties follow the data fields, a field per value
/// named by its key: an integer or a boolean (`true`, `false`) as text, a
/// real in the shortest decimal text that reads back to it, with a
/// `<key>.unit` field naming any unit but dimensionless, and a string as it
/// is. A geometry's time and MD step, and the velocities, forces,
/// occupancies, and B factors of a geometry or structure, fail unless
/// [`MolfileWriteOptions::geometry_metadata`] omits them. Per-atom
/// properties and a value SDF cannot carry (an empty or space-padded string,
/// one SDF cannot frame, or a real with a unit whose key leaves no room for
/// `.unit`) fail unless [`MolfileWriteOptions::properties`] omits them. A
/// value named like another field of the record, or like the `<key>.unit`
/// field of a real value, fails with `Inconsistent`. Text that reads as a
/// number or a boolean reads back as one.
#[derive(Debug, Clone, Copy)]
pub struct SdfRecordSource<'a> {
    /// The structure view the record's CTAB is written from.
    pub structure: StructureView<'a>,
    /// The Molfile title line of the record; empty by default. Writing fails
    /// with `Unsupported` for a title containing a line break or equal to
    /// `$$$$`.
    pub title: &'a str,
    /// The data fields, written in order; none by default. The geometry's
    /// own properties still follow them. Writing fails with `Unsupported`
    /// for a field SDF cannot frame (an empty, untrimmed, or bracketed name,
    /// or a value with a carriage return, blank line, or `$$$$` line).
    pub data_fields: &'a [SdfDataField],
}

impl<'a> SdfRecordSource<'a> {
    /// A record of any structure view, with an empty title and no data fields.
    pub fn structure(structure: &'a (impl AsStructureView + ?Sized)) -> Self {
        Self::view(structure.as_structure_view())
    }

    /// A record of a borrowed view, such as one geometry of a structure set
    /// written on its own, without the set's properties.
    pub const fn view(structure: StructureView<'a>) -> Self {
        Self {
            structure,
            title: "",
            data_fields: &[],
        }
    }
}

impl<'a> From<&'a Structure> for SdfRecordSource<'a> {
    fn from(structure: &'a Structure) -> Self {
        Self::structure(structure)
    }
}

mod sealed {
    pub trait Sealed {}
}

/// What [`write`](crate::sdf::write) writes: records, as an array, a `Vec`, a
/// borrowed slice, array or `Vec`, or a mapped iterator (`iter.map(..)`) of
/// anything that converts into an [`SdfRecordSource`]; or a structure set as
/// one record per geometry. Collect other iterators of records into a `Vec`
/// first. A set's own properties have no SDF
/// representation; they fail the write or are reported omitted under
/// [`MolfileWriteOptions::properties`]. A geometry of a set taken as a
/// record of its own ([`SdfRecordSource::structure`]) leaves them behind.
pub trait SdfWriteInput<'a>: sealed::Sealed {
    #[doc(hidden)]
    fn into_records(
        self,
    ) -> (
        Option<&'a StructureSet>,
        Box<dyn Iterator<Item = SdfRecordSource<'a>> + 'a>,
    );
}

/// Boxes records of a container for [`SdfWriteInput::into_records`].
fn boxed_records<'a, R: Into<SdfRecordSource<'a>> + 'a>(
    records: impl IntoIterator<Item = R, IntoIter: 'a>,
) -> (
    Option<&'a StructureSet>,
    Box<dyn Iterator<Item = SdfRecordSource<'a>> + 'a>,
) {
    (None, Box::new(records.into_iter().map(Into::into)))
}

/// Implements [`SdfWriteInput`] for containers of records: the input types
/// a crate other than the one defining [`StructureSet`] can name beside
/// `&StructureSet` without overlapping it.
macro_rules! record_containers {
    ($(impl[$($generics:tt)*] for $container:ty where $item:ty;)*) => {$(
        impl<$($generics)*> sealed::Sealed for $container where $item: Into<SdfRecordSource<'a>> {}

        impl<$($generics)*> SdfWriteInput<'a> for $container
        where
            $item: Into<SdfRecordSource<'a>> + 'a,
        {
            fn into_records(
                self,
            ) -> (
                Option<&'a StructureSet>,
                Box<dyn Iterator<Item = SdfRecordSource<'a>> + 'a>,
            ) {
                boxed_records(self)
            }
        }
    )*};
}

record_containers! {
    impl['a, R, const N: usize] for [R; N] where R;
    impl['a, R] for Vec<R> where R;
    impl['a, T] for &'a [T] where &'a T;
    impl['a, T, const N: usize] for &'a [T; N] where &'a T;
    impl['a, T] for &'a Vec<T> where &'a T;
}

impl<'a, I, F, R> sealed::Sealed for std::iter::Map<I, F>
where
    I: Iterator,
    F: FnMut(I::Item) -> R,
    R: Into<SdfRecordSource<'a>>,
{
}

impl<'a, I, F, R> SdfWriteInput<'a> for std::iter::Map<I, F>
where
    I: Iterator + 'a,
    F: FnMut(I::Item) -> R + 'a,
    R: Into<SdfRecordSource<'a>> + 'a,
{
    fn into_records(
        self,
    ) -> (
        Option<&'a StructureSet>,
        Box<dyn Iterator<Item = SdfRecordSource<'a>> + 'a>,
    ) {
        boxed_records(self)
    }
}

impl sealed::Sealed for &StructureSet {}

impl<'a> SdfWriteInput<'a> for &'a StructureSet {
    fn into_records(
        self,
    ) -> (
        Option<&'a StructureSet>,
        Box<dyn Iterator<Item = SdfRecordSource<'a>> + 'a>,
    ) {
        (Some(self), Box::new(self.iter().map(SdfRecordSource::view)))
    }
}

impl<'a> From<&'a SdfRead> for SdfRecordSource<'a> {
    fn from(record: &'a SdfRead) -> Self {
        Self {
            title: &record.molfile.title,
            data_fields: &record.data_fields,
            ..Self::structure(&record.molfile.structure)
        }
    }
}

/// See [`crate::sdf::write`].
pub(crate) fn write_sdf<'a>(
    records: impl SdfWriteInput<'a>,
    options: SdfWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let mut output = Vec::new();
    let report = write_sdf_to(&mut output, records, options)?;
    let text = String::from_utf8(output).expect("SDF writer emits UTF-8");
    Ok((text, report))
}

/// See [`crate::sdf::write_to`].
pub(crate) fn write_sdf_to<'a>(
    writer: &mut impl Write,
    records: impl SdfWriteInput<'a>,
    options: SdfWriteOptions,
) -> Result<WriteReport, FormatError> {
    let mut omissions = Omissions::default();
    let (set, records) = records.into_records();
    if let Some(set) = set.filter(|set| !set.is_empty() && !set.properties().is_empty()) {
        let field = GeometryField::SetProperties;
        if options.molfile.properties == UnrepresentablePolicy::Fail {
            return Err(FormatError::write(
                Format::Sdf,
                DiagnosticKind::Unsupported,
                unrepresentable_state(Format::Sdf, field, None),
            )
            .with_detail(FormatErrorDetail::UnrepresentableState(field))
            .in_record(1));
        }
        omissions.record(WriteOmission::GeometryState {
            field,
            geometries: set.len(),
        });
    }
    for (number, record) in (1..).zip(records) {
        write_record(writer, record, options, &mut omissions)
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
    let own_fields = property_fields(
        record.structure.properties().owner(),
        options.properties,
        omissions,
    )?;
    for field in record.data_fields {
        validate_data_field(field)?;
    }
    // The reader takes a value's field back as a value only when no other
    // field of the record has its name.
    let mut names = record
        .data_fields
        .iter()
        .map(SdfDataField::name)
        .collect::<BTreeSet<_>>();
    for field in &own_fields {
        if !names.insert(field.name()) {
            return Err(FormatError::write(
                Format::Sdf,
                DiagnosticKind::Inconsistent,
                format!(
                    "The data field {:?} of the geometry's properties is already in the record.",
                    field.name()
                ),
            )
            .with_detail(FormatErrorDetail::DataField {
                name: field.name().to_owned(),
            }));
        }
    }
    let molfile = |error: FormatError| error.in_format(Format::Sdf);
    let ctab =
        render_structure(record.structure, record.title, options.version).map_err(molfile)?;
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

/// A geometry's own properties as data fields, in key order. A value SDF
/// cannot carry fails under [`UnrepresentablePolicy::Fail`] and is
/// otherwise left out, the record counting once. A value named like the
/// unit field of a real value fails with `Inconsistent`, as the reader would
/// take it for that unit.
fn property_fields(
    properties: &OwnerProperties,
    policy: UnrepresentablePolicy,
    omissions: &mut Omissions,
) -> Result<Vec<SdfDataField>, FormatError> {
    let reals = properties
        .iter()
        .filter(|(_, value)| matches!(value, PropertyValue::Real { .. }))
        .map(|(key, _)| key.as_str())
        .collect::<BTreeSet<_>>();
    if let Some((key, _)) = properties.iter().find(|(key, _)| {
        key.as_str()
            .strip_suffix(UNIT_SUFFIX)
            .is_some_and(|base| reals.contains(base))
    }) {
        return Err(FormatError::write(
            Format::Sdf,
            DiagnosticKind::Inconsistent,
            format!("The geometry property {key:?} has the name of a unit field."),
        )
        .with_detail(FormatErrorDetail::DataField {
            name: key.as_str().to_owned(),
        }));
    }
    let mut fields = Vec::new();
    let mut omitted = false;
    for (key, value) in properties.iter() {
        let name = key.as_str();
        let cell = match value {
            PropertyValue::Bool(value) => Some(vec![SdfDataField::new(name, value.to_string())]),
            PropertyValue::Int(value) => Some(vec![SdfDataField::new(name, value.to_string())]),
            PropertyValue::Real { value, unit } => {
                // `{:?}` keeps a decimal point or an exponent, so the reader
                // takes the value back as a real.
                let number = SdfDataField::new(name, format!("{value:?}"));
                if *unit == PropertyUnit::Dimensionless {
                    Some(vec![number])
                } else {
                    // The reader takes the unit field back only under a
                    // name that is a property key.
                    let fits = name.len() + UNIT_SUFFIX.len() <= MAX_PROPERTY_KEY_LEN;
                    fits.then(|| {
                        vec![
                            number,
                            SdfDataField::new(format!("{name}{UNIT_SUFFIX}"), unit.symbol()),
                        ]
                    })
                }
            }
            PropertyValue::String(value) => {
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
                    format!("SDF cannot represent the geometry property {name:?}."),
                )
                .with_detail(FormatErrorDetail::UnrepresentableState(
                    GeometryField::Properties,
                )));
            }
            None => omitted = true,
        }
    }
    if omitted {
        omissions.record(WriteOmission::GeometryState {
            field: GeometryField::Properties,
            geometries: 1,
        });
    }
    Ok(fields)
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
