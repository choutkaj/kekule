//! The public SDF entry points that `crate::sdf` re-exports.

use crate::sdf::{SdfRead, SdfReadOptions, SdfRecords, SdfWriteInput, SdfWriteOptions};
use kekule_core::diagnostics::FormatError;

/// Assembles read records, in order, into one structure set whose
/// geometries share the first record's topology, record `i` becoming geometry
/// `i`. Sibling records never form a set implicitly, and the set states
/// only what the records state.
///
/// A record's data fields stay with its read, and they become its geometry's
/// own properties: each field that no record repeats, under its name as the
/// key. A field holds integers, reals, or booleans (`true`, `false`) when every
/// record's value reads as one, and the trimmed text otherwise, so a field
/// whose type differs between records reads as text. A record without the
/// field, or with an empty value, has no value. In a field of numbers, `NaN`,
/// `N/A`, and `NA`, in any case, are no value too, so one `N/A` keeps a score
/// field numeric. A field that names another field's unit, such as
/// `<name>.unit`, is a field like any other. No field says how much a geometry
/// weighs or which cluster it belongs to: log weights and a
/// `kekule::clustering::Clustering` of the set say that.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::sdf;
/// use kekule::structure::{Structure, Positions};
///
/// let water = kekule::smiles::read("O")?;
/// let positions = Positions::from_angstrom(vec![Point3::new(0.0, 0.0, 0.0)])?;
/// let structure = Structure::new(water, positions)?;
/// let (text, _) = sdf::write([&structure, &structure])?;
/// let records = sdf::records(text.as_bytes())
///     .collect::<Result<Vec<_>, _>>()?;
/// let set = sdf::structure_set(&records)?;
/// assert_eq!(set.len(), 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// when the records do not form a structure set: none, or differing
/// topologies.
pub fn structure_set<'a>(
    records: impl IntoIterator<Item = &'a SdfRead>,
) -> Result<kekule_core::structure::StructureSet, FormatError> {
    crate::sdf::sdf_structure_set(records)
}

/// Reads one SDF record as its structure, with the default options.
///
/// [`read_record()`] also returns what the source states beside the
/// structure and the issues reading found, and [`read_record_with()`] takes
/// options.
///
/// # Errors
///
/// As [`read_record()`].
pub fn read(text: &str) -> Result<kekule_core::structure::Structure, FormatError> {
    Ok(read_record(text)?.molfile.structure)
}

/// Reads the one record of an SDF input as one structure, with its data
/// fields. The record must end with a `$$$$` line unless reading is
/// [lenient](SdfReadOptions::lenient); [`records`] reads an input of
/// several records.
///
/// Uses the default options; [`read_record_with()`] takes others.
///
/// # Errors
///
/// A [`FormatError`] of format
/// [`Format::Sdf`](kekule_core::diagnostics::Format::Sdf) naming record 1:
/// kind [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for an input of no records or of more than one, a missing final `$$$$`
/// line of a strict read, and a malformed data field;
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the record exceeds the options; and the errors of
/// [`molfile::read`](crate::molfile::read) for its connection table.
pub fn read_record(text: &str) -> Result<SdfRead, FormatError> {
    read_record_with(text, &Default::default())
}

/// [`read_record()`] under `options`.
///
/// # Errors
///
/// As [`read_record()`].
pub fn read_record_with(text: &str, options: &SdfReadOptions) -> Result<SdfRead, FormatError> {
    crate::sdf::document::read_sdf(text, *options)
}

/// Streams the records of an SDF input from `reader`, each read as [`read`]
/// reads a record and bounded by the record limits of the options.
///
/// Uses the default options; [`records_with()`] takes others.
///
/// Each item is one record or the failure of one record; reading resumes at
/// the next `$$$$` delimiter after a malformed, oversized, or non-UTF-8
/// record, or one that does not read. Memory is bounded by one record.
pub fn records<R: std::io::Read>(reader: R) -> SdfRecords<R> {
    records_with(reader, &Default::default())
}

/// [`records()`] under `options`.
pub fn records_with<R: std::io::Read>(reader: R, options: &SdfReadOptions) -> SdfRecords<R> {
    SdfRecords::new(reader, *options)
}

/// Writes independent records in input order, with the
/// [`WriteReport`](kekule_core::diagnostics::WriteReport) of what they left out
/// under
/// [`UnrepresentablePolicy::Omit`](kekule_core::diagnostics::UnrepresentablePolicy::Omit):
/// structures' cells, geometry state, occupancies, B factors, and properties
/// ([`SdfWriteOptions::molfile`]), counted over all records.
///
/// Uses the default options; [`write_with()`] takes others.
///
/// Only the stereo a record's topology states is written: a structure read
/// from mmCIF, PDB, or XYZ states none, so its centers are written as
/// unknown. State them first with
/// `kekule::stereo::coordinates::stereo_from_coordinates`.
///
/// Records convert from structures, structure views
/// ([`SdfRecordSource::structure`](crate::sdf::SdfRecordSource::structure)), or
/// read records, which keep their titles and data fields. A structure set
/// (`sdf::write(&set, options)`) writes one record per geometry, which
/// [`structure_set`] reads back with its properties; the set's own properties
/// fail the write or are reported omitted under
/// [`MolfileWriteOptions::properties`](crate::molfile::MolfileWriteOptions::properties)
/// ([`GeometryField::SetProperties`](kekule_core::diagnostics::GeometryField::SetProperties)).
///
/// # Errors
///
/// The errors of [`molfile::write`](crate::molfile::write) for any record,
/// and
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// or
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// for a title or data field the format cannot hold.
pub fn write<'a>(
    records: impl SdfWriteInput<'a>,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    write_with(records, &Default::default())
}

/// [`write()`] under `options`.
///
/// # Errors
///
/// As [`write()`].
pub fn write_with<'a>(
    records: impl SdfWriteInput<'a>,
    options: &SdfWriteOptions,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    let options = *options;
    crate::sdf::write_sdf(records, options)
}

/// Streams the records [`write()`] would return, each as soon as it is
/// rendered, and returns their report; wrap an unbuffered sink such as
/// a `File` in a [`BufWriter`](std::io::BufWriter).
///
/// Uses the default options; [`write_to_with()`] takes others.
///
/// # Errors
///
/// The errors of [`write()`]; records before the failing one have already
/// reached `writer`. A failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a>(
    writer: impl std::io::Write,
    records: impl SdfWriteInput<'a>,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    write_to_with(writer, records, &Default::default())
}

/// [`write_to()`] under `options`.
///
/// # Errors
///
/// As [`write_to()`].
pub fn write_to_with<'a>(
    mut writer: impl std::io::Write,
    records: impl SdfWriteInput<'a>,
    options: &SdfWriteOptions,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    let options = *options;
    crate::sdf::write_sdf_to(&mut writer, records, options)
}
