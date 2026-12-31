//! The public XYZ entry points that `crate::xyz` re-exports.

use crate::xyz::{
    XyzDocument, XyzFrames, XyzParseOptions, XyzRead, XyzReadOptions, XyzSource, XyzWriteOptions,
};
use kekule_core::diagnostics::{FormatError, WriteReport};

/// Reads one XYZ frame as its structure, with the default options.
///
/// [`read_record()`] also returns what the source states beside the
/// structure and the issues reading found, and [`read_record_with()`] takes
/// options.
///
/// # Errors
///
/// As [`read_record()`].
pub fn read(text: &str) -> Result<kekule_core::structure::Structure, FormatError> {
    Ok(read_record(text)?.structure)
}

/// Reads one frame of an XYZ input as a structure, with connectivity
/// inferred from interatomic distances. By default the input must hold
/// exactly one frame; [`XyzReadOptions::frame`] selects one of several.
///
/// Uses the default options; [`read_record_with()`] takes others.
///
/// ```
/// use kekule::molecule::BondOrder;
/// use kekule::xyz;
///
/// let text = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";
/// let read = xyz::read_record(text)?;
/// assert_eq!(read.structure.topology().molecule_count(), 1);
/// assert_eq!(read.comment, "water");
/// assert_eq!(read.inferred_bonds.len(), 2);
/// assert!(read.inferred_bonds.iter().all(|bond| bond.order == BondOrder::Single));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// A [`FormatError`] of format
/// [`Format::Xyz`](kekule_core::diagnostics::Format::Xyz): the errors of
/// [`parse`] for the text; and `InvalidValue` for an unknown element, a
/// frame without atoms, or a coordinate that is not finite or lies beyond
/// 1e15 Å, `Unsupported` for further columns unless reading is
/// [lenient](XyzReadOptions::lenient), `Inconsistent` when the frame
/// selection does not match the input, `Limit` when an atom has more
/// contacts than the options allow, and `Chemistry` when the structure
/// cannot be published.
pub fn read_record(text: &str) -> Result<XyzRead, FormatError> {
    read_record_with(text, &Default::default())
}

/// [`read_record()`] under `options`.
///
/// # Errors
///
/// As [`read_record()`].
pub fn read_record_with(text: &str, options: &XyzReadOptions) -> Result<XyzRead, FormatError> {
    let document = crate::xyz::parse_xyz_str(text, options.parse_options())?;
    crate::xyz::interpret::interpret_xyz(&document, options)
}

/// Parses the frames of a multi-frame XYZ input without assigning molecular
/// meaning, for [`XyzDocument::interpret_structure_set`]; [`read`] reads one
/// frame. The options set the resource limits.
///
/// Uses the default options; [`parse_with()`] takes others.
///
/// Blank lines may follow the last frame; any other content after them
/// is a syntax error. Empty input has no frames.
///
/// # Errors
///
/// Returns a [`FormatError`] of format
/// [`Format::Xyz`](kekule_core::diagnostics::Format::Xyz) and kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds the options,
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for a malformed count line or a truncated frame, and
/// [`DiagnosticKind::InvalidValue`](kekule_core::diagnostics::DiagnosticKind::InvalidValue)
/// for a frame of zero atoms or a coordinate that is not a finite number.
pub fn parse(input: &str) -> Result<XyzDocument, FormatError> {
    parse_with(input, &Default::default())
}

/// [`parse()`] under `options`.
///
/// # Errors
///
/// As [`parse()`].
pub fn parse_with(input: &str, options: &XyzParseOptions) -> Result<XyzDocument, FormatError> {
    let options = *options;
    crate::xyz::parse_xyz_str(input, options)
}

/// Reads and parses XYZ frames from `reader`.
///
/// Uses the default options; [`parse_reader_with()`] takes others.
///
/// # Errors
///
/// As [`parse`]. The configured byte limit is enforced while reading,
/// before the input is held in memory; a read failure or non-UTF-8 input
/// fails with [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn parse_reader(reader: impl std::io::Read) -> Result<XyzDocument, FormatError> {
    parse_reader_with(reader, &Default::default())
}

/// [`parse_reader()`] under `options`.
///
/// # Errors
///
/// As [`parse_reader()`].
pub fn parse_reader_with(
    reader: impl std::io::Read,
    options: &XyzParseOptions,
) -> Result<XyzDocument, FormatError> {
    let options = *options;
    crate::xyz::parse_xyz_reader(reader, options)
}

/// Streams the frames of an XYZ input from `reader`, one at a time.
///
/// Uses the default options; [`frames_with()`] takes others.
///
/// Each item is one frame or the error that ends the stream: a frame's
/// atom-count line says where the next begins, so none follows a malformed
/// frame. Memory is bounded by one frame, and the limits of the options apply
/// to the input read so far. Taking only the first frame reads little more
/// of the input than that frame.
///
/// ```
/// use kekule::xyz::{self, XyzDocument};
///
/// // A complete frame, then one cut short.
/// let text = "1\nhelium\nHe 0 0 0\n2\n\nHe 0 0 0\n";
/// let mut frames = xyz::frames(text.as_bytes());
/// let first = frames.next().unwrap()?;
/// assert_eq!(first.comment(), "helium");
/// assert!(frames.next().unwrap().is_err());
/// assert!(frames.next().is_none());
/// let set = XyzDocument::new(vec![first])
///     .interpret_structure_set()?
///     .into_structure_set();
/// assert_eq!(set.topology().atom_count(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// An item is the [`FormatError`] [`parse`] gives for its frame, at the
/// line in the input; a read failure or a line that is not UTF-8 is of kind
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn frames<R: std::io::Read>(reader: R) -> XyzFrames<R> {
    frames_with(reader, &Default::default())
}

/// [`frames()`] under `options`.
pub fn frames_with<R: std::io::Read>(reader: R, options: &XyzParseOptions) -> XyzFrames<R> {
    let options = *options;
    XyzFrames::new(reader, options)
}

/// Writes a structure as one frame, or a structure set as one frame per
/// geometry, and reports what the text leaves out.
///
/// XYZ carries each atom's element and position only. The report holds the
/// topology content every frame leaves out: bonds; atoms whose
/// implicit-hydrogen count is nonzero, or inferred and not yet perceived,
/// since XYZ readers fix every count at zero; atoms with a nonzero formal
/// charge, an isotope, radical electrons, or an atom-map number; atoms with
/// an atom name, lost with their residue and chain, unlike the unnamed atoms
/// of the `UNL` residues of an interpreted XYZ file; and molecules with
/// represented stereo. It also holds the state omitted under the policies of `options`,
/// and the occupancies and B factors, which are always left out. The whole
/// source is checked before the first byte is written.
///
/// ```
/// use kekule::xyz;
///
/// let text = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";
/// let structure = xyz::read(text)?;
/// let options = xyz::XyzWriteOptions {
///     decimal_places: 3,
///     comment: "water".into(),
///     ..Default::default()
/// };
/// let (written, report) = xyz::write_with(&structure, &options)?;
/// assert_eq!(written, text);
/// assert_eq!(report.omissions.len(), 1); // the two inferred bonds
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// A write [`FormatError`] of format
/// [`Format::Xyz`](kekule_core::diagnostics::Format::Xyz) and kind
/// [`DiagnosticKind::InvalidValue`](kekule_core::diagnostics::DiagnosticKind::InvalidValue)
/// for more than 17 [`XyzWriteOptions::decimal_places`] or a
/// [`XyzWriteOptions::comment`] that contains a line break, of kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// for a comment of more than 1 MiB, and of kind
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// for a topology without atoms, a coordinate that is not finite in the
/// output unit, and state `options` do not omit, such as a structure set's
/// own properties, the last with
/// [`FormatErrorDetail::UnrepresentableState`](kekule_core::diagnostics::FormatErrorDetail::UnrepresentableState);
/// and of kind
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// for a structure set without geometries, and, with
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// as its source, for an [`XyzSource::perception`] computed for another
/// topology layout. An error about one geometry of a
/// set names it as its 1-based [`record`](FormatError::record).
pub fn write<'a>(source: impl Into<XyzSource<'a>>) -> Result<(String, WriteReport), FormatError> {
    write_with(source, &Default::default())
}

/// [`write()`] under `options`.
///
/// # Errors
///
/// As [`write()`].
pub fn write_with<'a>(
    source: impl Into<XyzSource<'a>>,
    options: &XyzWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let options = options.clone();
    crate::xyz::write::write_xyz(source, options)
}

/// Streams the text [`write()`] would return and returns its report.
///
/// Uses the default options; [`write_to_with()`] takes others.
///
/// # Errors
///
/// The errors of [`write()`]; a failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a>(
    writer: impl std::io::Write,
    source: impl Into<XyzSource<'a>>,
) -> Result<WriteReport, FormatError> {
    write_to_with(writer, source, &Default::default())
}

/// [`write_to()`] under `options`.
///
/// # Errors
///
/// As [`write_to()`].
pub fn write_to_with<'a>(
    mut writer: impl std::io::Write,
    source: impl Into<XyzSource<'a>>,
    options: &XyzWriteOptions,
) -> Result<WriteReport, FormatError> {
    let options = options.clone();
    crate::xyz::write::write_xyz_to(&mut writer, source, options)
}
