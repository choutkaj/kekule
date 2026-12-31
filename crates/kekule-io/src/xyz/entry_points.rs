//! The public XYZ entry points that `crate::xyz` re-exports.

use crate::xyz::{
    XyzDocument, XyzFrames, XyzParseOptions, XyzRead, XyzReadOptions, XyzSource, XyzWriteOptions,
};
use kekule_core::diagnostics::{FormatError, WriteReport};

/// Reads one frame of an XYZ input as a structure, with connectivity
/// inferred from interatomic distances. By default the input must hold
/// exactly one frame; [`XyzReadOptions::frame`] selects one of several.
///
/// ```
/// use kekule::molecule::BondOrder;
/// use kekule::xyz;
///
/// let text = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";
/// let read = xyz::read(text, &Default::default())?;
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
/// [`parse_str`] for the text; and `InvalidValue` for an unknown element, a
/// frame without atoms, or a coordinate that is not finite or lies beyond
/// 1e15 Å, `Unsupported` for further columns unless reading is
/// [lenient](XyzReadOptions::lenient), `Inconsistent` when the frame
/// selection does not match the input, `Limit` when an atom has more
/// contacts than `options` allows, and `Chemistry` when the structure
/// cannot be published.
pub fn read(text: &str, options: &XyzReadOptions) -> Result<XyzRead, FormatError> {
    let document = crate::xyz::parse_xyz_str(text, options.parse_options())?;
    crate::xyz::interpret::interpret_xyz(&document, options)
}

/// Parses the frames of a multi-frame XYZ input without assigning molecular
/// meaning, for [`XyzDocument::interpret_structure_set`]; [`read`] reads one
/// frame. `options` sets the resource limits.
///
/// Blank lines may follow the last frame; any other content after them
/// is a syntax error. Empty input has no frames.
///
/// # Errors
///
/// Returns a [`FormatError`] of format
/// [`Format::Xyz`](kekule_core::diagnostics::Format::Xyz) and kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds `options`,
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for a malformed count line or a truncated frame, and
/// [`DiagnosticKind::InvalidValue`](kekule_core::diagnostics::DiagnosticKind::InvalidValue)
/// for a frame of zero atoms or a coordinate that is not a finite number.
pub fn parse_str(input: &str, options: XyzParseOptions) -> Result<XyzDocument, FormatError> {
    crate::xyz::parse_xyz_str(input, options)
}

/// Reads and parses XYZ frames from `reader`.
///
/// # Errors
///
/// As [`parse_str`]. The configured byte limit is enforced while reading,
/// before the input is held in memory; a read failure or non-UTF-8 input
/// fails with [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn parse_reader(
    reader: impl std::io::Read,
    options: XyzParseOptions,
) -> Result<XyzDocument, FormatError> {
    crate::xyz::parse_xyz_reader(reader, options)
}

/// Streams the frames of an XYZ input from `reader`, one at a time.
///
/// Each item is one frame or the error that ends the stream: a frame's
/// atom-count line says where the next begins, so none follows a malformed
/// frame. Memory is bounded by one frame, and the limits of `options` apply
/// to the input read so far. Taking only the first frame reads little more
/// of the input than that frame.
///
/// ```
/// use kekule::xyz::{self, XyzDocument};
///
/// // A complete frame, then one cut short.
/// let text = "1\nhelium\nHe 0 0 0\n2\n\nHe 0 0 0\n";
/// let mut frames = xyz::frames(text.as_bytes(), Default::default());
/// let first = frames.next().unwrap()?;
/// assert_eq!(first.comment(), "helium");
/// assert!(frames.next().unwrap().is_err());
/// assert!(frames.next().is_none());
/// let set = XyzDocument::new(vec![first])
///     .interpret_structure_set(Default::default())?
///     .into_structure_set();
/// assert_eq!(set.topology().atom_count(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// An item is the [`FormatError`] [`parse_str`] gives for its frame, at the
/// line in the input; a read failure or a line that is not UTF-8 is of kind
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn frames<R: std::io::Read>(reader: R, options: XyzParseOptions) -> XyzFrames<R> {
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
/// let structure = xyz::read(text, &Default::default())?.structure;
/// let options = xyz::XyzWriteOptions {
///     decimal_places: 3,
///     comment: "water".into(),
///     ..Default::default()
/// };
/// let (written, report) = xyz::write(&structure, options)?;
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
pub fn write<'a>(
    source: impl Into<XyzSource<'a>>,
    options: XyzWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    crate::xyz::write::write_xyz(source, options)
}

/// Streams the text [`write()`] would return and returns its report.
///
/// # Errors
///
/// The errors of [`write()`]; a failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a>(
    writer: &mut impl std::io::Write,
    source: impl Into<XyzSource<'a>>,
    options: XyzWriteOptions,
) -> Result<WriteReport, FormatError> {
    crate::xyz::write::write_xyz_to(writer, source, options)
}
