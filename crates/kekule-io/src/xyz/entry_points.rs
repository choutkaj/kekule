//! The public XYZ entry points that `crate::xyz` re-exports.

use crate::xyz::{XyzRead, XyzReadOptions, XyzSource, XyzWriteOptions};
use kekule_core::diagnostics::{FormatError, WriteReport};

/// Reads one frame of an XYZ input as a structure, with connectivity
/// inferred from interatomic distances. By default the input must hold
/// exactly one frame; [`XyzReadOptions::frame`] selects one of several.
///
/// Every frame of the input is parsed and must be well formed, and the
/// limits of `options` count every frame, but only the selected frame is
/// kept and interpreted. Blank lines may follow the last frame; any other
/// content after them is a syntax error. To read every frame of a
/// multi-frame file, read the first with
/// [`XyzFrameSelection::First`](crate::xyz::XyzFrameSelection::First) for its
/// topology and stream the frames against that topology with the XYZ
/// trajectory readers of `kekule-traj`.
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
/// [`Format::Xyz`](kekule_core::diagnostics::Format::Xyz). Parsing any frame
/// fails with kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds [`XyzReadOptions::max_input_bytes`] or
/// [`XyzReadOptions::max_atom_records`],
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for a malformed count line or a truncated frame, and
/// [`DiagnosticKind::InvalidValue`](kekule_core::diagnostics::DiagnosticKind::InvalidValue)
/// for a frame of zero atoms or a coordinate that is not a finite number.
/// Interpreting the selected frame fails with `InvalidValue` for an unknown
/// element or a coordinate beyond 1e15 Å, `Unsupported` for further columns
/// unless reading is [lenient](XyzReadOptions::lenient), `Inconsistent` when
/// the frame selection does not match the input, `Limit` when an atom has
/// more contacts than `options` allows, and `Chemistry` when the structure
/// cannot be published.
pub fn read(text: &str, options: &XyzReadOptions) -> Result<XyzRead, FormatError> {
    let parsed =
        crate::xyz::document::parse_xyz_str(text, options.parse_limits(), options.kept_frame())?;
    crate::xyz::interpret::interpret_xyz(&parsed, options)
}

/// Writes a structure as one frame and reports what the text leaves out.
///
/// XYZ carries each atom's element and position only. The report holds the
/// topology content the frame leaves out: bonds; atoms whose
/// implicit-hydrogen count is nonzero, or inferred and not yet perceived,
/// since XYZ readers fix every count at zero; atoms with a nonzero formal
/// charge, an isotope, radical electrons, or an atom-map number; atoms with
/// an atom name, lost with their residue and chain, unlike the unnamed atoms
/// of the `UNL` residues of an interpreted XYZ file; and molecules with
/// represented stereo. It also holds the state omitted under the policies of `options`,
/// and the occupancies and B factors, which are always left out. The whole
/// source is checked before the first byte is written. The XYZ trajectory
/// writer of `kekule-traj` writes several geometries of one topology, such as
/// those of a structure set, as one frame each.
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
/// output unit, and state `options` do not omit, such as a cell, the last
/// with
/// [`FormatErrorDetail::UnrepresentableState`](kekule_core::diagnostics::FormatErrorDetail::UnrepresentableState);
/// and of kind
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent),
/// with
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// as its source, for an [`XyzSource::perception`] computed for another
/// topology layout.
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
