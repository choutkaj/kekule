//! The public XYZ entry points that `crate::xyz` re-exports.

use crate::xyz::{XyzRead, XyzReadOptions, XyzSource, XyzWriteOptions};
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
/// Every frame of the input is parsed and must be well formed, and the
/// limits of the options count every frame, but only the selected frame is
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
/// more contacts than the options allow, and `Chemistry` when the structure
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
    let parsed =
        crate::xyz::document::parse_xyz_str(text, options.parse_limits(), options.kept_frame())?;
    crate::xyz::interpret::interpret_xyz(&parsed, options)
}

/// Writes a structure as one frame and reports what the text leaves out.
///
/// Uses the default options; [`write_with()`] takes others.
///
/// XYZ carries each atom's element and position only. The report holds the
/// topology content the frame leaves out: bonds; atoms whose implicit-hydrogen
/// count is nonzero, or inferred and not yet perceived, since XYZ readers fix
/// every count at zero; atoms with a nonzero formal charge, an isotope, radical
/// electrons, or an atom-map number; atoms with an atom name, lost with their
/// residue and chain, unlike the unnamed atoms of the `UNL` residues of an
/// interpreted XYZ file; and molecules with represented stereo. It also holds
/// the state omitted under the policies of the options, and the occupancies and
/// B factors, which are always left out. The whole source is checked before the
/// first byte is written. The XYZ trajectory writer of `kekule-traj` writes
/// several geometries of one topology, such as those of a structure set, as one
/// frame each.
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
/// output unit, and state the options do not omit, such as a cell, the last
/// with
/// [`FormatErrorDetail::UnrepresentableState`](kekule_core::diagnostics::FormatErrorDetail::UnrepresentableState);
/// and of kind
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent),
/// with
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// as its source, for an [`XyzSource::with_perception`] computed for another
/// topology layout.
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
