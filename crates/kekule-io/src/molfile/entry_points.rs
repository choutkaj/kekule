//! The public Molfile entry points that `crate::molfile` re-exports.

use crate::molfile::{MolfileRead, MolfileReadOptions, MolfileSource, MolfileWriteOptions};
use kekule_core::diagnostics::FormatError;

/// Reads one V2000 or V3000 Molfile as one structure, interpreting its
/// graph, its stereo marks and parities, and the configurations its 3D
/// coordinates specify, leaving explicitly unknown ones unknown. Content
/// Kekule does not read fails unless [`MolfileReadOptions::lenient`] omits
/// it. No perception runs; a valence outside the coordinate-stereo model
/// keeps the graph and is reported.
///
/// # Errors
///
/// A [`FormatError`] located at the offending line: kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds `options`; `Syntax`, `InvalidValue`,
/// `InvalidReference`, `Inconsistent` or `Unsupported` when the connection
/// table is malformed or uses content Kekule does not read, including
/// unsupported content of a strict read and valences Kekule cannot resolve;
/// `InvalidValue` for an unknown element symbol or an out-of-range charge
/// or mass; `Inconsistent` for a declared valence below the bonded valence;
/// and `Chemistry` when the represented chemistry cannot be published.
pub fn read(text: &str, options: &MolfileReadOptions) -> Result<MolfileRead, FormatError> {
    crate::molfile::parse_molfile_document(text, *options)?.read(options.lenient)
}

/// Writes one CTAB from a molecule (zero coordinates) or a structure, with
/// the [`WriteReport`](kekule_core::diagnostics::WriteReport) of what it left
/// out under [`UnrepresentablePolicy::Omit`](kekule_core::diagnostics::UnrepresentablePolicy::Omit):
/// a structure's cell, a geometry's state, occupancies, B factors, and
/// properties ([`MolfileWriteOptions::cell`],
/// [`MolfileWriteOptions::geometry_metadata`],
/// [`MolfileWriteOptions::properties`]).
///
/// [`MolfileWriteVersion::Auto`](crate::molfile::MolfileWriteVersion::Auto) uses V2000 when it can represent the
/// chemistry and V3000 otherwise. V2000 rounds coordinates to four decimal
/// places in angstroms; V3000 preserves round-trip decimal text. Stereo is
/// projected against the coordinates emitted by the chosen version, so
/// specified stereo requires a structure.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// when the selected version cannot represent the chemistry, or
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// when the source is incomplete.
pub fn write<'a>(
    source: impl Into<MolfileSource<'a>>,
    options: MolfileWriteOptions,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    crate::molfile::write_molfile(source, options)
}

/// Writes the CTAB [`write()`] would return and returns its report. It
/// renders the whole CTAB first, since automatic version selection
/// learns whether V2000 can hold it only by rendering it, so nothing
/// reaches `writer` on failure.
///
/// # Errors
///
/// The errors of [`write()`]; a failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a>(
    writer: &mut impl std::io::Write,
    source: impl Into<MolfileSource<'a>>,
    options: MolfileWriteOptions,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    crate::molfile::write_molfile_to(writer, source, options)
}
