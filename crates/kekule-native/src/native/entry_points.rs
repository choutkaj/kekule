//! The public native-format entry points that `crate::native` re-exports.

use crate::native::{
    NativeInspection, NativeObject, NativeReadOptions, NativeSource, NativeWriteOptions,
};
use kekule_core::diagnostics::{FormatError, WriteReport};

/// Encodes one object into a new byte vector, with its report.
///
/// Uses the default options; [`write_with()`] takes others.
///
/// The format holds everything its objects hold, so the report is always
/// empty; it is returned so that every writer answers what it left out.
///
/// # Errors
///
/// As [`write_to`], except that a vector never fails as a sink.
pub fn write<'a>(
    source: impl Into<NativeSource<'a>>,
) -> Result<(Vec<u8>, WriteReport), FormatError> {
    write_with(source, &Default::default())
}

/// [`write()`] under `options`.
///
/// # Errors
///
/// As [`write()`].
pub fn write_with<'a>(
    source: impl Into<NativeSource<'a>>,
    options: &NativeWriteOptions,
) -> Result<(Vec<u8>, WriteReport), FormatError> {
    let options = *options;
    Ok((
        crate::native::write_native(source, options)?,
        WriteReport::empty(),
    ))
}

/// Encodes one object into `writer`, staging output through a buffer of
/// at most 128 KiB, plus the entry being written for a stereo element,
/// issue, alternate-location decision, polymer entity, or assembly, rather
/// than holding the whole encoding. Returns the report [`write()`] returns.
///
/// Uses the default options; [`write_to_with()`] takes others.
///
/// # Errors
///
/// A [`FormatError`] of kind
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io) when
/// `writer` fails, or
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// when a list or string is too long for its 32-bit length field.
pub fn write_to<'a>(
    writer: impl std::io::Write,
    source: impl Into<NativeSource<'a>>,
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
    source: impl Into<NativeSource<'a>>,
    options: &NativeWriteOptions,
) -> Result<WriteReport, FormatError> {
    let options = *options;
    crate::native::write_native_to(&mut writer, source, options)?;
    Ok(WriteReport::empty())
}

/// Decodes one object from `reader`, reading exactly its bytes, so
/// further objects may follow in the same stream.
///
/// Uses the default options; [`read_with()`] takes others.
///
/// # Errors
///
/// A [`FormatError`] of format
/// [`Format::Native`](kekule_core::diagnostics::Format::Native) with a
/// [`byte_offset`](FormatError::byte_offset):
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for truncated or damaged framing or wrong magic bytes,
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// for what only a newer Kekule wrote: a format version above
/// [`NATIVE_FORMAT_VERSION`](crate::native::NATIVE_FORMAT_VERSION)
/// ([`NativeReadErrorKind::Version`](super::NativeReadErrorKind::Version)),
/// which also names a version below
/// [`NATIVE_FORMAT_OLDEST`](crate::native::NATIVE_FORMAT_OLDEST),
/// an unknown critical chunk
/// ([`NativeReadErrorKind::Chunk`](super::NativeReadErrorKind::Chunk)),
/// or an unknown object kind, and for the pre-release format
/// ([`NativeReadErrorKind::PreRelease`](super::NativeReadErrorKind::PreRelease)),
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when a bound of the options is zero or exceeded, and `InvalidValue`, `InvalidReference`,
/// `Inconsistent`, or `Chemistry` when stored values do not reconstruct
/// a valid owner or the checksum does not match. The decoded topology has
/// no perception: the format stores none.
pub fn read(reader: impl std::io::Read) -> Result<NativeObject, FormatError> {
    read_with(reader, &Default::default())
}

/// [`read()`] under `options`.
///
/// # Errors
///
/// As [`read()`].
pub fn read_with(
    mut reader: impl std::io::Read,
    options: &NativeReadOptions,
) -> Result<NativeObject, FormatError> {
    let options = *options;
    crate::native::read_native(&mut reader, options)
}

/// Lists what `reader`'s container states without decoding its object: the
/// header's version and kind, every chunk tag with its count and payload
/// size, and whether the end marker and checksum follow. It reads exactly
/// one object's bytes, or up to damaged framing.
///
/// It describes inputs [`read`] refuses: a newer version, an unknown kind,
/// an unknown critical chunk, or a checksum that does not match. Damaged
/// framing is [`NativeInspectionEnd::Damaged`](crate::native::NativeInspectionEnd::Damaged),
/// with the chunks before it. It keeps one summary per distinct tag and
/// applies no read limits.
///
/// # Errors
///
/// A [`FormatError`] of format
/// [`Format::Native`](kekule_core::diagnostics::Format::Native):
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// when the input ends inside its header or does not start with the magic
/// bytes ([`NativeReadErrorKind::Magic`](super::NativeReadErrorKind::Magic)),
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// for the pre-release format
/// ([`NativeReadErrorKind::PreRelease`](super::NativeReadErrorKind::PreRelease)),
/// and [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io) when
/// `reader` fails.
pub fn inspect(mut reader: impl std::io::Read) -> Result<NativeInspection, FormatError> {
    crate::native::inspect_native(&mut reader)
}
