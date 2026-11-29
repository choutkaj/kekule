//! The public native-format entry points that `crate::native` re-exports.

use crate::diagnostics::FormatError;
use crate::io::{
    NativeInspection, NativeObject, NativeReadOptions, NativeSource, NativeWriteOptions,
};

/// Encodes one object into a new byte vector.
///
/// # Errors
///
/// As [`write_to`], except that a vector never fails as a sink.
pub fn write<'a>(
    source: impl Into<NativeSource<'a>>,
    options: NativeWriteOptions,
) -> Result<Vec<u8>, FormatError> {
    crate::io::write_native(source, options)
}

/// Encodes one object into `writer`, staging output through a buffer of
/// at most 128 KiB, plus the entry being written for a stereo element,
/// issue, alternate-location decision, polymer entity, or assembly, rather
/// than holding the whole encoding.
///
/// # Errors
///
/// A [`FormatError`] of kind
/// [`DiagnosticKind::Io`](crate::diagnostics::DiagnosticKind::Io) when
/// `writer` fails, or
/// [`DiagnosticKind::Unsupported`](crate::diagnostics::DiagnosticKind::Unsupported)
/// when a list or string is too long for its 32-bit length field, or an
/// unrecognized issue holds fields that decode as its kind.
pub fn write_to<'a>(
    writer: &mut impl std::io::Write,
    source: impl Into<NativeSource<'a>>,
    options: NativeWriteOptions,
) -> Result<(), FormatError> {
    crate::io::write_native_to(writer, source, options)
}

/// Decodes one object from `reader`, reading exactly its bytes, so
/// further objects may follow in the same stream.
///
/// # Errors
///
/// A [`FormatError`] of format
/// [`Format::Native`](crate::diagnostics::Format::Native) with a
/// [`byte_offset`](FormatError::byte_offset):
/// [`DiagnosticKind::Syntax`](crate::diagnostics::DiagnosticKind::Syntax)
/// for truncated or damaged framing or wrong magic bytes,
/// [`DiagnosticKind::Unsupported`](crate::diagnostics::DiagnosticKind::Unsupported)
/// for what only a newer Kekule wrote: a format version above
/// [`NATIVE_FORMAT_VERSION`](crate::native::NATIVE_FORMAT_VERSION)
/// ([`FormatErrorDetail::NativeVersion`](crate::diagnostics::FormatErrorDetail::NativeVersion)),
/// an unknown critical chunk
/// ([`FormatErrorDetail::NativeChunk`](crate::diagnostics::FormatErrorDetail::NativeChunk)),
/// or an unknown object kind, and for the pre-release format
/// ([`FormatErrorDetail::NativePreRelease`](crate::diagnostics::FormatErrorDetail::NativePreRelease)),
/// [`DiagnosticKind::Limit`](crate::diagnostics::DiagnosticKind::Limit)
/// when `options` is exceeded, and `InvalidValue`, `InvalidReference`,
/// `Inconsistent`, or `Chemistry` when stored values do not reconstruct
/// a valid owner or the checksum does not match. Stored perception that does
/// not fit the decoded molecule is discarded, never failing the read.
pub fn read(
    mut reader: impl std::io::Read,
    options: NativeReadOptions,
) -> Result<NativeObject, FormatError> {
    crate::io::read_native(&mut reader, options)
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
/// [`Format::Native`](crate::diagnostics::Format::Native):
/// [`DiagnosticKind::Syntax`](crate::diagnostics::DiagnosticKind::Syntax)
/// when the input ends inside its header or does not start with the magic
/// bytes ([`FormatErrorDetail::NativeMagic`](crate::diagnostics::FormatErrorDetail::NativeMagic)),
/// [`DiagnosticKind::Unsupported`](crate::diagnostics::DiagnosticKind::Unsupported)
/// for the pre-release format
/// ([`FormatErrorDetail::NativePreRelease`](crate::diagnostics::FormatErrorDetail::NativePreRelease)),
/// and [`DiagnosticKind::Io`](crate::diagnostics::DiagnosticKind::Io) when
/// `reader` fails.
pub fn inspect(mut reader: impl std::io::Read) -> Result<NativeInspection, FormatError> {
    crate::io::inspect_native(&mut reader)
}
