//! The public native-format entry points that `crate::native` re-exports.

use crate::native::{
    NativeInspection, NativeObject, NativeObjects, NativeReadOptions, NativeSource,
};
use kekule_core::diagnostics::FormatError;

/// Encodes one object into a new byte vector.
///
/// The format holds everything its objects hold, so writing takes no options
/// and has no omissions to report.
///
/// # Errors
///
/// As [`write_to`], except that a vector never fails as a sink.
pub fn write<'a>(source: impl Into<NativeSource<'a>>) -> Result<Vec<u8>, FormatError> {
    crate::native::write_native(source)
}

/// Encodes one object into `writer`, staging output through a buffer of
/// at most 128 KiB, plus the entry being written for a stereo element,
/// polymer entity, or assembly, rather than holding the whole encoding.
///
/// Objects written one after another to the same stream read back through
/// [`objects`].
///
/// # Errors
///
/// A [`FormatError`] of kind
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io) when
/// `writer` fails,
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// when a list or string is too long for its 32-bit length field, or
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// when provenance does not fit its structure or set.
pub fn write_to<'a>(
    mut writer: impl std::io::Write,
    source: impl Into<NativeSource<'a>>,
) -> Result<(), FormatError> {
    crate::native::write_native_to(&mut writer, source)
}

/// Decodes one object from `reader`, reading exactly its bytes, so
/// further objects may follow in the same stream; [`objects`] reads them all.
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

/// Decodes the objects that follow each other in `reader`, as [`write_to`]
/// writes them one after another, each as [`read`] reads it.
///
/// Uses the default options; [`objects_with()`] takes others.
///
/// The stream ends where an object would start; input that ends inside an
/// object is an error. The first error ends the iteration, since what follows
/// it cannot be located. Errors give their byte offset in the whole stream.
/// The objects may be of different kinds.
///
/// ```
/// use kekule::{native, smiles};
///
/// let mut stream = Vec::new();
/// for text in ["CCO", "c1ccccc1"] {
///     native::write_to(&mut stream, &smiles::read(text)?)?;
/// }
/// let topologies = native::objects(stream.as_slice())
///     .map(|object| object?.into_topology())
///     .collect::<Result<Vec<_>, _>>()?;
/// assert_eq!(topologies[1].atom_count(), 6);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn objects<R: std::io::Read>(reader: R) -> NativeObjects<R> {
    objects_with(reader, &Default::default())
}

/// [`objects()`] under `options`, whose limits hold for each object.
///
/// A limit of zero fails as the only item, before anything is read.
pub fn objects_with<R: std::io::Read>(reader: R, options: &NativeReadOptions) -> NativeObjects<R> {
    NativeObjects::new(reader, *options)
}

/// Lists what `reader`'s container states without decoding its object: the
/// header's version and kind, the Kekule version that wrote it, every chunk
/// tag with its count and payload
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
