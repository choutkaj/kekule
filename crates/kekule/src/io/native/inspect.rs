//! Inspection of a native input's container: header, chunks, and checksum,
//! without decoding the object.
//!
//! Inspection reads what any version's container states, so it describes
//! files this Kekule does not read: a newer version, an unknown kind, an
//! unknown critical chunk. Damaged framing ends the walk; the inspection
//! keeps what came before it.

use std::fmt;
use std::io::{ErrorKind, Read};

use super::chunks::{self, Tag, KEND, KNOWN, MAX_BLOCK_BYTES};
use super::{
    NativeKind, NativeReadErrorKind, NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION, NATIVE_MAGIC,
    PRE_RELEASE_MAGIC,
};
use crate::crc32::Crc32;
use crate::diagnostics::{counted, Count, DiagnosticKind, Format, FormatError};

/// Bytes skipped per read of a block's payload.
const SKIP_BYTES: usize = 64 * 1024;

/// What a native input's container states, read without decoding its
/// object: the header's version and kind, every chunk tag with its count
/// and size, and how the input ends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NativeInspection {
    version: u32,
    kind_code: u8,
    chunks: Vec<NativeChunkSummary>,
    end: NativeInspectionEnd,
    bytes: u64,
}

impl NativeInspection {
    /// The format version the header states, which may be one this Kekule
    /// does not read.
    pub const fn version(&self) -> u32 {
        self.version
    }

    /// The object kind code the header states.
    pub const fn kind_code(&self) -> u8 {
        self.kind_code
    }

    /// The kind the header states, or `None` for a kind code this Kekule
    /// does not know or a version it does not read, whose codes may name
    /// other kinds. A structure or structure set with provenance shares the
    /// code of one without, so this is never
    /// [`NativeKind::SourcedStructure`] or
    /// [`NativeKind::SourcedStructureSet`]: only decoding tells them
    /// apart, since a structure set of no geometries states its provenance in
    /// a flag inside its `SSET` chunk.
    pub const fn kind(&self) -> Option<NativeKind> {
        if self.version < NATIVE_FORMAT_OLDEST || self.version > NATIVE_FORMAT_VERSION {
            return None;
        }
        NativeKind::from_code(self.kind_code)
    }

    /// One summary per chunk tag, in the order the tags first appear.
    pub fn chunks(&self) -> &[NativeChunkSummary] {
        &self.chunks
    }

    /// How the input ends.
    pub const fn end(&self) -> &NativeInspectionEnd {
        &self.end
    }

    /// The bytes walked: the whole object when its end was found, else the
    /// bytes before the damaged or cut item.
    pub const fn bytes(&self) -> u64 {
        self.bytes
    }

    /// Whether the input ends with its end marker and a matching checksum.
    pub const fn is_intact(&self) -> bool {
        matches!(self.end, NativeInspectionEnd::Intact { .. })
    }
}

impl fmt::Display for NativeInspection {
    /// Lines for people: the header, one line per chunk tag, and the end.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "Kekule native format version {}, ", self.version)?;
        match self.kind() {
            Some(kind) => write!(
                formatter,
                "{} (kind {})",
                kind.with_article(),
                self.kind_code
            )?,
            None => write!(formatter, "an unknown kind {}", self.kind_code)?,
        }
        writeln!(
            formatter,
            ", {}.",
            counted(to_usize(self.bytes), "byte", "bytes")
        )?;
        for chunk in &self.chunks {
            let class = match (chunk.is_critical(), chunk.is_known()) {
                (true, true) => "critical",
                (true, false) => "critical, unknown",
                (false, true) => "ancillary",
                (false, false) => "ancillary, unknown",
            };
            let chunks = if chunk.count == 1 { "chunk" } else { "chunks" };
            let bytes = if chunk.payload_bytes == 1 {
                "byte"
            } else {
                "bytes"
            };
            writeln!(
                formatter,
                "{}  {class:<18}  {:>11} {chunks:<6}  {:>15} {bytes}",
                chunk.name(),
                Count(to_usize(chunk.count)).to_string(),
                Count(to_usize(chunk.payload_bytes)).to_string(),
            )?;
        }
        match &self.end {
            NativeInspectionEnd::Intact { checksum } => {
                write!(formatter, "The checksum {checksum:08X} matches.")
            }
            NativeInspectionEnd::ChecksumMismatch { stored, computed } => write!(
                formatter,
                "The checksum {stored:08X} does not match the content, whose checksum is \
                 {computed:08X}."
            ),
            NativeInspectionEnd::Damaged { offset, message } => {
                write!(formatter, "At byte {}: {message}", Count(to_usize(*offset)))
            }
        }
    }
}

/// Every chunk of one tag in a native input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NativeChunkSummary {
    tag: Tag,
    count: u64,
    payload_bytes: u64,
    first_offset: u64,
}

impl NativeChunkSummary {
    /// The four-letter tag.
    pub const fn tag(&self) -> [u8; 4] {
        self.tag
    }

    /// The tag as text.
    pub fn name(&self) -> String {
        chunks::name(self.tag)
    }

    /// Whether the tag marks a critical chunk, one a reader must know.
    pub const fn is_critical(&self) -> bool {
        !chunks::is_ancillary(self.tag)
    }

    /// Whether this Kekule knows the tag.
    pub fn is_known(&self) -> bool {
        KNOWN.contains(&self.tag)
    }

    /// The number of chunks of this tag.
    pub const fn count(&self) -> u64 {
        self.count
    }

    /// The payload bytes of all chunks of this tag, without their framing.
    pub const fn payload_bytes(&self) -> u64 {
        self.payload_bytes
    }

    /// The byte offset of the first chunk of this tag.
    pub const fn first_offset(&self) -> u64 {
        self.first_offset
    }
}

/// How an inspected native input ends.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum NativeInspectionEnd {
    /// The end marker, with a checksum that matches the content.
    Intact {
        /// The stored checksum.
        checksum: u32,
    },
    /// The end marker, with a checksum that does not match the content.
    ChecksumMismatch {
        /// The checksum the input stores.
        stored: u32,
        /// The checksum of the content read.
        computed: u32,
    },
    /// The framing breaks before the end marker: the input ends early, a tag
    /// is not four ASCII letters, or a block is too long.
    Damaged {
        /// The byte offset of the damaged or cut item: a tag, a block
        /// length, a block's payload, or the checksum.
        offset: u64,
        /// What is wrong there, as a sentence.
        message: String,
    },
}

/// Why a read of input bytes stopped.
enum Stop {
    End,
    Failed(std::io::Error),
}

struct Walker<'r, R: Read> {
    source: &'r mut R,
    offset: u64,
    crc: Crc32,
    buffer: Vec<u8>,
}

impl<R: Read> Walker<'_, R> {
    fn fill(&mut self, buffer: &mut [u8]) -> Result<(), Stop> {
        self.source.read_exact(buffer).map_err(|error| {
            if error.kind() == ErrorKind::UnexpectedEof {
                Stop::End
            } else {
                Stop::Failed(error)
            }
        })?;
        self.crc.update(buffer);
        self.offset += buffer.len() as u64;
        Ok(())
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N], Stop> {
        let mut bytes = [0; N];
        self.fill(&mut bytes)?;
        Ok(bytes)
    }

    fn skip(&mut self, count: usize) -> Result<(), Stop> {
        let mut buffer = std::mem::take(&mut self.buffer);
        let mut remaining = count;
        let result = loop {
            if remaining == 0 {
                break Ok(());
            }
            let len = remaining.min(SKIP_BYTES);
            buffer.resize(len, 0);
            if let Err(stop) = self.fill(&mut buffer) {
                break Err(stop);
            }
            remaining -= len;
        };
        self.buffer = buffer;
        result
    }
}

pub(crate) fn inspect_native(reader: &mut impl Read) -> Result<NativeInspection, FormatError> {
    let mut walker = Walker {
        source: reader,
        offset: 0,
        crc: Crc32::new(),
        buffer: Vec::new(),
    };
    let header_error = |stop: Stop, offset: u64| match stop {
        Stop::End => FormatError::parse(
            Format::Native,
            DiagnosticKind::Syntax,
            "The input ends early.",
        )
        .at_byte(offset),
        Stop::Failed(error) => failed(error, offset),
    };
    let magic = walker.array::<8>().map_err(|stop| header_error(stop, 0))?;
    if magic == PRE_RELEASE_MAGIC {
        return Err(FormatError::parse(
            Format::Native,
            DiagnosticKind::Unsupported,
            "The input is in an early pre-release Kekule format that is no longer read.",
        )
        .at_byte(0)
        .with_format_detail(NativeReadErrorKind::PreRelease));
    }
    if magic != NATIVE_MAGIC {
        return Err(FormatError::parse(
            Format::Native,
            DiagnosticKind::Syntax,
            "The input does not start with the native format's magic bytes.",
        )
        .at_byte(0)
        .with_format_detail(NativeReadErrorKind::Magic));
    }
    let version = u32::from_le_bytes(walker.array().map_err(|stop| header_error(stop, 8))?);
    let [kind_code] = walker.array().map_err(|stop| header_error(stop, 12))?;
    let mut chunks: Vec<NativeChunkSummary> = Vec::new();
    let end = match walk(&mut walker, &mut chunks) {
        Ok(end) => end,
        Err((Stop::Failed(error), offset)) => return Err(failed(error, offset)),
        Err((Stop::End, offset)) => NativeInspectionEnd::Damaged {
            offset,
            message: "The input ends before its end marker.".into(),
        },
    };
    let bytes = match &end {
        NativeInspectionEnd::Damaged { offset, .. } => *offset,
        _ => walker.offset,
    };
    Ok(NativeInspection {
        version,
        kind_code,
        chunks,
        end,
        bytes,
    })
}

/// Walks the chunks after the header up to the end marker and the checksum.
/// A stop carries the offset of what was being read.
fn walk<R: Read>(
    walker: &mut Walker<'_, R>,
    chunks: &mut Vec<NativeChunkSummary>,
) -> Result<NativeInspectionEnd, (Stop, u64)> {
    loop {
        let start = walker.offset;
        let tag: Tag = walker.array().map_err(|stop| (stop, start))?;
        if tag == KEND {
            let computed = walker.crc.finish();
            let at = walker.offset;
            let stored = u32::from_le_bytes(walker.array().map_err(|stop| (stop, at))?);
            return Ok(if stored == computed {
                NativeInspectionEnd::Intact { checksum: stored }
            } else {
                NativeInspectionEnd::ChecksumMismatch { stored, computed }
            });
        }
        if !tag.iter().all(u8::is_ascii_alphabetic) {
            return Ok(NativeInspectionEnd::Damaged {
                offset: start,
                message: "A chunk tag is not four ASCII letters.".into(),
            });
        }
        let index = match chunks.iter().position(|chunk| chunk.tag == tag) {
            Some(index) => index,
            None => {
                chunks.push(NativeChunkSummary {
                    tag,
                    count: 0,
                    payload_bytes: 0,
                    first_offset: start,
                });
                chunks.len() - 1
            }
        };
        chunks[index].count += 1;
        loop {
            let at = walker.offset;
            let length = u32::from_le_bytes(walker.array().map_err(|stop| (stop, at))?);
            if length == 0 {
                break;
            }
            if length > MAX_BLOCK_BYTES {
                return Ok(NativeInspectionEnd::Damaged {
                    offset: at,
                    message: format!(
                        "A block of the \"{}\" chunk is {} bytes long, more than 2,147,483,648.",
                        chunks::name(tag),
                        Count(length as usize)
                    ),
                });
            }
            let skipped = walker.offset;
            walker
                .skip(length as usize)
                .map_err(|stop| (stop, skipped))?;
            chunks[index].payload_bytes += u64::from(length);
        }
    }
}

fn failed(error: std::io::Error, offset: u64) -> FormatError {
    FormatError::parse(Format::Native, DiagnosticKind::Io, "")
        .at_byte(offset)
        .with_source(error)
}

fn to_usize(value: u64) -> usize {
    usize::try_from(value).unwrap_or(usize::MAX)
}
