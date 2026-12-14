//! Native decoder: one object from a `Read` source.
//!
//! The input is untrusted. Every count is checked against the read options
//! before storage is reserved, storage grows only as bytes arrive, and
//! molecules and topologies are rebuilt through the restore path
//! ([`super::restore`]), so a malformed input yields a [`FormatError`], never
//! a panic.
//!
//! The decoder reads the container's chunks in their one fixed order. It
//! skips unknown ancillary chunks wherever they stand, the trailing bytes of
//! known chunks and entries, and, when they fail their checks, perception
//! chunks.

use std::io::{ErrorKind, Read};
use std::num::{NonZeroU16, NonZeroU32};
use std::sync::Arc;

use super::chunks::{
    self, Tag, CLST, GEOM, GEXT, KEND, KNOWN, MAX_BLOCK_BYTES, MOLE, PARO, PCIP, PCNJ, PRES, PRNG,
    PVAL, REPT, SSET, TOPO, WGHT,
};
use super::crc::Crc32;
use super::encode::{ABSENT_STRING, BASE_DIMENSIONS};
use super::restore::{self, DefinitionParts, MoleculeParts, RestoredMolecule, TopologyParts};
use super::{
    NativeKind, NativeObject, NativeReadOptions, StructureSetDescription, NATIVE_FORMAT_OLDEST,
    NATIVE_FORMAT_VERSION, NATIVE_MAGIC, PRE_RELEASE_MAGIC,
};
use crate::clustering::Clustering;
use crate::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, LimitExceeded, Resource,
};
use crate::fixed_u32_id::FixedId;
use crate::io::{StructureInterpretIssue, StructureInterpretation, StructureSetInterpretation};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::molecule::{
    AlleneStereo, Atom, AtomId, AtomRadical, AxisOrientation, AxisStereo, Bond, BondId, BondOrder,
    DoubleBondOrientation, DoubleBondStereo, Element, ImplicitHydrogens, Molecule,
    PerceptionSection, StereoCarrier, StereoDescriptor, StereoElementId, StereoElementKind,
    StereoGroup, StereoGroupKind, TetrahedralOrientation, TetrahedralStereo,
};
use crate::perception::{
    aromaticity::AromaticityModel,
    conjugation::ConjugationModel,
    resonance::{ResonanceGroup, ResonanceModel},
    rings::{Ring, RingBasisModel, RingBasisState, RingMembership, RingSet},
    valence::{ValenceModel, ValenceValidation},
    Perception,
};
use crate::properties::{
    GeometryProperties, MoleculeProperties, OwnerProperties, Period, PropertyColumn, PropertyKey,
    PropertyTable, PropertyValue, RawPropertyTable, TopologyProperties,
};
use crate::statistics::{WeightSource, Weights};
use crate::structure::{
    Forces, Geometry, Order, Positions, Sampling, Structure, StructureSet, ThermodynamicState,
    TimeAxis, Velocities,
};
use crate::topology::{
    AtomSiteId, AtomSiteMetadata, InstanceAtomId, MoleculeClass, MoleculeDefinitionId,
    MoleculeInstanceId, RawAtomSites, RawChain, RawResidues, ResidueClass, ResidueId,
    ResidueLabels, Topology,
};
use crate::units::{
    unit_with_symbol, Dimension, Quantity, Unit, CANONICAL_FORCE_UNIT, CANONICAL_LENGTH_UNIT,
    CANONICAL_PRESSURE_UNIT, CANONICAL_TEMPERATURE_UNIT, CANONICAL_TIME_UNIT,
    CANONICAL_VELOCITY_UNIT, SQUARE_NANOMETER,
};

mod report;
mod rows;

use rows::{distinct_rows, StringColumn};

/// Bytes read per piece of a large array; a multiple of every record size
/// read in pieces: 24, 8, 4, 2, and 1.
const CHUNK_BYTES: usize = 24 * 2730;

type Result<T> = std::result::Result<T, FormatError>;

pub(crate) fn read_native(
    reader: &mut impl Read,
    options: NativeReadOptions,
) -> Result<NativeObject> {
    let mut decoder = Decoder::new(reader, options);
    let kind = decoder.header()?;
    let object = match kind {
        NativeKind::Molecule => NativeObject::Molecule(Box::new(decoder.molecule()?)),
        NativeKind::Topology => NativeObject::Topology(decoder.topology()?),
        NativeKind::Structure => {
            let structure = decoder.structure()?;
            if decoder.peek()? == REPT {
                let report = decoder.chunk(REPT, Decoder::report)?;
                NativeObject::StructureInterpretation(Box::new(StructureInterpretation {
                    structure,
                    report,
                }))
            } else {
                NativeObject::Structure(structure)
            }
        }
        NativeKind::StructureSet => decoder.structure_set()?,
        NativeKind::Weights => {
            NativeObject::Weights(Box::new(decoder.chunk(WGHT, Decoder::weights)?))
        }
        NativeKind::Clustering => {
            NativeObject::Clustering(Box::new(decoder.chunk(CLST, Decoder::clustering)?))
        }
        NativeKind::StructureInterpretation | NativeKind::StructureSetInterpretation => {
            unreachable!("header codes name kinds without reports")
        }
    };
    decoder.end()?;
    Ok(object)
}

struct Decoder<'r, R: Read> {
    source: &'r mut R,
    offset: u64,
    crc: Crc32,
    options: NativeReadOptions,
    scratch: Vec<u8>,
    /// The open chunk's tag; reads take its payload.
    chunk: Option<Tag>,
    /// Payload bytes left in the open chunk's current block.
    block_left: usize,
    /// Whether the open chunk's terminator has been read.
    chunk_ended: bool,
    /// Payload bytes left in the open entry.
    entry_left: Option<usize>,
    /// The next chunk's tag, read ahead.
    peeked: Option<Tag>,
    /// Whether the input ended, failed, reached its byte limit, or lost its
    /// framing. Such a failure ends the read even inside an ancillary chunk.
    source_failed: bool,
}

/// The issue of kind `kind` that `fields` hold, if the kind is known and the
/// fields decode as it. Fields left over are ignored, as an entry's are. The
/// fields' length bounds them, so they decode without other limits.
pub(super) fn known_issue(kind: u16, fields: &[u8]) -> Option<StructureInterpretIssue> {
    if kind > report::LAST_ISSUE_KIND {
        return None;
    }
    let unbounded = NativeReadOptions::default()
        .with_max_atoms(usize::MAX)
        .and_then(|options| options.with_max_bonds(usize::MAX))
        .and_then(|options| options.with_max_items(usize::MAX))
        .and_then(|options| options.with_max_string_bytes(usize::MAX))
        .expect("the limits are positive");
    let mut source = fields;
    let mut decoder = Decoder::new(&mut source, unbounded);
    decoder.entry_left = Some(fields.len());
    decoder.issue_fields(kind).ok()
}

impl<'r, R: Read> Decoder<'r, R> {
    fn new(source: &'r mut R, options: NativeReadOptions) -> Self {
        Self {
            source,
            offset: 0,
            crc: Crc32::new(),
            options,
            scratch: Vec::new(),
            chunk: None,
            block_left: 0,
            chunk_ended: false,
            entry_left: None,
            peeked: None,
            source_failed: false,
        }
    }
}

impl<R: Read> Decoder<'_, R> {
    // Errors.

    fn error(&self, kind: DiagnosticKind, message: impl Into<String>) -> FormatError {
        FormatError::parse(Format::Native, kind, message).at_byte(self.offset)
    }

    fn rejected(&self, kind: DiagnosticKind, message: impl Into<String>) -> FormatError {
        FormatError::interpret(Format::Native, kind, message).at_byte(self.offset)
    }

    fn invalid(&self, message: impl Into<String>) -> FormatError {
        self.error(DiagnosticKind::InvalidValue, message)
    }

    fn limit(&self, resource: Resource, limit: usize, observed: usize) -> FormatError {
        let limit = LimitExceeded::new(resource, limit, observed);
        self.error(
            DiagnosticKind::Limit,
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit)
    }

    /// Whether `error` must end the read even inside an ancillary chunk: a
    /// failure of the input or a limit.
    fn is_fatal(&self, error: &FormatError) -> bool {
        self.source_failed || error.kind() == DiagnosticKind::Limit
    }

    // Input.

    /// Reads `buffer.len()` input bytes, as they stand, into the checksum.
    fn raw_fill(&mut self, buffer: &mut [u8]) -> Result<()> {
        let end = usize::try_from(self.offset)
            .ok()
            .and_then(|offset| offset.checked_add(buffer.len()));
        let max = self.options.max_input_bytes();
        if end.is_none_or(|end| end > max) {
            self.source_failed = true;
            return Err(self.limit(Resource::InputBytes, max, end.unwrap_or(usize::MAX)));
        }
        if let Err(error) = self.source.read_exact(buffer) {
            self.source_failed = true;
            return Err(if error.kind() == ErrorKind::UnexpectedEof {
                self.error(DiagnosticKind::Syntax, "The input ends early.")
            } else {
                self.error(DiagnosticKind::Io, "").with_source(error)
            });
        }
        self.crc.update(buffer);
        self.offset += buffer.len() as u64;
        Ok(())
    }

    fn raw_array<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut bytes = [0; N];
        self.raw_fill(&mut bytes)?;
        Ok(bytes)
    }

    /// Reads `count` input bytes and drops them.
    fn raw_skip(&mut self, count: usize) -> Result<()> {
        let mut remaining = count;
        let mut buffer = std::mem::take(&mut self.scratch);
        while remaining > 0 {
            let len = remaining.min(CHUNK_BYTES);
            buffer.resize(len, 0);
            self.raw_fill(&mut buffer)?;
            remaining -= len;
        }
        self.scratch = buffer;
        Ok(())
    }

    /// Reads `buffer.len()` bytes of the open entry, or of the open chunk's
    /// payload across its blocks.
    fn fill(&mut self, buffer: &mut [u8]) -> Result<()> {
        if let Some(left) = self.entry_left {
            if buffer.len() > left {
                return Err(self.error(DiagnosticKind::Syntax, "An entry ends before its fields."));
            }
            self.entry_left = Some(left - buffer.len());
        }
        if self.chunk.is_none() {
            return self.raw_fill(buffer);
        }
        let mut filled = 0;
        while filled < buffer.len() {
            if self.block_left == 0 {
                self.next_block()?;
            }
            let len = self.block_left.min(buffer.len() - filled);
            self.raw_fill(&mut buffer[filled..filled + len])?;
            self.block_left -= len;
            filled += len;
        }
        Ok(())
    }

    /// Reads the open chunk's next block length. A chunk that ends here ends
    /// before its fields.
    fn next_block(&mut self) -> Result<()> {
        if !self.chunk_ended && self.block_length()? {
            return Ok(());
        }
        let tag = self.chunk.map(chunks::name).unwrap_or_default();
        Err(self.error(
            DiagnosticKind::Syntax,
            format!("The \"{tag}\" chunk ends before its fields."),
        ))
    }

    /// Reads one block length: `false` for the chunk's terminator.
    fn block_length(&mut self) -> Result<bool> {
        let length = u32::from_le_bytes(self.raw_array()?);
        if length == 0 {
            self.chunk_ended = true;
            return Ok(false);
        }
        if length > MAX_BLOCK_BYTES {
            // The chunk's end can no longer be found.
            self.source_failed = true;
            return Err(self.error(
                DiagnosticKind::Syntax,
                format!("A block is {length} bytes long, more than 2,147,483,648."),
            ));
        }
        self.block_left = length as usize;
        Ok(true)
    }

    // Chunks.

    /// The next chunk's tag, without opening it. Unknown ancillary chunks
    /// are skipped; an unknown critical chunk is refused.
    fn peek(&mut self) -> Result<Tag> {
        if let Some(tag) = self.peeked {
            return Ok(tag);
        }
        loop {
            let tag: Tag = self.raw_array()?;
            if !tag.iter().all(u8::is_ascii_alphabetic) {
                return Err(self.error(
                    DiagnosticKind::Syntax,
                    "A chunk tag is not four ASCII letters.",
                ));
            }
            if tag == KEND || KNOWN.contains(&tag) {
                self.peeked = Some(tag);
                return Ok(tag);
            }
            if !chunks::is_ancillary(tag) {
                return Err(self
                    .error(
                        DiagnosticKind::Unsupported,
                        format!(
                            "The input holds a \"{}\" chunk written by a newer Kekule. Update \
                             Kekule to read it.",
                            chunks::name(tag)
                        ),
                    )
                    .with_detail(FormatErrorDetail::NativeChunk { tag }));
            }
            self.chunk = Some(tag);
            self.end_chunk()?;
        }
    }

    /// The error for `found` where a chunk of `expected` must stand.
    fn out_of_place(&self, found: Tag, expected: &str) -> FormatError {
        let message = if found == KEND {
            format!("The input ends where a {expected} chunk must stand.")
        } else {
            format!(
                "The input holds a \"{}\" chunk where a {expected} chunk must stand.",
                chunks::name(found)
            )
        };
        self.error(DiagnosticKind::Syntax, message)
    }

    /// Opens the next chunk, which must be `tag`.
    fn open(&mut self, tag: Tag) -> Result<()> {
        let found = self.peek()?;
        if found != tag {
            return Err(self.out_of_place(found, &format!("\"{}\"", chunks::name(tag))));
        }
        self.peeked = None;
        self.chunk = Some(tag);
        self.block_left = 0;
        self.chunk_ended = false;
        Ok(())
    }

    /// Skips the rest of the open chunk and closes it.
    fn end_chunk(&mut self) -> Result<()> {
        self.entry_left = None;
        loop {
            if self.block_left > 0 {
                let left = std::mem::take(&mut self.block_left);
                self.raw_skip(left)?;
            }
            if self.chunk_ended || !self.block_length()? {
                break;
            }
        }
        self.chunk = None;
        self.chunk_ended = false;
        Ok(())
    }

    /// Reads the chunk `tag` with `read`, then skips what it leaves.
    fn chunk<T>(&mut self, tag: Tag, read: impl FnOnce(&mut Self) -> Result<T>) -> Result<T> {
        self.open(tag)?;
        let value = read(self)?;
        self.end_chunk()?;
        Ok(value)
    }

    /// Reads one entry with `read`, then skips what it leaves.
    fn entry<T>(&mut self, read: impl FnOnce(&mut Self) -> Result<T>) -> Result<T> {
        let length = self.u32()? as usize;
        // An entry inside an entry is part of the outer one.
        let outer = match self.entry_left {
            Some(left) if length > left => {
                return Err(self.error(DiagnosticKind::Syntax, "An entry ends before its fields."))
            }
            Some(left) => Some(left - length),
            None => None,
        };
        self.entry_left = Some(length);
        let value = read(self);
        let left = self.entry_left.take().unwrap_or(0);
        let value = value.and_then(|value| self.skip(left).map(|()| value));
        self.entry_left = outer;
        value
    }

    /// Whether the open entry, or the open chunk outside an entry, has
    /// payload left: a trailing field the writer may have left out.
    fn more(&mut self) -> Result<bool> {
        if let Some(left) = self.entry_left {
            return Ok(left > 0);
        }
        if self.block_left > 0 {
            return Ok(true);
        }
        if self.chunk_ended {
            return Ok(false);
        }
        self.block_length()
    }

    /// Reads `count` payload bytes and drops them.
    fn skip(&mut self, count: usize) -> Result<()> {
        self.chunks(count, |_| Ok(()))
    }

    // Primitive reads.

    fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut bytes = [0; N];
        self.fill(&mut bytes)?;
        Ok(bytes)
    }

    fn u8(&mut self) -> Result<u8> {
        Ok(self.array::<1>()?[0])
    }

    fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.array()?))
    }

    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.array()?))
    }

    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.array()?))
    }

    fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.array()?))
    }

    fn i64(&mut self) -> Result<i64> {
        Ok(i64::from_le_bytes(self.array()?))
    }

    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_bits(u64::from_le_bytes(self.array()?)))
    }

    fn bool(&mut self) -> Result<bool> {
        match self.u8()? {
            0 => Ok(false),
            1 => Ok(true),
            other => Err(self.invalid(format!("The boolean byte is {other}, not 0 or 1."))),
        }
    }

    fn tag(&mut self, what: &str) -> Result<bool> {
        match self.u8()? {
            0 => Ok(false),
            1 => Ok(true),
            other => Err(self.invalid(format!("The {what} tag is {other}, not 0 or 1."))),
        }
    }

    /// A count checked against `limit` before anything is reserved for it.
    fn count(&mut self, limit: usize, resource: Resource) -> Result<usize> {
        let count = self.u32()? as usize;
        if count > limit {
            return Err(self.limit(resource, limit, count));
        }
        Ok(count)
    }

    /// A count of a perception section, at most `limit`, the size of the
    /// molecule it describes. A larger count makes the section invalid.
    fn section_count(&mut self, limit: usize, what: &str) -> Result<usize> {
        let count = self.u32()? as usize;
        if count > limit {
            return Err(self.invalid(format!(
                "The section lists {count} {what}, more than the molecule's {limit}."
            )));
        }
        Ok(count)
    }

    /// A counted list of IDs of a perception section, at most `limit`.
    fn section_ids(&mut self, limit: usize, what: &str) -> Result<Vec<u32>> {
        let count = self.section_count(limit, what)?;
        self.u32_array(count)
    }

    /// `count` ID lists of a perception section, each at most `limit` long.
    /// The total is bounded only by the input, which holds every ID, so a
    /// list too long fails the section, not the read.
    fn section_lists<T>(
        &mut self,
        count: usize,
        limit: usize,
        what: &str,
        id: impl Fn(u32) -> T,
    ) -> Result<Vec<Vec<T>>> {
        let lengths = self.u32_array(count)?;
        if let Some(&length) = lengths.iter().find(|&&length| length as usize > limit) {
            return Err(self.invalid(format!(
                "The section lists {length} {what} in one entry, more than the molecule's {limit}."
            )));
        }
        let total = lengths.iter().map(|&length| length as usize).sum();
        let mut ids = self.u32_array(total)?.into_iter();
        Ok(lengths
            .into_iter()
            .map(|length| ids.by_ref().take(length as usize).map(&id).collect())
            .collect())
    }

    fn string_bytes(&mut self, len: usize) -> Result<String> {
        let max = self.options.max_string_bytes();
        if len > max {
            return Err(self.limit(Resource::ValueBytes, max, len));
        }
        // Read in pieces, so a stated length larger than the input reserves
        // no more than the input holds.
        let mut bytes = Vec::with_capacity(len.min(CHUNK_BYTES));
        self.chunks(len, |chunk| {
            bytes.extend_from_slice(chunk);
            Ok(())
        })?;
        String::from_utf8(bytes).map_err(|_| self.invalid("A string is not valid UTF-8."))
    }

    fn str(&mut self) -> Result<String> {
        let len = self.u32()?;
        if len == ABSENT_STRING {
            return Err(self.invalid("A required string is absent."));
        }
        self.string_bytes(len as usize)
    }

    fn opt_str(&mut self) -> Result<Option<String>> {
        match self.u32()? {
            ABSENT_STRING => Ok(None),
            len => self.string_bytes(len as usize).map(Some),
        }
    }

    fn opt_f64(&mut self) -> Result<Option<f64>> {
        Ok(if self.tag("optional value")? {
            Some(self.f64()?)
        } else {
            None
        })
    }

    /// Reads `bytes` payload bytes in bounded pieces, passing each to
    /// `visit`.
    fn chunks(
        &mut self,
        bytes: usize,
        mut visit: impl FnMut(&[u8]) -> std::result::Result<(), String>,
    ) -> Result<()> {
        let mut remaining = bytes;
        let mut buffer = std::mem::take(&mut self.scratch);
        while remaining > 0 {
            let len = remaining.min(CHUNK_BYTES);
            buffer.resize(len, 0);
            self.fill(&mut buffer)?;
            visit(&buffer).map_err(|message| self.invalid(message))?;
            remaining -= len;
        }
        self.scratch = buffer;
        Ok(())
    }

    /// `count` values of `N` bytes, read in bounded pieces.
    fn fixed<const N: usize, T>(
        &mut self,
        count: usize,
        value: impl Fn([u8; N]) -> T,
    ) -> Result<Vec<T>> {
        // Each piece holds whole values.
        const { assert!(CHUNK_BYTES.is_multiple_of(N)) };
        let mut values = Vec::with_capacity(count.min(CHUNK_BYTES / N));
        self.chunks(count.saturating_mul(N), |bytes| {
            values.extend(bytes.as_chunks::<N>().0.iter().map(|raw| value(*raw)));
            Ok(())
        })?;
        Ok(values)
    }

    /// The value of each set flag of `present`, `N` bytes each, in order.
    fn present<const N: usize, T>(
        &mut self,
        present: &[bool],
        value: impl Fn([u8; N]) -> T,
    ) -> Result<Vec<Option<T>>> {
        let count = present.iter().filter(|&&present| present).count();
        let mut stored = self.fixed(count, value)?.into_iter();
        Ok(present
            .iter()
            .map(|&present| if present { stored.next() } else { None })
            .collect())
    }

    fn bits(&mut self, len: usize) -> Result<Vec<bool>> {
        let mut flags = Vec::with_capacity(len.min(CHUNK_BYTES));
        self.chunks(len.div_ceil(8), |bytes| {
            for &byte in bytes {
                for bit in 0..8 {
                    if flags.len() < len {
                        flags.push(byte & (1 << bit) != 0);
                    } else if byte & (1 << bit) != 0 {
                        return Err("Unused bits of a bit set are not zero.".into());
                    }
                }
            }
            Ok(())
        })?;
        Ok(flags)
    }

    fn u8_array(&mut self, count: usize) -> Result<Vec<u8>> {
        self.fixed(count, |[byte]: [u8; 1]| byte)
    }

    fn u32_array(&mut self, count: usize) -> Result<Vec<u32>> {
        self.fixed(count, u32::from_le_bytes)
    }

    fn u64_array(&mut self, count: usize) -> Result<Vec<u64>> {
        self.fixed(count, u64::from_le_bytes)
    }

    fn f64_array(&mut self, count: usize) -> Result<Vec<f64>> {
        self.fixed(count, |raw| f64::from_bits(u64::from_le_bytes(raw)))
    }

    /// A string column of `count` entries; absent entries are rejected when
    /// `required`.
    fn strings(&mut self, count: usize, required: bool) -> Result<Vec<Option<String>>> {
        let column = self.string_column(count, required)?;
        Ok(column
            .entries()
            .map(|entry| entry.map(str::to_owned))
            .collect())
    }

    /// A string column of `count` entries read whole; absent entries are
    /// rejected when `required`.
    fn string_column(&mut self, count: usize, required: bool) -> Result<StringColumn> {
        let lengths = self.u32_array(count)?;
        let max = self.options.max_string_bytes();
        let mut total = 0usize;
        for &length in &lengths {
            if length == ABSENT_STRING {
                if required {
                    return Err(self.invalid("A required string is absent."));
                }
            } else if length as usize > max {
                return Err(self.limit(Resource::ValueBytes, max, length as usize));
            } else {
                total = total.saturating_add(length as usize);
            }
        }
        let mut bytes = Vec::with_capacity(total.min(CHUNK_BYTES));
        self.chunks(total, |chunk| {
            bytes.extend_from_slice(chunk);
            Ok(())
        })?;
        // The entries are valid UTF-8 exactly when their concatenation is and
        // each entry ends on a character boundary.
        let not_utf8 = |decoder: &Self| decoder.invalid("A string is not valid UTF-8.");
        let text = String::from_utf8(bytes).map_err(|_| not_utf8(self))?;
        let mut end = 0;
        for &length in &lengths {
            if length != ABSENT_STRING {
                end += length as usize;
                if !text.is_char_boundary(end) {
                    return Err(not_utf8(self));
                }
            }
        }
        Ok(StringColumn { text, lengths })
    }

    /// A column of `count` ID lists whose total length is at most `limit`.
    fn lists<T>(
        &mut self,
        count: usize,
        limit: usize,
        resource: Resource,
        id: impl Fn(u32) -> T,
    ) -> Result<Vec<Vec<T>>> {
        let (starts, ids) = self.packed_lists(count, limit, resource)?;
        Ok(starts
            .windows(2)
            .map(|range| {
                ids[range[0] as usize..range[1] as usize]
                    .iter()
                    .map(|&raw| id(raw))
                    .collect()
            })
            .collect())
    }

    /// A column of `count` ID lists whose total length is at most `limit`,
    /// packed: list `i` is `ids[starts[i]..starts[i + 1]]`.
    fn packed_lists(
        &mut self,
        count: usize,
        limit: usize,
        resource: Resource,
    ) -> Result<(Vec<u32>, Vec<u32>)> {
        let lengths = self.u32_array(count)?;
        let total = lengths.iter().fold(0usize, |total, &length| {
            total.saturating_add(length as usize)
        });
        // Starts are `u32`, as the IDs are.
        let limit = limit.min(u32::MAX as usize);
        if total > limit {
            return Err(self.limit(resource, limit, total));
        }
        let mut starts = Vec::with_capacity(count + 1);
        starts.push(0);
        let mut end = 0;
        for length in lengths {
            end += length;
            starts.push(end);
        }
        Ok((starts, self.u32_array(total)?))
    }

    // Framing.

    fn header(&mut self) -> Result<NativeKind> {
        let magic = self.raw_array::<8>()?;
        if magic == PRE_RELEASE_MAGIC {
            return Err(self
                .error(
                    DiagnosticKind::Unsupported,
                    "The input is in an early pre-release Kekule format that is no longer read.",
                )
                .with_detail(FormatErrorDetail::NativePreRelease));
        }
        if magic != NATIVE_MAGIC {
            return Err(self
                .error(
                    DiagnosticKind::Syntax,
                    "The input does not start with the native format's magic bytes.",
                )
                .with_detail(FormatErrorDetail::NativeMagic));
        }
        let version = u32::from_le_bytes(self.raw_array()?);
        // The oldest version is 1 and never rises, so only 0 is below it.
        if version < NATIVE_FORMAT_OLDEST {
            return Err(self.invalid(format!(
                "The input states native format version {version}, which is no version."
            )));
        }
        if version > NATIVE_FORMAT_VERSION {
            return Err(self
                .error(
                    DiagnosticKind::Unsupported,
                    format!(
                        "The input is in native format version {version}, written by a newer \
                         Kekule. Update Kekule to read it."
                    ),
                )
                .with_detail(FormatErrorDetail::NativeVersion {
                    found: version,
                    oldest: NATIVE_FORMAT_OLDEST,
                    newest: NATIVE_FORMAT_VERSION,
                }));
        }
        let [code] = self.raw_array()?;
        if code > NativeKind::NEWEST_CODE {
            return Err(self.error(
                DiagnosticKind::Unsupported,
                format!(
                    "The input holds an object of kind {code}, written by a newer Kekule. \
                     Update Kekule to read it."
                ),
            ));
        }
        NativeKind::from_code(code)
            .ok_or_else(|| self.invalid(format!("The object kind {code} is no kind.")))
    }

    /// The end marker, after the object's last chunk, and the checksum.
    fn end(&mut self) -> Result<()> {
        let found = self.peek()?;
        if found != KEND {
            return Err(self.error(
                DiagnosticKind::Syntax,
                format!(
                    "The input holds a \"{}\" chunk after its object's last chunk.",
                    chunks::name(found)
                ),
            ));
        }
        self.peeked = None;
        let computed = self.crc.finish();
        let stored = u32::from_le_bytes(self.raw_array()?);
        if stored != computed {
            return Err(self
                .error(
                    DiagnosticKind::Inconsistent,
                    "The checksum does not match the content.",
                )
                .with_detail(FormatErrorDetail::NativeChecksum { stored, computed }));
        }
        Ok(())
    }

    // Molecules.

    /// One molecule: its `MOLE` chunk and its perception chunks.
    fn molecule(&mut self) -> Result<Molecule> {
        let restored = self.chunk(MOLE, Self::represented)?;
        let mut molecule = restored.molecule;
        if let Some(perception) = self.perception(&molecule, restored.stereo_rewritten)? {
            molecule.install_stored_perception(perception);
        }
        Ok(molecule)
    }

    /// The represented chemistry of a `MOLE` chunk, restored.
    fn represented(&mut self) -> Result<RestoredMolecule> {
        let atom_count = self.count(self.options.max_atoms(), Resource::Atoms)?;
        let elements = self.u8_array(atom_count)?;
        let isotopes = self.fixed(atom_count, u16::from_le_bytes)?;
        let charges = self.fixed(atom_count, i8::from_le_bytes)?;
        let electrons = self.u8_array(atom_count)?;
        let spins = self.u8_array(atom_count)?;
        let hydrogen_kinds = self.u8_array(atom_count)?;
        let hydrogen_counts = self.u8_array(atom_count)?;
        let atom_maps = self.u32_array(atom_count)?;
        let mut atoms = Vec::with_capacity(atom_count);
        for index in 0..atom_count {
            atoms.push(self.atom(
                index,
                elements[index],
                isotopes[index],
                charges[index],
                (electrons[index], spins[index]),
                (hydrogen_kinds[index], hydrogen_counts[index]),
                atom_maps[index],
            )?);
        }

        let bond_count = self.count(self.options.max_bonds(), Resource::Bonds)?;
        let first = self.u32_array(bond_count)?;
        let second = self.u32_array(bond_count)?;
        let orders = self.u8_array(bond_count)?;
        let mut bonds = Vec::with_capacity(bond_count);
        let mut degrees = vec![0usize; atom_count];
        for index in 0..bond_count {
            let (a, b) = (first[index], second[index]);
            let order = bond_order(orders[index]).ok_or_else(|| {
                self.invalid(format!(
                    "Bond {index} has order code {}, which is unknown.",
                    orders[index]
                ))
            })?;
            bonds.push(Bond::new(AtomId::new(a), AtomId::new(b), order));
            // Restore rejects endpoints past the atoms.
            for endpoint in [a, b] {
                if let Some(degree) = degrees.get_mut(endpoint as usize) {
                    *degree += 1;
                }
            }
        }
        let adjacency = if self.tag("adjacency")? {
            let mut ids = self.u32_array(degrees.iter().sum())?.into_iter();
            let lists = degrees
                .iter()
                .map(|&degree| ids.by_ref().take(degree).map(BondId::new).collect())
                .collect::<Vec<Vec<_>>>();
            Some(lists)
        } else {
            None
        };

        let element_limit = atom_count.saturating_add(bond_count);
        let element_count = self.count(element_limit, Resource::Values)?;
        let mut stereo = Vec::with_capacity(element_count);
        for _ in 0..element_count {
            let code = self.u8()?;
            stereo.push(self.entry(|decoder| decoder.stereo_element(code))?);
        }
        let group_count = self.count(element_count, Resource::Values)?;
        let group_kinds = self.u8_array(group_count)?;
        let members = self.lists(
            group_count,
            element_count,
            Resource::Values,
            StereoElementId::new,
        )?;
        let mut groups = Vec::with_capacity(group_count);
        for (code, members) in group_kinds.into_iter().zip(members) {
            let kind = group_kind(code)
                .ok_or_else(|| self.invalid(format!("The stereo group kind {code} is unknown.")))?;
            groups.push(StereoGroup { kind, members });
        }

        let mut properties = MoleculeProperties::new(atom_count, bond_count);
        *properties.owner_mut() = self.owner()?;
        *properties.atoms_mut() = self.table(atom_count)?;
        *properties.bonds_mut() = self.table(bond_count)?;
        restore::molecule(MoleculeParts {
            atoms,
            bonds,
            adjacency,
            stereo,
            groups,
            properties,
        })
        .map_err(|violation| {
            self.rejected(
                violation.kind(),
                "The stored chemistry does not form a molecule.",
            )
            .with_source(violation)
        })
    }

    /// One stored atom from its columns' values.
    #[allow(clippy::too_many_arguments)]
    fn atom(
        &self,
        index: usize,
        element: u8,
        isotope: u16,
        charge: i8,
        radical: (u8, u8),
        hydrogens: (u8, u8),
        atom_map: u32,
    ) -> Result<Atom> {
        let element = Element::from_atomic_number(element).ok_or_else(|| {
            self.invalid(format!(
                "Atom {index} has atomic number {element}, which is unknown."
            ))
        })?;
        let radical = match radical {
            (0, 0) => None,
            (electrons, spin) => Some(
                AtomRadical::new(electrons, (spin != 0).then_some(spin)).ok_or_else(|| {
                    self.invalid(format!("The radical of atom {index} is not valid."))
                })?,
            ),
        };
        let hydrogens = match hydrogens {
            (0, 0) => ImplicitHydrogens::Inferred,
            (1, count) => ImplicitHydrogens::Fixed(count),
            _ => {
                return Err(
                    self.invalid(format!("The hydrogen count of atom {index} is not valid."))
                )
            }
        };
        Ok(Atom::new(element)
            .with_isotope(NonZeroU16::new(isotope))
            .with_formal_charge(charge)
            .with_radical(radical)
            .with_hydrogens(hydrogens)
            .with_atom_map(NonZeroU32::new(atom_map)))
    }

    fn carrier(&mut self) -> Result<StereoCarrier> {
        match self.u8()? {
            0 => Ok(StereoCarrier::Atom(AtomId::new(self.u32()?))),
            1 => Ok(StereoCarrier::ImplicitHydrogen),
            2 => Ok(StereoCarrier::ImplicitLonePair),
            other => Err(self.invalid(format!("The stereo carrier code {other} is unknown."))),
        }
    }

    fn orientation<T>(&mut self, first: T, second: T) -> Result<Option<T>> {
        match self.u8()? {
            0 => Ok(None),
            1 => Ok(Some(first)),
            2 => Ok(Some(second)),
            other => Err(self.invalid(format!("The stereo orientation code {other} is unknown."))),
        }
    }

    /// The payload of a stereo element of kind `code`.
    fn stereo_element(&mut self, code: u8) -> Result<StereoElementKind> {
        match code {
            0 => {
                let center = AtomId::new(self.u32()?);
                let carriers = [
                    self.carrier()?,
                    self.carrier()?,
                    self.carrier()?,
                    self.carrier()?,
                ];
                let orientation = self.orientation(
                    TetrahedralOrientation::Clockwise,
                    TetrahedralOrientation::CounterClockwise,
                )?;
                Ok(StereoElementKind::Tetrahedral(TetrahedralStereo {
                    center,
                    carriers,
                    orientation,
                }))
            }
            1 => {
                let bond = BondId::new(self.u32()?);
                let left = AtomId::new(self.u32()?);
                let right = AtomId::new(self.u32()?);
                let left_carrier = self.carrier()?;
                let right_carrier = self.carrier()?;
                let orientation = self.orientation(
                    DoubleBondOrientation::Together,
                    DoubleBondOrientation::Opposite,
                )?;
                Ok(StereoElementKind::DoubleBond(DoubleBondStereo {
                    bond,
                    left,
                    right,
                    left_carrier,
                    right_carrier,
                    orientation,
                }))
            }
            2 => {
                let axis = BondId::new(self.u32()?);
                let carriers = [self.carrier()?, self.carrier()?];
                let orientation = self.orientation(
                    AxisOrientation::Clockwise,
                    AxisOrientation::CounterClockwise,
                )?;
                Ok(StereoElementKind::Axis(AxisStereo {
                    axis,
                    carriers,
                    orientation,
                }))
            }
            3 => {
                let center = AtomId::new(self.u32()?);
                let left = AtomId::new(self.u32()?);
                let right = AtomId::new(self.u32()?);
                let left_carrier = self.carrier()?;
                let right_carrier = self.carrier()?;
                let orientation = self.orientation(
                    AxisOrientation::Clockwise,
                    AxisOrientation::CounterClockwise,
                )?;
                Ok(StereoElementKind::Allene(AlleneStereo {
                    center,
                    left,
                    right,
                    left_carrier,
                    right_carrier,
                    orientation,
                }))
            }
            other => Err(self.invalid(format!("The stereo element kind {other} is unknown."))),
        }
    }

    // Perception.

    /// The perception chunks after a molecule's `MOLE`, decoded unless the
    /// options skip them. A section that cannot be decoded is discarded, and
    /// so is CIP when restoring rewrote stereo into its canonical form:
    /// element IDs stay, but the descriptors' carriers may not.
    fn perception(
        &mut self,
        molecule: &Molecule,
        stereo_rewritten: bool,
    ) -> Result<Option<Perception>> {
        let mut perception = Perception::default();
        let mut stored = false;
        for (tag, section) in [
            (PVAL, PerceptionSection::Valence),
            (PRNG, PerceptionSection::Rings),
            (PARO, PerceptionSection::Aromaticity),
            (PCNJ, PerceptionSection::Conjugation),
            (PRES, PerceptionSection::Resonance),
            (PCIP, PerceptionSection::Cip),
        ] {
            if self.peek()? != tag {
                continue;
            }
            self.open(tag)?;
            let stale = stereo_rewritten && section == PerceptionSection::Cip;
            if self.options.perception() && !stale {
                match self.perception_section(section, molecule) {
                    Ok(mut decoded) => {
                        perception.take_section(&mut decoded, section);
                        stored = true;
                    }
                    Err(error) if self.is_fatal(&error) => return Err(error),
                    Err(_) => {}
                }
            }
            self.end_chunk()?;
        }
        Ok(stored.then_some(perception))
    }

    /// One perception section, as a state holding only that section.
    fn perception_section(
        &mut self,
        section: PerceptionSection,
        molecule: &Molecule,
    ) -> Result<Perception> {
        let (atom_count, bond_count) = (molecule.atom_count(), molecule.bond_count());
        let built = |decoder: &Self, error| {
            decoder
                .invalid("The stored perception is not valid.")
                .with_source(error)
        };
        let builder = Perception::builder();
        let (builder, revision) = match section {
            PerceptionSection::Valence => {
                let model = match self.u8()? {
                    0 => ValenceModel::RdkitLike,
                    other => {
                        return Err(self.invalid(format!("The valence model {other} is unknown.")))
                    }
                };
                let revision = self.u16()?;
                let validation = match self.u8()? {
                    0 => ValenceValidation::Strict,
                    1 => ValenceValidation::Permissive,
                    other => {
                        return Err(
                            self.invalid(format!("The valence validation {other} is unknown."))
                        )
                    }
                };
                let count = self.section_count(atom_count, "atoms")?;
                let atoms = self.u32_array(count)?;
                let hydrogens = self.u8_array(count)?;
                let assignments = atoms.into_iter().map(AtomId::new).zip(hydrogens).collect();
                let builder = builder
                    .with_valence(model, validation, assignments)
                    .map_err(|error| built(self, error))?;
                (builder, revision)
            }
            PerceptionSection::Rings => {
                let atom_flags = self.bits(atom_count)?;
                let bond_flags = self.bits(bond_count)?;
                let (basis, revision) = if self.tag("ring basis")? {
                    let model = match self.u8()? {
                        0 => RingBasisModel::FiguerasSssrLike,
                        other => {
                            return Err(
                                self.invalid(format!("The ring basis model {other} is unknown."))
                            )
                        }
                    };
                    let revision = self.u16()?;
                    let fallback = self.bool()?;
                    let ring_count = self.section_count(bond_count, "rings")?;
                    let atoms = self.section_lists(ring_count, atom_count, "atoms", AtomId::new)?;
                    let bonds = self.section_lists(ring_count, bond_count, "bonds", BondId::new)?;
                    let rings = RingSet::from_rings(
                        atoms
                            .into_iter()
                            .zip(bonds)
                            .map(|(atoms, bonds)| Ring { atoms, bonds })
                            .collect(),
                    );
                    let basis = if fallback {
                        RingBasisState::with_depth_first_fallback(model, rings)
                    } else {
                        RingBasisState::new(model, rings)
                    };
                    (Some(basis), revision)
                } else {
                    (None, 0)
                };
                let membership = RingMembership::from_flags(atom_flags, bond_flags);
                (builder.with_rings(membership, basis), revision)
            }
            PerceptionSection::Aromaticity => {
                let model = match self.u8()? {
                    0 => AromaticityModel::RdkitLike,
                    1 => AromaticityModel::Mdl,
                    other => {
                        return Err(
                            self.invalid(format!("The aromaticity model {other} is unknown."))
                        )
                    }
                };
                let revision = self.u16()?;
                let atoms = self.section_ids(atom_count, "atoms")?;
                let bonds = self.section_ids(bond_count, "bonds")?;
                let builder = builder
                    .with_aromaticity(
                        model,
                        atoms.into_iter().map(AtomId::new).collect(),
                        bonds.into_iter().map(BondId::new).collect(),
                    )
                    .map_err(|error| built(self, error))?;
                (builder, revision)
            }
            PerceptionSection::Conjugation => {
                let model = match self.u8()? {
                    0 => ConjugationModel::RdkitLike,
                    other => {
                        return Err(
                            self.invalid(format!("The conjugation model {other} is unknown."))
                        )
                    }
                };
                let revision = self.u16()?;
                let atoms = self.section_ids(atom_count, "atoms")?;
                let bonds = self.section_ids(bond_count, "bonds")?;
                let builder = builder
                    .with_conjugation(
                        model,
                        atoms.into_iter().map(AtomId::new).collect(),
                        bonds.into_iter().map(BondId::new).collect(),
                    )
                    .map_err(|error| built(self, error))?;
                (builder, revision)
            }
            PerceptionSection::Resonance => {
                let model = match self.u8()? {
                    0 => ResonanceModel::ChargeMoves,
                    other => {
                        return Err(self.invalid(format!("The resonance model {other} is unknown.")))
                    }
                };
                let revision = self.u16()?;
                let group_count = self.section_count(bond_count, "groups")?;
                let atoms = self.section_lists(group_count, atom_count, "atoms", AtomId::new)?;
                let bonds = self.section_lists(group_count, bond_count, "bonds", BondId::new)?;
                let groups = atoms
                    .into_iter()
                    .zip(bonds)
                    .map(|(atoms, bonds)| ResonanceGroup { atoms, bonds })
                    .collect();
                let builder = builder
                    .with_resonance(model, groups)
                    .map_err(|error| built(self, error))?;
                (builder, revision)
            }
            PerceptionSection::Cip => {
                let revision = self.u16()?;
                let element_count = molecule.stereo_elements().count();
                let count = self.section_count(element_count, "descriptors")?;
                let elements = self.u32_array(count)?;
                let codes = self.u8_array(count)?;
                let mut descriptors = Vec::with_capacity(count);
                for (element, code) in elements.into_iter().zip(codes) {
                    let descriptor = descriptor(code).ok_or_else(|| {
                        self.invalid(format!("The CIP descriptor {code} is unknown."))
                    })?;
                    descriptors.push((StereoElementId::new(element), descriptor));
                }
                let builder = builder
                    .with_cip_descriptors(descriptors)
                    .map_err(|error| built(self, error))?;
                (builder, revision)
            }
        };
        let mut perception = builder.build();
        perception.set_revision(section, revision);
        Ok(perception)
    }

    // Properties.

    fn unit(&mut self) -> Result<Unit> {
        self.entry(Self::unit_fields)
    }

    fn unit_fields(&mut self) -> Result<Unit> {
        let mut dimension = Dimension::DIMENSIONLESS;
        for base in BASE_DIMENSIONS {
            dimension = dimension.with_exponent(base, self.i32()?);
        }
        let scale = self.f64()?;
        let symbol = self.opt_str()?;
        unit_with_symbol(dimension, scale, symbol.as_deref()).map_err(|error| {
            self.invalid("A stored unit is not valid.")
                .with_source(error)
        })
    }

    fn key(&mut self, previous: Option<&PropertyKey>) -> Result<PropertyKey> {
        let text = self.str()?;
        let key = PropertyKey::new(text).map_err(|error| {
            self.invalid("A stored property key is not valid.")
                .with_source(error)
        })?;
        if previous.is_some_and(|previous| previous >= &key) {
            return Err(self.invalid("The stored property keys are not in ascending order."));
        }
        Ok(key)
    }

    fn owner(&mut self) -> Result<OwnerProperties> {
        let count = self.count(self.options.max_items(), Resource::Values)?;
        let mut owner = OwnerProperties::new();
        let mut previous = None;
        for _ in 0..count {
            let key = self.key(previous.as_ref())?;
            let code = self.u8()?;
            // A value of a type this Kekule does not know is skipped.
            if let Some(value) = self.entry(|decoder| decoder.owner_value(code))? {
                owner.insert(key.clone(), value).map_err(|error| {
                    self.invalid("A stored property value is not valid.")
                        .with_source(error)
                })?;
            }
            previous = Some(key);
        }
        Ok(owner)
    }

    /// The payload of an owner value of type `code`, if the type is known.
    fn owner_value(&mut self, code: u8) -> Result<Option<PropertyValue>> {
        Ok(Some(match code {
            0 => PropertyValue::Bool(self.bool()?),
            1 => PropertyValue::Int(self.i64()?),
            2 => {
                let value = self.f64()?;
                let unit = self.unit()?;
                PropertyValue::Real { value, unit }
            }
            3 => PropertyValue::String(self.str()?),
            _ => return Ok(None),
        }))
    }

    fn cells<T>(
        &mut self,
        present: &[bool],
        mut read: impl FnMut(&mut Self) -> Result<T>,
    ) -> Result<Vec<Option<T>>> {
        if !present.contains(&true) {
            return Err(self.invalid("A stored column has no values."));
        }
        let mut values = Vec::with_capacity(present.len());
        for &present in present {
            values.push(if present { Some(read(self)?) } else { None });
        }
        Ok(values)
    }

    /// [`Self::cells`] of values of `N` bytes, read in bulk.
    fn fixed_cells<const N: usize, T>(
        &mut self,
        present: &[bool],
        value: impl Fn([u8; N]) -> T,
    ) -> Result<Vec<Option<T>>> {
        if !present.contains(&true) {
            return Err(self.invalid("A stored column has no values."));
        }
        self.present(present, value)
    }

    fn table(&mut self, rows: usize) -> Result<RawPropertyTable> {
        let stored_rows = self.u32()? as usize;
        if stored_rows != rows {
            return Err(self.error(
                DiagnosticKind::Inconsistent,
                format!(
                    "A property table has {}, not {rows}.",
                    crate::diagnostics::counted(stored_rows, "row", "rows")
                ),
            ));
        }
        let count = self.count(self.options.max_items(), Resource::Fields)?;
        let mut table = RawPropertyTable::new(rows);
        let mut previous = None;
        for _ in 0..count {
            let key = self.key(previous.as_ref())?;
            let code = self.u8()?;
            // A column of a type this Kekule does not know is skipped.
            if let Some(column) = self.entry(|decoder| decoder.column(code, rows))? {
                table.insert(key.clone(), column).map_err(|error| {
                    self.invalid("A stored property column is not valid.")
                        .with_source(error)
                })?;
            }
            previous = Some(key);
        }
        Ok(table)
    }

    /// The payload of a column of type `code` over `rows`, if the type is
    /// known.
    fn column(&mut self, code: u8, rows: usize) -> Result<Option<PropertyColumn>> {
        Ok(Some(match code {
            0 => {
                let present = self.bits(rows)?;
                PropertyColumn::Bool(self.cells(&present, Self::bool)?)
            }
            1 => {
                let present = self.bits(rows)?;
                PropertyColumn::Int(self.fixed_cells(&present, i64::from_le_bytes)?)
            }
            2 => {
                let unit = self.unit()?;
                let present = self.bits(rows)?;
                PropertyColumn::Real {
                    unit,
                    values: self.fixed_cells(&present, f64::from_le_bytes)?,
                }
            }
            3 => {
                let present = self.bits(rows)?;
                PropertyColumn::String(self.cells(&present, Self::str)?)
            }
            _ => return Ok(None),
        }))
    }

    // Topology.

    /// A topology: its molecule definitions and its `TOPO` chunk.
    fn topology(&mut self) -> Result<Topology> {
        let max_atoms = self.options.max_atoms();
        let mut definitions = Vec::new();
        loop {
            definitions.push(self.molecule()?);
            if definitions.len() > max_atoms {
                return Err(self.limit(Resource::Components, max_atoms, definitions.len()));
            }
            match self.peek()? {
                MOLE => {}
                TOPO => break,
                other => return Err(self.out_of_place(other, "\"MOLE\" or \"TOPO\"")),
            }
        }
        self.chunk(TOPO, |decoder| decoder.topology_record(definitions))
    }

    fn topology_record(&mut self, molecules: Vec<Molecule>) -> Result<Topology> {
        let max_atoms = self.options.max_atoms();
        let max_bonds = self.options.max_bonds();
        let definition_count = self.count(max_atoms, Resource::Components)?;
        if definition_count != molecules.len() {
            return Err(self.error(
                DiagnosticKind::Inconsistent,
                format!(
                    "The topology states {}, and the input holds {}.",
                    crate::diagnostics::counted(definition_count, "definition", "definitions"),
                    crate::diagnostics::counted(molecules.len(), "molecule", "molecules"),
                ),
            ));
        }
        let codes = self.u8_array(definition_count)?;
        let explicit = self.bits(definition_count)?;
        let mut definitions = Vec::with_capacity(definition_count);
        for ((molecule, code), explicit) in molecules.into_iter().zip(codes).zip(explicit) {
            let class = molecule_class(code)
                .ok_or_else(|| self.invalid(format!("The molecule class {code} is unknown.")))?;
            definitions.push(DefinitionParts {
                molecule,
                class,
                explicit,
            });
        }
        let instance_count = self.count(max_atoms, Resource::Components)?;
        let raw_instances = self.u32_array(instance_count)?;
        let mut instances = Vec::with_capacity(instance_count);
        let (mut atom_total, mut bond_total) = (0usize, 0usize);
        for (index, raw) in raw_instances.into_iter().enumerate() {
            // The fields after the instances are sized by their atoms, so a
            // missing definition fails here, as restore would fail it.
            let Some(definition) = definitions.get(raw as usize) else {
                let violation = restore::Violation::InstanceDefinitionMissing {
                    instance: MoleculeInstanceId::from_index(index),
                    definition: MoleculeDefinitionId::new(raw),
                };
                return Err(self
                    .rejected(violation.kind(), "The stored topology is not valid.")
                    .with_source(violation));
            };
            atom_total = atom_total.saturating_add(definition.molecule.atom_count());
            bond_total = bond_total.saturating_add(definition.molecule.bond_count());
            // A topology holds at most `TOPOLOGY_CAPACITY` atoms and bonds,
            // whatever the caller's limits.
            let atom_limit = max_atoms.min(crate::topology::TOPOLOGY_CAPACITY);
            if atom_total > atom_limit {
                return Err(self.limit(Resource::Atoms, atom_limit, atom_total));
            }
            let bond_limit = max_bonds.min(crate::topology::TOPOLOGY_CAPACITY);
            if bond_total > bond_limit {
                return Err(self.limit(Resource::Bonds, bond_limit, bond_total));
            }
            instances.push(MoleculeDefinitionId::new(raw));
        }
        let atom_order = if self.tag("atom order")? {
            let raw = self.u32_array(atom_total.saturating_mul(2))?;
            Some(
                raw.as_chunks::<2>()
                    .0
                    .iter()
                    .map(|pair| {
                        InstanceAtomId::new(MoleculeInstanceId::new(pair[0]), AtomId::new(pair[1]))
                    })
                    .collect(),
            )
        } else {
            None
        };
        // Chains and residues may be empty, so the atom count does not bound
        // them; sites and residue site lists are bounded by the atoms.
        let max_items = self.options.max_items();
        let chain_count = self.count(max_items, Resource::Residues)?;
        let labels = self.strings(chain_count, true)?;
        let authors = self.strings(chain_count, false)?;
        let lists = self.lists(chain_count, max_items, Resource::Residues, ResidueId::new)?;
        let chains = labels
            .into_iter()
            .zip(authors)
            .zip(lists)
            .map(|((label_id, author_id), residues)| RawChain {
                label_id: label_id.unwrap_or_default(),
                author_id,
                residues,
            })
            .collect::<Vec<_>>();
        let residue_count = self.count(max_items, Resource::Residues)?;
        let residues = self.residues(residue_count, atom_total)?;
        let site_count = self.count(atom_total, Resource::Atoms)?;
        let sites = self.sites(site_count)?;
        let mut properties = TopologyProperties::default();
        *properties.owner_mut() = self.owner()?;
        *properties.molecule_instances_mut() = self.table(instance_count)?;
        *properties.atoms_mut() = self.table(atom_total)?;
        *properties.bonds_mut() = self.table(bond_total)?;
        *properties.chains_mut() = self.table(chain_count)?;
        *properties.residues_mut() = self.table(residue_count)?;
        *properties.atom_sites_mut() = self.table(site_count)?;
        restore::topology(TopologyParts {
            definitions,
            instances,
            atom_order,
            chains,
            residues,
            sites,
            properties,
        })
        .map_err(|violation| {
            self.rejected(violation.kind(), "The stored topology is not valid.")
                .with_source(violation)
        })
    }

    fn residues(&mut self, count: usize, site_limit: usize) -> Result<RawResidues> {
        let names = self.string_column(count, true)?;
        let label_comp_ids = self.string_column(count, false)?;
        let author_comp_ids = self.string_column(count, false)?;
        let has_label_seq = self.bits(count)?;
        let label_seq_ids = self.present(&has_label_seq, i32::from_le_bytes)?;
        let author_seq_ids = self.string_column(count, false)?;
        let insertion_codes = self.string_column(count, false)?;
        let codes = self.u8_array(count)?;
        let mut classes = Vec::with_capacity(count);
        for code in codes {
            classes
                .push(residue_class(code).ok_or_else(|| {
                    self.invalid(format!("The residue class {code} is unknown."))
                })?);
        }
        let explicit = self.bits(count)?;
        let (site_starts, sites) = self.packed_lists(count, site_limit, Resource::Atoms)?;
        // Residues of copies of one chain, and of one kind in many chains,
        // share their labels.
        let columns = [
            names,
            label_comp_ids,
            author_comp_ids,
            author_seq_ids,
            insertion_codes,
        ];
        let (label_keys, labels) = distinct_rows(
            &columns,
            label_seq_ids,
            count,
            |[name, label_comp_id, author_comp_id, author_seq_id, insertion_code], label_seq_id| {
                ResidueLabels {
                    name: name.unwrap_or_default().into(),
                    label_comp_id: label_comp_id.map(Arc::from),
                    author_comp_id: author_comp_id.map(Arc::from),
                    label_seq_id,
                    author_seq_id: author_seq_id.map(Arc::from),
                    insertion_code: insertion_code.map(Arc::from),
                }
            },
        );
        Ok(RawResidues {
            label_keys,
            labels,
            classes,
            explicit,
            site_starts,
            sites: sites.into_iter().map(AtomSiteId::new).collect(),
        })
    }

    /// The `count` atom sites: their atoms and metadata.
    fn sites(&mut self, count: usize) -> Result<RawAtomSites> {
        let atoms = self.u32_array(count.saturating_mul(2))?;
        // Type symbols, label and author chain IDs, label and author atom
        // names, in stored order.
        let columns = [
            self.string_column(count, false)?,
            self.string_column(count, false)?,
            self.string_column(count, false)?,
            self.string_column(count, false)?,
            self.string_column(count, false)?,
        ];
        // The sites of one atom name in one chain share their metadata.
        let (metadata_keys, metadata) = distinct_rows(
            &columns,
            std::iter::repeat(()),
            count,
            |[type_symbol, label_asym_id, auth_asym_id, label_atom_id, auth_atom_id], ()| {
                AtomSiteMetadata {
                    type_symbol: type_symbol.map(str::to_owned),
                    label_asym_id: label_asym_id.map(str::to_owned),
                    auth_asym_id: auth_asym_id.map(str::to_owned),
                    label_atom_id: label_atom_id.map(str::to_owned),
                    auth_atom_id: auth_atom_id.map(str::to_owned),
                }
            },
        );
        Ok(RawAtomSites {
            atoms: atoms
                .as_chunks::<2>()
                .0
                .iter()
                .map(|atom| {
                    InstanceAtomId::new(MoleculeInstanceId::new(atom[0]), AtomId::new(atom[1]))
                })
                .collect(),
            metadata_keys,
            metadata,
        })
    }

    // Structures.

    fn points(&mut self, count: usize) -> Result<Vec<Point3>> {
        self.fixed(count, |raw: [u8; 24]| {
            let value = |start: usize| {
                let mut bytes = [0; 8];
                bytes.copy_from_slice(&raw[start..start + 8]);
                f64::from_bits(u64::from_le_bytes(bytes))
            };
            Point3::new(value(0), value(8), value(16))
        })
    }

    fn vectors(&mut self, count: usize) -> Result<Vec<Vector3>> {
        Ok(self
            .points(count)?
            .into_iter()
            .map(|point| Vector3::new(point.x, point.y, point.z))
            .collect())
    }

    fn positions(&mut self, count: usize) -> Result<Positions> {
        let points = self.points(count)?;
        Positions::from_vec(Quantity::new(points, CANONICAL_LENGTH_UNIT)).map_err(|error| {
            self.invalid("The stored positions are not valid.")
                .with_source(error)
        })
    }

    fn cell(&mut self) -> Result<Option<PeriodicCell>> {
        if !self.tag("cell")? {
            return Ok(None);
        }
        let vectors = self.vectors(3)?;
        let axes = self.u8()?;
        if axes & !0b111 != 0 {
            return Err(self.invalid(format!("The periodic axes {axes:#04x} are not valid.")));
        }
        let vectors = [vectors[0], vectors[1], vectors[2]];
        PeriodicCell::new(
            Quantity::new(vectors, CANONICAL_LENGTH_UNIT),
            [axes & 1 != 0, axes & 2 != 0, axes & 4 != 0],
        )
        .map(Some)
        .map_err(|error| {
            self.invalid("The stored periodic cell is not valid.")
                .with_source(error)
        })
    }

    fn scalars(&mut self, count: usize) -> Result<Option<Vec<Option<f64>>>> {
        if !self.tag("site values")? {
            return Ok(None);
        }
        let present = self.bits(count)?;
        self.fixed_cells(&present, f64::from_le_bytes).map(Some)
    }

    fn geometry_properties(&mut self, atoms: usize, bonds: usize) -> Result<GeometryProperties> {
        let mut properties = GeometryProperties::default();
        *properties.owner_mut() = self.owner()?;
        *properties.atoms_raw_mut() = self.table(atoms)?;
        *properties.bonds_raw_mut() = self.table(bonds)?;
        Ok(properties)
    }

    fn structure_error(
        &self,
        error: impl std::error::Error + Send + Sync + 'static,
    ) -> FormatError {
        self.rejected(
            DiagnosticKind::InvalidValue,
            "The stored structure is not valid.",
        )
        .with_source(error)
    }

    /// A structure: its topology and its `GEOM` chunk.
    fn structure(&mut self) -> Result<Structure> {
        let topology = Arc::new(self.topology()?);
        let geometry = self.chunk(GEOM, |decoder| decoder.geometry(&topology))?;
        Structure::from_parts(topology, geometry).map_err(|error| self.structure_error(error))
    }

    /// One geometry bound to `topology`: its positions, cell, site values,
    /// properties, velocities, forces, and its cell's origin, the coordinate
    /// origin when the field is absent.
    fn geometry(&mut self, topology: &Topology) -> Result<Geometry> {
        let (atoms, bonds) = (topology.atom_count(), topology.bond_count());
        let positions = self.positions(atoms)?;
        let cell = self.cell()?;
        let occupancies = self.scalars(atoms)?;
        let b_factors = self.scalars(atoms)?;
        let properties = self.geometry_properties(atoms, bonds)?;
        let velocities = if self.tag("velocities")? {
            let values = self.vectors(atoms)?;
            Some(
                Velocities::from_vec(Quantity::new(values, CANONICAL_VELOCITY_UNIT))
                    .map_err(|error| self.structure_error(error))?,
            )
        } else {
            None
        };
        let forces = if self.tag("forces")? {
            let values = self.vectors(atoms)?;
            Some(
                Forces::from_vec(Quantity::new(values, CANONICAL_FORCE_UNIT))
                    .map_err(|error| self.structure_error(error))?,
            )
        } else {
            None
        };
        let cell = match cell {
            Some(cell) if self.more()? => {
                let origin = self.points(1)?[0];
                Some(
                    cell.with_origin(Quantity::new(origin, CANONICAL_LENGTH_UNIT))
                        .map_err(|error| {
                            self.invalid("The stored cell origin is not valid.")
                                .with_source(error)
                        })?,
                )
            }
            cell => cell,
        };
        let mut geometry = Geometry::new(positions);
        geometry
            .bind(topology)
            .map_err(|error| self.structure_error(error))?;
        geometry.set_cell(cell);
        geometry
            .set_occupancies(occupancies)
            .map_err(|error| self.structure_error(error))?;
        geometry
            .set_b_factors(b_factors.map(|values| Quantity::new(values, SQUARE_NANOMETER)))
            .map_err(|error| self.structure_error(error))?;
        geometry
            .set_properties(properties)
            .map_err(|error| self.structure_error(error))?;
        geometry
            .set_velocities(velocities)
            .map_err(|error| self.structure_error(error))?;
        geometry
            .set_forces(forces)
            .map_err(|error| self.structure_error(error))?;
        Ok(geometry)
    }

    /// A structure set: its topology, its `SSET` chunk, and either `GEXT`
    /// or its geometries and, optionally, one report per geometry.
    fn structure_set(&mut self) -> Result<NativeObject> {
        let topology = Arc::new(self.topology()?);
        let head = self.chunk(SSET, Self::set_record)?;
        if self.peek()? == GEXT {
            if head.reports {
                return Err(self.invalid("A structure set description states reports."));
            }
            self.chunk(GEXT, |_| Ok(()))?;
            let description = StructureSetDescription::new(topology, head.count)
                .with_properties(head.owner)
                .with_order(head.order)
                .and_then(|description| description.with_columns(head.columns))
                .and_then(|description| description.with_sampling(head.sampling))
                .and_then(|description| {
                    head.periods
                        .into_iter()
                        .try_fold(description, |description, (key, period)| {
                            description.with_period(key, Some(period))
                        })
                })
                .map_err(|error| self.structure_error(error))?;
            return Ok(NativeObject::StructureSetDescription(Box::new(description)));
        }
        let mut geometries = Vec::with_capacity(head.count.min(CHUNK_BYTES));
        for _ in 0..head.count {
            let geometry = self.chunk(GEOM, |decoder| decoder.geometry(&topology))?;
            if !geometry.properties().owner().is_empty() {
                return Err(self.invalid(
                    "A geometry of the structure set has values of its own. The set's columns hold them.",
                ));
            }
            geometries.push(geometry);
        }
        let mut set = StructureSet::from_geometries(topology, geometries)
            .map_err(|error| self.structure_error(error))?;
        *set.properties_mut() = head.owner;
        set.set_order(head.order)
            .map_err(|error| self.structure_error(error))?;
        set.set_columns(head.columns);
        set.set_sampling(head.sampling)
            .map_err(|error| self.structure_error(error))?;
        for (key, period) in head.periods {
            set.set_period(key, Some(period))
                .map_err(|error| self.structure_error(error))?;
        }
        if !head.reports {
            return Ok(NativeObject::StructureSet(set));
        }
        let mut reports = Vec::with_capacity(set.len().min(CHUNK_BYTES));
        for _ in 0..set.len() {
            reports.push(self.chunk(REPT, Self::report)?);
        }
        Ok(NativeObject::StructureSetInterpretation(Box::new(
            StructureSetInterpretation { set, reports },
        )))
    }

    /// The fields of an `SSET` chunk.
    fn set_record(&mut self) -> Result<SetRecord> {
        let owner = self.owner()?;
        let count = self.count(self.options.max_items(), Resource::Records)?;
        let order = self.order(count)?;
        let columns = PropertyTable::from_raw(self.table(count)?);
        let sampling = if self.tag("sampling")? {
            Some(self.sampling()?)
        } else {
            None
        };
        let reports = self.bool()?;
        let periods = if self.more()? {
            self.periods()?
        } else {
            Vec::new()
        };
        Ok(SetRecord {
            owner,
            count,
            order,
            columns,
            sampling,
            reports,
            periods,
        })
    }

    /// The periods of a set's periodic columns, in ascending key order.
    fn periods(&mut self) -> Result<Vec<(PropertyKey, Period)>> {
        let count = self.count(self.options.max_items(), Resource::Values)?;
        let mut periods: Vec<(PropertyKey, Period)> = Vec::with_capacity(count.min(CHUNK_BYTES));
        for _ in 0..count {
            let key = self.key(periods.last().map(|(key, _)| key))?;
            let unit = self.unit()?;
            let (min, max) = (self.f64()?, self.f64()?);
            let period = Period::new(Quantity::new(min, unit), Quantity::new(max, unit)).map_err(
                |error| {
                    self.invalid("A stored column period is not valid.")
                        .with_source(error)
                },
            )?;
            periods.push((key, period));
        }
        Ok(periods)
    }

    /// A set's sampling record.
    fn sampling(&mut self) -> Result<Sampling> {
        let state = self.thermodynamic_state()?;
        let from_step = self.u64()?;
        let potential_energy = self.opt_str()?;
        let method = self.opt_str()?;
        let count = self.count(self.options.max_items(), Resource::Values)?;
        let mut bias = Vec::with_capacity(count.min(CHUNK_BYTES));
        for _ in 0..count {
            let text = self.str()?;
            bias.push(self.column_key(text)?);
        }
        let mut sampling = Sampling::new(state).with_from_step(from_step);
        if let Some(method) = method {
            sampling = sampling.with_method(method);
        }
        if let Some(text) = potential_energy {
            let key = self.column_key(text)?;
            sampling = sampling
                .with_potential_energy(key)
                .map_err(|error| self.structure_error(error))?;
        }
        sampling
            .with_bias(bias)
            .map_err(|error| self.structure_error(error))
    }

    /// A column key the sampling record names.
    fn column_key(&self, text: String) -> Result<PropertyKey> {
        PropertyKey::new(text).map_err(|error| {
            self.invalid("A stored column key is not valid.")
                .with_source(error)
        })
    }

    /// The order of a set of `count` geometries.
    fn order(&mut self, count: usize) -> Result<Option<Order>> {
        Ok(Some(match self.u8()? {
            0 => return Ok(None),
            1 => {
                let times = if self.tag("times")? {
                    Some(self.f64_array(count)?)
                } else {
                    None
                };
                let steps = if self.tag("steps")? {
                    Some(self.u64_array(count)?)
                } else {
                    None
                };
                let axis = TimeAxis::new(
                    times.map(|times| Quantity::new(times, CANONICAL_TIME_UNIT)),
                    steps,
                )
                .map_err(|error| self.structure_error(error))?;
                Order::Time(axis)
            }
            2 => Order::Step(self.u64_array(count)?),
            3 => {
                let unit = self.unit()?;
                Order::Coordinate {
                    unit,
                    values: self.f64_array(count)?,
                }
            }
            other => return Err(self.invalid(format!("The order kind {other} is unknown."))),
        }))
    }

    /// The fields of a `WGHT` chunk.
    fn weights(&mut self) -> Result<Weights> {
        let count = self.count(self.options.max_items(), Resource::Records)?;
        let temperature = |decoder: &Self, value: f64| {
            crate::statistics::canonical(Quantity::new(value, CANONICAL_TEMPERATURE_UNIT))
                .map(|state| state.temperature())
                .map_err(|error| decoder.weights_error(error))
        };
        let source = match self.u8()? {
            0 => WeightSource::Equal,
            1 => WeightSource::Given {
                temperature: self
                    .opt_f64()?
                    .map(|value| temperature(self, value))
                    .transpose()?,
            },
            2 => {
                let value = self.f64()?;
                let temperature = temperature(self, value)?;
                let text = self.str()?;
                WeightSource::Boltzmann {
                    temperature,
                    energy: self.column_key(text)?,
                }
            }
            3 => WeightSource::Bias {
                state: self.thermodynamic_state()?,
            },
            other => return Err(self.invalid(format!("The weight source tag {other} is unknown."))),
        };
        let present = self.bits(count)?;
        let log = self.present(&present, |raw| f64::from_bits(u64::from_le_bytes(raw)))?;
        if let Some(geometry) = log
            .iter()
            .position(|log_weight| log_weight.is_some_and(|value| !value.is_finite()))
        {
            return Err(self.invalid(format!(
                "The log weight of geometry {geometry} is not finite."
            )));
        }
        Ok(Weights::from_parts_unchecked(log, source))
    }

    /// The fields of a `CLST` chunk.
    fn clustering(&mut self) -> Result<Clustering> {
        let count = self.count(self.options.max_items(), Resource::Records)?;
        let clusters = self.count(self.options.max_items(), Resource::Records)?;
        let assigned = self.bits(count)?;
        let cluster_of = self.present(&assigned, |raw| u32::from_le_bytes(raw) as usize)?;
        let representatives = self
            .u32_array(clusters)?
            .into_iter()
            .map(|representative| representative as usize)
            .collect();
        Clustering::new(cluster_of, representatives).map_err(|error| {
            self.rejected(
                DiagnosticKind::InvalidValue,
                "The stored clustering is not valid.",
            )
            .with_source(error)
        })
    }

    fn weights_error(&self, error: crate::statistics::WeightsError) -> FormatError {
        self.rejected(
            DiagnosticKind::InvalidValue,
            "The stored weights are not valid.",
        )
        .with_source(error)
    }

    /// A thermodynamic state: a temperature and an optional pressure.
    fn thermodynamic_state(&mut self) -> Result<ThermodynamicState> {
        let temperature = Quantity::new(self.f64()?, CANONICAL_TEMPERATURE_UNIT);
        let state = match self.opt_f64()? {
            None => ThermodynamicState::canonical(temperature),
            Some(pressure) => ThermodynamicState::isothermal_isobaric(
                temperature,
                Quantity::new(pressure, CANONICAL_PRESSURE_UNIT),
            ),
        };
        state.map_err(|error| self.structure_error(error))
    }
}

/// The fields of an `SSET` chunk.
struct SetRecord {
    owner: OwnerProperties,
    count: usize,
    order: Option<Order>,
    columns: PropertyTable<crate::structure::GeometryIndex>,
    sampling: Option<Sampling>,
    /// Whether one report per geometry follows the geometries.
    reports: bool,
    /// The periods of the periodic columns, in ascending key order.
    periods: Vec<(PropertyKey, Period)>,
}

fn bond_order(code: u8) -> Option<BondOrder> {
    Some(match code {
        0 => BondOrder::Zero,
        1 => BondOrder::Single,
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        4 => BondOrder::Quadruple,
        5 => BondOrder::Dative,
        _ => return None,
    })
}

fn group_kind(code: u8) -> Option<StereoGroupKind> {
    Some(match code {
        0 => StereoGroupKind::Absolute,
        1 => StereoGroupKind::Relative,
        2 => StereoGroupKind::Racemic,
        3 => StereoGroupKind::And,
        4 => StereoGroupKind::Or,
        _ => return None,
    })
}

fn descriptor(code: u8) -> Option<StereoDescriptor> {
    Some(match code {
        0 => StereoDescriptor::R,
        1 => StereoDescriptor::S,
        2 => StereoDescriptor::LowerR,
        3 => StereoDescriptor::LowerS,
        4 => StereoDescriptor::SeqTrans,
        5 => StereoDescriptor::SeqCis,
        6 => StereoDescriptor::E,
        7 => StereoDescriptor::Z,
        8 => StereoDescriptor::M,
        9 => StereoDescriptor::P,
        10 => StereoDescriptor::LowerM,
        11 => StereoDescriptor::LowerP,
        _ => return None,
    })
}

fn molecule_class(code: u8) -> Option<MoleculeClass> {
    Some(match code {
        0 => MoleculeClass::Protein,
        1 => MoleculeClass::Dna,
        2 => MoleculeClass::Rna,
        3 => MoleculeClass::Carbohydrate,
        4 => MoleculeClass::Water,
        5 => MoleculeClass::Ion,
        6 => MoleculeClass::SmallMolecule,
        7 => MoleculeClass::Other,
        _ => return None,
    })
}

fn residue_class(code: u8) -> Option<ResidueClass> {
    Some(match code {
        0 => ResidueClass::AminoAcid,
        1 => ResidueClass::DnaNucleotide,
        2 => ResidueClass::RnaNucleotide,
        3 => ResidueClass::Carbohydrate,
        4 => ResidueClass::Water,
        5 => ResidueClass::Ion,
        6 => ResidueClass::Other,
        _ => return None,
    })
}
