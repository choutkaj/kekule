//! Native decoder: one object from a `Read` source.
//!
//! The input is untrusted. Every count is checked against the read options
//! before storage is reserved, storage grows only as bytes arrive, and
//! topologies are rebuilt through the restore path ([`super::restore`]), so
//! a malformed input yields a [`FormatError`], never a panic.
//!
//! The decoder reads the container's chunks in their one fixed order. It
//! skips unknown ancillary chunks wherever they stand, and the trailing
//! bytes of known chunks and entries.

use crate::provenance::{SourcedStructure, SourcedStructureSet};
use std::io::{ErrorKind, Read};
use std::num::{NonZeroU16, NonZeroU32};
use std::sync::Arc;

use super::chunks::{self, Tag, GEOM, GEXT, KEND, KNOWN, MAX_BLOCK_BYTES, PROV, SSET, TOPO};
use super::encode::ABSENT_STRING;
use super::restore::{self, ChainParts, ResidueParts, TopologyParts};
use super::{
    NativeKind, NativeObject, NativeReadErrorKind, NativeReadOptions, NATIVE_FORMAT_OLDEST,
    NATIVE_FORMAT_VERSION, NATIVE_MAGIC, PRE_RELEASE_MAGIC,
};
use crate::crc32::Crc32;
use crate::diagnostics::{DiagnosticKind, Format, FormatError, LimitExceeded, Resource};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::molecule::{
    AlleneStereo, Atom, AtomRadical, AxisOrientation, AxisStereo, Bond, BondOrder,
    DoubleBondOrientation, DoubleBondStereo, Element, ImplicitHydrogens, StereoCarrier,
    StereoElementId, StereoElementKind, StereoGroup, StereoGroupKind, TetrahedralOrientation,
    TetrahedralStereo,
};
use crate::properties::{
    OwnerProperties, Period, PropertyColumn, PropertyKey, PropertyTable, PropertyUnit,
    PropertyValue, RawPropertyTable,
};
use crate::structure::{
    Forces, Geometry, GeometryProperties, Order, Periods, Positions, Structure, StructureSet,
    StructureSetDescription, TimeAxis, Velocities,
};
use crate::topology::{
    AtomIndex, BondIndex, ChainIndex, ResidueIndex, ResidueLabels, Topology, TopologyProperties,
};

mod provenance;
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
        NativeKind::Topology => NativeObject::Topology(decoder.topology()?),
        NativeKind::Structure => {
            let structure = decoder.structure()?;
            if decoder.peek()? == PROV {
                let atoms = structure.topology().atom_count();
                let provenance = decoder.chunk(PROV, |decoder| decoder.provenance(atoms))?;
                NativeObject::SourcedStructure(Box::new(SourcedStructure {
                    structure,
                    provenance,
                }))
            } else {
                NativeObject::Structure(structure)
            }
        }
        NativeKind::StructureSet => decoder.structure_set()?,
        NativeKind::SourcedStructure | NativeKind::SourcedStructureSet => {
            unreachable!("header codes name kinds without provenance")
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

    // Input.

    /// Reads `buffer.len()` input bytes, as they stand, into the checksum.
    fn raw_fill(&mut self, buffer: &mut [u8]) -> Result<()> {
        let end = usize::try_from(self.offset)
            .ok()
            .and_then(|offset| offset.checked_add(buffer.len()));
        let max = self.options.max_input_bytes();
        if end.is_none_or(|end| end > max) {
            return Err(self.limit(Resource::InputBytes, max, end.unwrap_or(usize::MAX)));
        }
        if let Err(error) = self.source.read_exact(buffer) {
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
                    .with_format_detail(NativeReadErrorKind::Chunk { tag }));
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
                .with_format_detail(NativeReadErrorKind::PreRelease));
        }
        if magic != NATIVE_MAGIC {
            return Err(self
                .error(
                    DiagnosticKind::Syntax,
                    "The input does not start with the native format's magic bytes.",
                )
                .with_format_detail(NativeReadErrorKind::Magic));
        }
        let version = u32::from_le_bytes(self.raw_array()?);
        if version == 0 {
            return Err(
                self.invalid("The input states native format version 0, which is no version.")
            );
        }
        let detail = NativeReadErrorKind::Version {
            found: version,
            oldest: NATIVE_FORMAT_OLDEST,
            newest: NATIVE_FORMAT_VERSION,
        };
        if version < NATIVE_FORMAT_OLDEST {
            return Err(self
                .error(
                    DiagnosticKind::Unsupported,
                    format!(
                        "The input is in native format version {version}, which this Kekule no \
                         longer reads. Write it again with the Kekule that wrote it, in another \
                         format."
                    ),
                )
                .with_format_detail(detail));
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
                .with_format_detail(detail));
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
                .with_format_detail(NativeReadErrorKind::Checksum { stored, computed }));
        }
        Ok(())
    }

    // Topology.

    /// A topology's `TOPO` chunk.
    fn topology(&mut self) -> Result<Topology> {
        self.chunk(TOPO, Self::topology_record)
    }

    /// The `TOPO` record, restored.
    fn topology_record(&mut self) -> Result<Topology> {
        let atoms = self.atom_columns()?;
        let atom_count = atoms.len();
        let bonds = self.bond_columns()?;
        let bond_count = bonds.len();
        let (stereo, groups) = self.stereo(atom_count.saturating_add(bond_count))?;
        let chains = self.chains()?;
        let residues = self.residues()?;
        let in_residue = self.bits(atom_count)?;
        let atom_residues = self.present(&in_residue, |raw| {
            ResidueIndex::new(u32::from_le_bytes(raw))
        })?;
        let label_names = self.string_column(atom_count, false)?;
        let author_names = self.string_column(atom_count, false)?;
        let mut properties = TopologyProperties::default();
        *properties.owner_mut() = self.owner()?;
        *properties.atoms_mut() = self.table(atom_count)?;
        *properties.bonds_mut() = self.table(bond_count)?;
        *properties.chains_mut() = self.table(chains.len())?;
        *properties.residues_mut() = self.table(residues.len())?;
        restore::topology(TopologyParts {
            atoms,
            bonds,
            stereo,
            groups,
            chains,
            residues,
            atom_residues,
            label_names: label_names.entries().collect(),
            author_names: author_names.entries().collect(),
            properties,
        })
        .map_err(|violation| {
            self.rejected(violation.kind(), "The stored topology is not valid.")
                .with_source(violation)
        })
    }

    /// The atom columns.
    fn atom_columns(&mut self) -> Result<Vec<Atom>> {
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
        Ok(atoms)
    }

    /// The bond columns. Restore rejects endpoints past the atoms.
    fn bond_columns(&mut self) -> Result<Vec<Bond>> {
        let bond_count = self.count(self.options.max_bonds(), Resource::Bonds)?;
        let first = self.u32_array(bond_count)?;
        let second = self.u32_array(bond_count)?;
        let orders = self.u8_array(bond_count)?;
        let mut bonds = Vec::with_capacity(bond_count);
        for index in 0..bond_count {
            let order = bond_order(orders[index]).ok_or_else(|| {
                self.invalid(format!(
                    "Bond {index} has order code {}, which is unknown.",
                    orders[index]
                ))
            })?;
            bonds.push(Bond::new(
                AtomIndex::new(first[index]),
                AtomIndex::new(second[index]),
                order,
            ));
        }
        Ok(bonds)
    }

    /// The stereo elements, at most `limit`, and the stereo groups.
    fn stereo(&mut self, limit: usize) -> Result<(Vec<StereoElementKind>, Vec<StereoGroup>)> {
        let element_count = self.count(limit, Resource::Values)?;
        let mut stereo = Vec::with_capacity(element_count.min(CHUNK_BYTES));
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
            groups.push(StereoGroup::new(kind, members));
        }
        Ok((stereo, groups))
    }

    /// The chains: their label and author identifiers.
    fn chains(&mut self) -> Result<Vec<ChainParts>> {
        let count = self.count(self.options.max_items(), Resource::Residues)?;
        let labels = self.strings(count, true)?;
        let authors = self.strings(count, false)?;
        Ok(labels
            .into_iter()
            .zip(authors)
            .map(|(label_id, author_id)| ChainParts {
                label_id: label_id.unwrap_or_default(),
                author_id,
            })
            .collect())
    }

    /// The residues: each one's chain and labels.
    fn residues(&mut self) -> Result<Vec<ResidueParts>> {
        let count = self.count(self.options.max_items(), Resource::Residues)?;
        let chains = self.u32_array(count)?;
        let names = self.string_column(count, true)?;
        let label_comp_ids = self.string_column(count, false)?;
        let author_comp_ids = self.string_column(count, false)?;
        let has_label_seq = self.bits(count)?;
        let label_seq_ids = self.present(&has_label_seq, i32::from_le_bytes)?;
        let author_seq_ids = self.string_column(count, false)?;
        let insertion_codes = self.string_column(count, false)?;
        // Residues of copies of one chain, and of one kind in many chains,
        // share their labels.
        let columns = [
            names,
            label_comp_ids,
            author_comp_ids,
            author_seq_ids,
            insertion_codes,
        ];
        let (keys, labels) = distinct_rows(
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
        Ok(chains
            .into_iter()
            .zip(keys)
            .map(|(chain, key)| ResidueParts {
                chain: ChainIndex::new(chain),
                labels: labels[key as usize].clone(),
            })
            .collect())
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
            0 => Ok(StereoCarrier::Atom(AtomIndex::new(self.u32()?))),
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
                let center = AtomIndex::new(self.u32()?);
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
                let bond = BondIndex::new(self.u32()?);
                let left = AtomIndex::new(self.u32()?);
                let right = AtomIndex::new(self.u32()?);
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
                let axis = BondIndex::new(self.u32()?);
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
                let center = AtomIndex::new(self.u32()?);
                let left = AtomIndex::new(self.u32()?);
                let right = AtomIndex::new(self.u32()?);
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

    // Properties.

    fn unit(&mut self) -> Result<PropertyUnit> {
        self.entry(Self::unit_fields)
    }

    fn unit_fields(&mut self) -> Result<PropertyUnit> {
        let symbol = self.str()?;
        PropertyUnit::from_symbol(&symbol)
            .ok_or_else(|| self.invalid(format!("The stored unit {symbol:?} is unknown.")))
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
        Positions::from_nm(points).map_err(|error| {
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
        PeriodicCell::new(vectors, [axes & 1 != 0, axes & 2 != 0, axes & 4 != 0])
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
            Some(Velocities::new(values).map_err(|error| self.structure_error(error))?)
        } else {
            None
        };
        let forces = if self.tag("forces")? {
            let values = self.vectors(atoms)?;
            Some(Forces::new(values).map_err(|error| self.structure_error(error))?)
        } else {
            None
        };
        let cell = match cell {
            Some(cell) if self.more()? => {
                let origin = self.points(1)?[0];
                Some(cell.with_origin(origin).map_err(|error| {
                    self.invalid("The stored cell origin is not valid.")
                        .with_source(error)
                })?)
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
            .set_b_factors(b_factors)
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
    /// or its geometries and, optionally, one provenance per geometry.
    fn structure_set(&mut self) -> Result<NativeObject> {
        let topology = Arc::new(self.topology()?);
        let head = self.chunk(SSET, Self::set_record)?;
        if self.peek()? == GEXT {
            if head.provenance {
                return Err(self.invalid("A structure set description states provenance."));
            }
            self.chunk(GEXT, |_| Ok(()))?;
            let description = StructureSetDescription::new(topology, head.count)
                .with_properties(head.owner)
                .with_order(head.order)
                .and_then(|description| description.with_columns(head.columns))
                .and_then(|description| {
                    description.with_periods(Periods::from_entries(head.periods))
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
        for (key, period) in head.periods {
            set.set_period(key, Some(period))
                .map_err(|error| self.structure_error(error))?;
        }
        if !head.provenance {
            return Ok(NativeObject::StructureSet(set));
        }
        let atoms = set.topology().atom_count();
        let mut provenance = Vec::with_capacity(set.len().min(CHUNK_BYTES));
        for _ in 0..set.len() {
            provenance.push(self.chunk(PROV, |decoder| decoder.provenance(atoms))?);
        }
        Ok(NativeObject::SourcedStructureSet(Box::new(
            SourcedStructureSet { set, provenance },
        )))
    }

    /// The fields of an `SSET` chunk.
    fn set_record(&mut self) -> Result<SetRecord> {
        let owner = self.owner()?;
        let count = self.count(self.options.max_items(), Resource::Records)?;
        let order = self.order(count)?;
        let columns = PropertyTable::from_raw(self.table(count)?);
        let provenance = self.bool()?;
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
            provenance,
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
            let period = Period::new(min, max, unit).map_err(|error| {
                self.invalid("A stored column period is not valid.")
                    .with_source(error)
            })?;
            periods.push((key, period));
        }
        Ok(periods)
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
                let axis =
                    TimeAxis::new(times, steps).map_err(|error| self.structure_error(error))?;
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
}

/// The fields of an `SSET` chunk.
struct SetRecord {
    owner: OwnerProperties,
    count: usize,
    order: Option<Order>,
    columns: PropertyTable<crate::structure::GeometryIndex>,
    /// Whether one provenance per geometry follows the geometries.
    provenance: bool,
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
