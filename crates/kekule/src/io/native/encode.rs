//! Native encoder: one object to a `Write` sink, chunk by chunk, through a
//! bounded staging buffer.

use crate::provenance::StructureProvenance;
use std::io::Write;

use super::chunks::{Tag, BLOCK_BYTES, GEOM, GEXT, KEND, PROV, SSET, TOPO};
use super::{
    NativeContent, NativeKind, NativeSource, NativeWriteOptions, NATIVE_FORMAT_VERSION,
    NATIVE_MAGIC,
};
use crate::crc32::Crc32;
use crate::diagnostics::{counted, DiagnosticKind, Format, FormatError};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::molecule::{
    AtomRadical, AxisOrientation, BondOrder, DoubleBondOrientation, ImplicitHydrogens,
    StereoCarrier, StereoElementKind, StereoGroupKind, TetrahedralOrientation,
};
use crate::properties::{
    OwnerProperties, Period, PropertyColumn, PropertyKey, PropertyRow, PropertyTable, PropertyUnit,
    PropertyValue,
};
use crate::structure::{
    Geometry, GeometryIndex, GeometryProperties, GeometryView, Order, Structure, StructureSet,
    StructureSetDescription,
};

use crate::topology::Topology;

mod provenance;

/// The most bytes the staging buffer holds.
const BUFFER_BYTES: usize = 128 * 1024;

/// Closed output reaches the sink once this many bytes are staged at the end
/// of a chunk, and whenever a block fills. Below it, staged bytes, a chunk's
/// tag, block length, and terminator, and one full block fit in
/// [`BUFFER_BYTES`].
const STAGE_BYTES: usize = BUFFER_BYTES - BLOCK_BYTES - 12;

pub(super) const ABSENT_STRING: u32 = u32::MAX;

pub(crate) fn write_native_to<'a>(
    writer: &mut impl Write,
    source: impl Into<NativeSource<'a>>,
    options: NativeWriteOptions,
) -> Result {
    // The writer has no options yet; a new one is read here.
    let NativeWriteOptions {} = options;
    let source = source.into();
    if let NativeContent::StructureSet(set) | NativeContent::SourcedStructureSet(set, _) =
        &source.content
    {
        if !set.is_in_memory() {
            return Err(FormatError::write(
                Format::Native,
                DiagnosticKind::Unsupported,
                "The structure set needs its geometries in memory.",
            ));
        }
    }
    let provenance = match source.content {
        NativeContent::SourcedStructureSet(set, provenance) => Some((set.len(), provenance)),
        _ => None,
    };
    if let Some((geometries, provenance)) = provenance {
        if provenance.len() != geometries {
            return Err(FormatError::write(
                Format::Native,
                DiagnosticKind::Inconsistent,
                format!(
                    "The structure set has {} and {}. Give one record per geometry.",
                    counted(geometries, "geometry", "geometries"),
                    counted(provenance.len(), "provenance record", "provenance records"),
                ),
            ));
        }
    }
    let mut encoder = Encoder {
        sink: writer,
        buffer: Vec::with_capacity(BUFFER_BYTES),
        crc: Crc32::new(),
        block: None,
        entry: None,
        spare_entry: Vec::new(),
        written: 0,
    };
    encoder.header(source.kind())?;
    match source.content {
        NativeContent::Topology(topology) => encoder.topology(topology)?,
        NativeContent::Structure(structure) => encoder.structure(structure)?,
        NativeContent::SourcedStructure(structure, provenance) => {
            encoder.structure(structure)?;
            encoder.provenance(provenance)?;
        }
        NativeContent::StructureSet(set) => encoder.structure_set(set, false)?,
        NativeContent::SourcedStructureSet(set, provenance) => {
            encoder.structure_set(set, true)?;
            for provenance in provenance {
                encoder.provenance(provenance)?;
            }
        }
        NativeContent::StructureSetDescription(description) => {
            encoder.structure_set_head(SetHead::of_description(description))?;
            encoder.chunk(GEXT, |_| Ok(()))?;
        }
    }
    encoder.finish()
}

/// What a structure set record states about its set besides the
/// geometries.
struct SetHead<'a> {
    topology: &'a Topology,
    properties: &'a OwnerProperties,
    geometry_count: usize,
    order: Option<&'a Order>,
    columns: &'a PropertyTable<GeometryIndex>,
    /// Whether one provenance per geometry follows the geometries.
    provenance: bool,
    periods: &'a [(PropertyKey, Period)],
}

impl<'a> SetHead<'a> {
    fn of_set(set: &'a StructureSet, provenance: bool) -> Self {
        Self {
            topology: set.topology(),
            properties: set.properties(),
            geometry_count: set.len(),
            order: set.order(),
            columns: set.columns(),
            provenance,
            periods: set.periods(),
        }
    }

    fn of_description(description: &'a StructureSetDescription) -> Self {
        Self {
            topology: description.topology(),
            properties: description.properties(),
            geometry_count: description.geometry_count(),
            order: description.order(),
            columns: description.columns(),
            provenance: false,
            periods: description.periods(),
        }
    }
}

pub(crate) fn write_native<'a>(
    source: impl Into<NativeSource<'a>>,
    options: NativeWriteOptions,
) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    write_native_to(&mut bytes, source, options)?;
    Ok(bytes)
}

/// The encoder's output passes through `buffer`, which holds closed bytes
/// and, inside a chunk, the open block: its length field at `block`, then
/// its payload. A block closes when it holds [`BLOCK_BYTES`] and more payload
/// follows, so block boundaries depend on the payload alone.
struct Encoder<'w, W: Write> {
    sink: &'w mut W,
    buffer: Vec<u8>,
    crc: Crc32,
    /// The position in `buffer` of the open block's length field, inside a
    /// chunk.
    block: Option<usize>,
    /// The payload of an open entry, written with its length when the entry
    /// closes. Buffered entries do not nest; a sized entry needs no buffer.
    entry: Option<Vec<u8>>,
    /// Storage of a closed entry, reused by the next.
    spare_entry: Vec<u8>,
    /// Payload bytes written so far, to check sized entries.
    written: usize,
}

fn unrepresentable(message: impl Into<String>) -> FormatError {
    FormatError::write(Format::Native, DiagnosticKind::Unsupported, message)
}

/// The payload length of the entry of `unit`: its symbol.
fn unit_length(unit: PropertyUnit) -> usize {
    4 + unit.symbol().len()
}

/// The stored length of `value`, which must be below [`ABSENT_STRING`].
fn string_length(value: &str) -> Result<u32> {
    u32::try_from(value.len())
        .ok()
        .filter(|&len| len != ABSENT_STRING)
        .ok_or_else(|| unrepresentable("A string is too long for the native format."))
}

type Result<T = ()> = std::result::Result<T, FormatError>;

impl<W: Write> Encoder<'_, W> {
    // Framing.

    fn flush_stage(&mut self) -> Result {
        self.crc.update(&self.buffer);
        self.sink
            .write_all(&self.buffer)
            .map_err(|error| FormatError::sink(Format::Native, error))?;
        self.buffer.clear();
        Ok(())
    }

    /// Writes `bytes` to the open entry, to the open chunk's blocks, or, for
    /// the header and end marker, as they are.
    fn bytes(&mut self, bytes: &[u8]) -> Result {
        self.written += bytes.len();
        if let Some(entry) = &mut self.entry {
            entry.extend_from_slice(bytes);
            return Ok(());
        }
        let Some(start) = self.block else {
            self.buffer.extend_from_slice(bytes);
            return Ok(());
        };
        let room = BLOCK_BYTES - (self.buffer.len() - start - 4);
        if bytes.len() <= room {
            self.buffer.extend_from_slice(bytes);
            return Ok(());
        }
        let (head, mut rest) = bytes.split_at(room);
        self.buffer.extend_from_slice(head);
        while !rest.is_empty() {
            self.next_block()?;
            let (head, tail) = rest.split_at(rest.len().min(BLOCK_BYTES));
            self.buffer.extend_from_slice(head);
            rest = tail;
        }
        Ok(())
    }

    /// Closes the full open block, sends everything staged to the sink, and
    /// opens the next block.
    fn next_block(&mut self) -> Result {
        let start = self.block.expect("a block is open");
        self.buffer[start..start + 4].copy_from_slice(&(BLOCK_BYTES as u32).to_le_bytes());
        self.flush_stage()?;
        self.block = Some(0);
        self.buffer.extend_from_slice(&[0; 4]);
        Ok(())
    }

    /// Writes one chunk: its tag, the payload `write` writes in blocks, and
    /// the terminator.
    fn chunk(&mut self, tag: Tag, write: impl FnOnce(&mut Self) -> Result) -> Result {
        debug_assert!(self.block.is_none(), "chunks do not nest");
        self.buffer.extend_from_slice(&tag);
        self.block = Some(self.buffer.len());
        self.buffer.extend_from_slice(&[0; 4]);
        write(self)?;
        let start = self.block.take().expect("the chunk's block is open");
        let used = self.buffer.len() - start - 4;
        if used == 0 {
            // Only an empty chunk leaves its first block empty.
            self.buffer.truncate(start);
        } else {
            self.buffer[start..start + 4].copy_from_slice(&(used as u32).to_le_bytes());
        }
        self.buffer.extend_from_slice(&[0; 4]);
        if self.buffer.len() >= STAGE_BYTES {
            self.flush_stage()?;
        }
        Ok(())
    }

    /// Writes one entry: the length of what `write` writes, then those
    /// bytes.
    fn entry(&mut self, write: impl FnOnce(&mut Self) -> Result) -> Result {
        debug_assert!(self.entry.is_none(), "entries do not nest");
        self.entry = Some(std::mem::take(&mut self.spare_entry));
        let written = write(self);
        let mut payload = self.entry.take().expect("the entry is open");
        written?;
        let length = u32::try_from(payload.len())
            .map_err(|_| unrepresentable("An entry is too long for the native format."))?;
        self.u32(length)?;
        self.bytes(&payload)?;
        payload.clear();
        self.spare_entry = payload;
        Ok(())
    }

    /// Writes an entry whose payload, which `write` writes, is `length`
    /// bytes long. The payload is not buffered, so sized entries nest and may
    /// be large.
    fn sized(&mut self, length: usize, write: impl FnOnce(&mut Self) -> Result) -> Result {
        let stated = u32::try_from(length)
            .map_err(|_| unrepresentable("An entry is too long for the native format."))?;
        self.u32(stated)?;
        let start = self.written;
        write(self)?;
        debug_assert_eq!(
            self.written - start,
            length,
            "a sized entry states its length"
        );
        Ok(())
    }

    // Primitives.

    /// Writes one record of `N` bytes.
    fn record<const N: usize>(&mut self, record: [u8; N]) -> Result {
        self.bytes(&record)
    }

    /// Writes each record of `records` in order.
    fn records<const N: usize>(&mut self, records: impl IntoIterator<Item = [u8; N]>) -> Result {
        for record in records {
            self.record(record)?;
        }
        Ok(())
    }

    fn u8(&mut self, value: u8) -> Result {
        self.bytes(&[value])
    }

    fn u32(&mut self, value: u32) -> Result {
        self.bytes(&value.to_le_bytes())
    }

    fn u64(&mut self, value: u64) -> Result {
        self.bytes(&value.to_le_bytes())
    }

    fn i32(&mut self, value: i32) -> Result {
        self.bytes(&value.to_le_bytes())
    }

    fn i64(&mut self, value: i64) -> Result {
        self.bytes(&value.to_le_bytes())
    }

    fn f64(&mut self, value: f64) -> Result {
        self.bytes(&value.to_bits().to_le_bytes())
    }

    fn bool(&mut self, value: bool) -> Result {
        self.u8(u8::from(value))
    }

    fn count(&mut self, count: usize) -> Result {
        let count = u32::try_from(count).map_err(|_| {
            unrepresentable(format!(
                "The count {count} exceeds the native maximum of 4,294,967,295."
            ))
        })?;
        self.u32(count)
    }

    fn str(&mut self, value: &str) -> Result {
        self.u32(string_length(value)?)?;
        self.bytes(value.as_bytes())
    }

    fn opt_str(&mut self, value: Option<&str>) -> Result {
        match value {
            Some(value) => self.str(value),
            None => self.u32(ABSENT_STRING),
        }
    }

    fn bits(&mut self, flags: impl Iterator<Item = bool>) -> Result {
        let mut byte = 0u8;
        let mut filled = 0;
        for flag in flags {
            byte |= u8::from(flag) << filled;
            filled += 1;
            if filled == 8 {
                self.u8(byte)?;
                byte = 0;
                filled = 0;
            }
        }
        if filled > 0 {
            self.u8(byte)?;
        }
        Ok(())
    }

    /// A string column: every length (absent strings as [`ABSENT_STRING`]),
    /// then every present string's bytes.
    fn strings<'s, I: Iterator<Item = Option<&'s str>>>(
        &mut self,
        values: impl Fn() -> I,
    ) -> Result {
        for value in values() {
            let length = value.map_or(Ok(ABSENT_STRING), string_length)?;
            self.record(length.to_le_bytes())?;
        }
        for value in values().flatten() {
            self.bytes(value.as_bytes())?;
        }
        Ok(())
    }

    /// A column of ID lists: every length, then every list's IDs.
    fn lists<L: ExactSizeIterator<Item = u32>, I: Iterator<Item = L>>(
        &mut self,
        lists: impl Fn() -> I,
    ) -> Result {
        for list in lists() {
            self.count(list.len())?;
        }
        self.records(lists().flatten().map(u32::to_le_bytes))
    }

    fn header(&mut self, kind: NativeKind) -> Result {
        self.bytes(&NATIVE_MAGIC)?;
        self.u32(NATIVE_FORMAT_VERSION)?;
        self.u8(kind.code())
    }

    fn finish(mut self) -> Result {
        self.bytes(&KEND)?;
        self.flush_stage()?;
        let crc = self.crc.finish();
        self.sink
            .write_all(&crc.to_le_bytes())
            .map_err(|error| FormatError::sink(Format::Native, error))
    }

    // Topology.

    /// A topology's `TOPO` chunk.
    fn topology(&mut self, topology: &Topology) -> Result {
        self.chunk(TOPO, |e| e.topology_record(topology))
    }

    /// The `TOPO` record: atoms, bonds, stereo, hierarchy, and properties,
    /// each as columns in index order.
    fn topology_record(&mut self, topology: &Topology) -> Result {
        self.atom_columns(topology)?;
        self.bond_columns(topology)?;
        self.stereo(topology)?;
        self.hierarchy(topology)?;
        let properties = topology.properties();
        self.owner(properties.owner())?;
        self.table(properties.atoms())?;
        self.table(properties.bonds())?;
        self.table(properties.chains())?;
        self.table(properties.residues())
    }

    fn atom_columns(&mut self, topology: &Topology) -> Result {
        let atoms = || topology.atoms().map(|(_, atom)| atom);
        self.count(topology.atom_count())?;
        self.records(atoms().map(|atom| [atom.element().atomic_number()]))?;
        self.records(atoms().map(|atom| {
            atom.isotope()
                .map_or(0, |isotope| isotope.get())
                .to_le_bytes()
        }))?;
        self.records(atoms().map(|atom| atom.formal_charge().to_le_bytes()))?;
        let radicals = || atoms().map(|atom| atom.radical().map_or((0, 0), radical_codes));
        self.records(radicals().map(|(electrons, _)| [electrons]))?;
        self.records(radicals().map(|(_, spin)| [spin]))?;
        let hydrogens = || {
            atoms().map(|atom| match atom.hydrogens() {
                ImplicitHydrogens::Inferred => (0, 0),
                ImplicitHydrogens::Fixed(count) => (1, count),
            })
        };
        self.records(hydrogens().map(|(kind, _)| [kind]))?;
        self.records(hydrogens().map(|(_, count)| [count]))?;
        self.records(atoms().map(|atom| atom.atom_map().map_or(0, |map| map.get()).to_le_bytes()))
    }

    fn bond_columns(&mut self, topology: &Topology) -> Result {
        let bonds = || topology.bonds().map(|(_, bond)| bond);
        self.count(topology.bond_count())?;
        self.records(bonds().map(|bond| bond.a().raw().to_le_bytes()))?;
        self.records(bonds().map(|bond| bond.b().raw().to_le_bytes()))?;
        self.records(bonds().map(|bond| [bond_order_code(bond.order)]))
    }

    /// Stereo elements, each a kind code and an entry, then stereo groups:
    /// their kinds and member lists.
    fn stereo(&mut self, topology: &Topology) -> Result {
        self.count(topology.stereo_elements().len())?;
        for (_, element) in topology.stereo_elements() {
            self.stereo_element(&element.kind)?;
        }
        let groups = || topology.stereo_groups().map(|(_, group)| group);
        self.count(groups().len())?;
        self.records(groups().map(|group| [group_kind_code(group.kind)]))?;
        self.lists(|| groups().map(|group| group.members.iter().map(|member| member.raw())))
    }

    /// Chains, residues in index order with their chains, then each atom's
    /// residue and its label and author names.
    fn hierarchy(&mut self, topology: &Topology) -> Result {
        let chains = || topology.chains();
        self.count(chains().len())?;
        self.strings(|| chains().map(|chain| Some(chain.label_id())))?;
        self.strings(|| chains().map(|chain| chain.author_id()))?;
        let residues = || topology.residues();
        self.count(residues().len())?;
        self.records(residues().map(|residue| residue.chain().index().raw().to_le_bytes()))?;
        self.strings(|| residues().map(|residue| Some(residue.name())))?;
        self.strings(|| residues().map(|residue| residue.label_comp_id()))?;
        self.strings(|| residues().map(|residue| residue.author_comp_id()))?;
        self.bits(residues().map(|residue| residue.label_seq_id().is_some()))?;
        self.records(
            residues()
                .filter_map(|residue| residue.label_seq_id())
                .map(i32::to_le_bytes),
        )?;
        self.strings(|| residues().map(|residue| residue.author_seq_id()))?;
        self.strings(|| residues().map(|residue| residue.insertion_code()))?;
        let atoms = || topology.atom_ids();
        self.bits(atoms().map(|atom| topology.residue_of(atom).is_some()))?;
        self.records(
            atoms()
                .filter_map(|atom| topology.residue_of(atom))
                .map(|residue| residue.index().raw().to_le_bytes()),
        )?;
        self.strings(|| atoms().map(|atom| topology.label_atom_name(atom)))?;
        self.strings(|| atoms().map(|atom| topology.author_atom_name(atom)))
    }

    fn carrier(&mut self, carrier: StereoCarrier) -> Result {
        match carrier {
            StereoCarrier::Atom(atom) => {
                self.u8(0)?;
                self.u32(atom.raw())
            }
            StereoCarrier::ImplicitHydrogen => self.u8(1),
            StereoCarrier::ImplicitLonePair => self.u8(2),
        }
    }

    fn stereo_element(&mut self, kind: &StereoElementKind) -> Result {
        match kind {
            StereoElementKind::Tetrahedral(stereo) => {
                self.u8(0)?;
                self.entry(|e| {
                    e.u32(stereo.center.raw())?;
                    for carrier in stereo.carriers {
                        e.carrier(carrier)?;
                    }
                    e.u8(match stereo.orientation {
                        None => 0,
                        Some(TetrahedralOrientation::Clockwise) => 1,
                        Some(TetrahedralOrientation::CounterClockwise) => 2,
                    })
                })
            }
            StereoElementKind::DoubleBond(stereo) => {
                self.u8(1)?;
                self.entry(|e| {
                    e.u32(stereo.bond.raw())?;
                    e.u32(stereo.left.raw())?;
                    e.u32(stereo.right.raw())?;
                    e.carrier(stereo.left_carrier)?;
                    e.carrier(stereo.right_carrier)?;
                    e.u8(match stereo.orientation {
                        None => 0,
                        Some(DoubleBondOrientation::Together) => 1,
                        Some(DoubleBondOrientation::Opposite) => 2,
                    })
                })
            }
            StereoElementKind::Allene(stereo) => {
                self.u8(3)?;
                self.entry(|e| {
                    e.u32(stereo.center.raw())?;
                    e.u32(stereo.left.raw())?;
                    e.u32(stereo.right.raw())?;
                    e.carrier(stereo.left_carrier)?;
                    e.carrier(stereo.right_carrier)?;
                    e.u8(match stereo.orientation {
                        None => 0,
                        Some(AxisOrientation::Clockwise) => 1,
                        Some(AxisOrientation::CounterClockwise) => 2,
                    })
                })
            }
            StereoElementKind::Axis(stereo) => {
                self.u8(2)?;
                self.entry(|e| {
                    e.u32(stereo.axis.raw())?;
                    for carrier in stereo.carriers {
                        e.carrier(carrier)?;
                    }
                    e.u8(match stereo.orientation {
                        None => 0,
                        Some(AxisOrientation::Clockwise) => 1,
                        Some(AxisOrientation::CounterClockwise) => 2,
                    })
                })
            }
        }
    }

    // Properties.

    /// A unit as an entry: its symbol.
    fn unit(&mut self, unit: PropertyUnit) -> Result {
        self.sized(unit_length(unit), |e| e.str(unit.symbol()))
    }

    /// Owner values: each a key, a type, and the value as an entry.
    fn owner(&mut self, owner: &OwnerProperties) -> Result {
        self.count(owner.len())?;
        for (key, value) in owner.iter() {
            self.str(key.as_str())?;
            let (code, length) = match value {
                PropertyValue::Bool(_) => (0, 1),
                PropertyValue::Int(_) => (1, 8),
                PropertyValue::Real { unit, .. } => (2, 12 + unit_length(*unit)),
                PropertyValue::String(value) => (3, 4 + value.len()),
            };
            self.u8(code)?;
            self.sized(length, |e| match value {
                PropertyValue::Bool(value) => e.bool(*value),
                PropertyValue::Int(value) => e.i64(*value),
                PropertyValue::Real { value, unit } => {
                    e.f64(*value)?;
                    e.unit(*unit)
                }
                PropertyValue::String(value) => e.str(value),
            })?;
        }
        Ok(())
    }

    /// A property table: its rows, then each column as a key, a type, and
    /// the column as an entry.
    fn table<R: PropertyRow>(&mut self, table: &PropertyTable<R>) -> Result {
        let rows = table.len();
        self.count(rows)?;
        self.count(table.iter().len())?;
        let flags = rows.div_ceil(8);
        for (key, column) in table.iter() {
            self.str(key.as_str())?;
            let (code, length) = match column {
                PropertyColumn::Bool(values) => (0, flags + values.iter().flatten().count()),
                PropertyColumn::Int(values) => (1, flags + 8 * values.iter().flatten().count()),
                PropertyColumn::Real { unit, values } => (
                    2,
                    4 + unit_length(*unit) + flags + 8 * values.iter().flatten().count(),
                ),
                PropertyColumn::String(values) => (
                    3,
                    flags
                        + values
                            .iter()
                            .flatten()
                            .map(|value| 4 + value.len())
                            .sum::<usize>(),
                ),
            };
            self.u8(code)?;
            self.sized(length, |e| match column {
                PropertyColumn::Bool(values) => {
                    e.bits(values.iter().map(Option::is_some))?;
                    for value in values.iter().flatten() {
                        e.bool(*value)?;
                    }
                    Ok(())
                }
                PropertyColumn::Int(values) => {
                    e.bits(values.iter().map(Option::is_some))?;
                    e.records(values.iter().flatten().map(|value| value.to_le_bytes()))
                }
                PropertyColumn::Real { unit, values } => {
                    e.unit(*unit)?;
                    e.bits(values.iter().map(Option::is_some))?;
                    e.records(values.iter().flatten().map(|value| value.to_le_bytes()))
                }
                PropertyColumn::String(values) => {
                    e.bits(values.iter().map(Option::is_some))?;
                    for value in values.iter().flatten() {
                        e.str(value)?;
                    }
                    Ok(())
                }
            })?;
        }
        Ok(())
    }

    // Structures.

    fn points(&mut self, points: &[Point3]) -> Result {
        self.records(points.iter().map(|point| xyz(point.x, point.y, point.z)))
    }

    fn vectors(&mut self, vectors: &[Vector3]) -> Result {
        self.records(
            vectors
                .iter()
                .map(|vector| xyz(vector.x, vector.y, vector.z)),
        )
    }

    fn cell(&mut self, cell: Option<&PeriodicCell>) -> Result {
        let Some(cell) = cell else {
            return self.u8(0);
        };
        self.u8(1)?;
        self.vectors(&cell.vectors())?;
        let axes = cell.periodic_axes();
        self.u8(u8::from(axes[0]) | (u8::from(axes[1]) << 1) | (u8::from(axes[2]) << 2))
    }

    fn scalars(&mut self, values: Option<&[Option<f64>]>) -> Result {
        let Some(values) = values else {
            return self.u8(0);
        };
        self.u8(1)?;
        self.bits(values.iter().map(Option::is_some))?;
        self.records(values.iter().flatten().map(|value| value.to_le_bytes()))
    }

    fn geometry_properties(&mut self, properties: &GeometryProperties) -> Result {
        self.owner(properties.owner())?;
        self.table(properties.atoms())?;
        self.table(properties.bonds())
    }

    fn structure(&mut self, structure: &Structure) -> Result {
        self.topology(structure.topology())?;
        self.chunk(GEOM, |e| e.geometry(structure))
    }

    /// One geometry: its positions, cell, site values, properties,
    /// velocities, forces, and its cell's origin when that is not the
    /// coordinate origin.
    fn geometry(&mut self, geometry: &Geometry) -> Result {
        self.points(geometry.positions().values())?;
        self.cell(geometry.cell())?;
        self.scalars(geometry.occupancies())?;
        self.scalars(geometry.b_factors())?;
        self.geometry_properties(geometry.properties())?;
        match geometry.velocities() {
            None => self.u8(0)?,
            Some(velocities) => {
                self.u8(1)?;
                self.vectors(velocities.values())?;
            }
        }
        match geometry.forces() {
            None => self.u8(0)?,
            Some(forces) => {
                self.u8(1)?;
                self.vectors(forces.values())?;
            }
        }
        // A trailing field, left out for a cell at the coordinate origin so
        // that such a geometry encodes as before the field existed.
        match geometry.cell().map(|cell| cell.origin()) {
            Some(origin)
                if [origin.x, origin.y, origin.z]
                    .iter()
                    .any(|v| v.to_bits() != 0) =>
            {
                self.points(&[origin])
            }
            _ => Ok(()),
        }
    }

    // Structure sets.

    fn structure_set(&mut self, set: &StructureSet, provenance: bool) -> Result {
        self.structure_set_head(SetHead::of_set(set, provenance))?;
        for geometry in set.iter().map(GeometryView::payload) {
            self.chunk(GEOM, |e| e.geometry(geometry))?;
        }
        Ok(())
    }

    /// A structure set's topology and its `SSET` chunk.
    fn structure_set_head(&mut self, head: SetHead<'_>) -> Result {
        self.topology(head.topology)?;
        self.chunk(SSET, |e| e.set_record(&head))
    }

    fn set_record(&mut self, head: &SetHead<'_>) -> Result {
        self.owner(head.properties)?;
        self.count(head.geometry_count)?;
        match head.order {
            None => self.u8(0)?,
            Some(Order::Time(axis)) => {
                self.u8(1)?;
                match axis.times() {
                    None => self.u8(0)?,
                    Some(times) => {
                        self.u8(1)?;
                        self.f64s(times)?;
                    }
                }
                match axis.steps() {
                    None => self.u8(0)?,
                    Some(steps) => {
                        self.u8(1)?;
                        self.records(steps.iter().map(|step| step.to_le_bytes()))?;
                    }
                }
            }
            Some(Order::Step(steps)) => {
                self.u8(2)?;
                self.records(steps.iter().map(|step| step.to_le_bytes()))?;
            }
            Some(Order::Coordinate { unit, values }) => {
                self.u8(3)?;
                self.unit(*unit)?;
                self.f64s(values)?;
            }
        }
        self.table(head.columns)?;
        self.bool(head.provenance)?;
        // A trailing field, left out without periods.
        if !head.periods.is_empty() {
            self.count(head.periods.len())?;
            for (key, period) in head.periods {
                self.str(key.as_str())?;
                self.unit(period.unit())?;
                self.f64(period.min())?;
                self.f64(period.max())?;
            }
        }
        Ok(())
    }

    fn f64s(&mut self, values: &[f64]) -> Result {
        self.records(values.iter().map(|value| value.to_le_bytes()))
    }

    /// The provenance of one structure as its `PROV` chunk.
    fn provenance(&mut self, provenance: &StructureProvenance) -> Result {
        self.chunk(PROV, |e| e.provenance_record(provenance))
    }
}

/// Three coordinates as one record.
fn xyz(x: f64, y: f64, z: f64) -> [u8; 24] {
    let mut record = [0; 24];
    record[..8].copy_from_slice(&x.to_le_bytes());
    record[8..16].copy_from_slice(&y.to_le_bytes());
    record[16..].copy_from_slice(&z.to_le_bytes());
    record
}

fn radical_codes(radical: AtomRadical) -> (u8, u8) {
    (
        radical.electron_count(),
        radical.spin_multiplicity().unwrap_or(0),
    )
}

fn bond_order_code(order: BondOrder) -> u8 {
    match order {
        BondOrder::Zero => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Dative => 5,
    }
}

fn group_kind_code(kind: StereoGroupKind) -> u8 {
    match kind {
        StereoGroupKind::Absolute => 0,
        StereoGroupKind::Relative => 1,
        StereoGroupKind::Racemic => 2,
        StereoGroupKind::And => 3,
        StereoGroupKind::Or => 4,
    }
}
