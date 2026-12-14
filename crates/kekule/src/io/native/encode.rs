//! Native encoder: one object to a `Write` sink, chunk by chunk, through a
//! bounded staging buffer.

use std::io::Write;

use super::chunks::{
    Tag, BLOCK_BYTES, CLST, GEOM, GEXT, KEND, MOLE, PARO, PCIP, PCNJ, PRES, PRNG, PVAL, REPT, SSET,
    TOPO, WGHT,
};
use super::crc::Crc32;
use super::{
    NativeContent, NativeKind, NativeSource, NativeWriteOptions, NATIVE_FORMAT_VERSION,
    NATIVE_MAGIC,
};
use crate::diagnostics::{counted, DiagnosticKind, Format, FormatError};
use crate::io::StructureInterpretationReport;
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::molecule::{
    AtomRadical, AxisOrientation, BondOrder, CipPerception, DoubleBondOrientation,
    ImplicitHydrogens, Molecule, StereoCarrier, StereoDescriptor, StereoElementKind,
    StereoGroupKind, TetrahedralOrientation,
};
use crate::perception::{
    aromaticity::AromaticityModel, conjugation::ConjugationModel, resonance::ResonanceModel,
    rings::RingBasisModel, valence::ValenceModel, valence::ValenceValidation, Perception,
};
use crate::properties::{
    GeometryProperties, OwnerProperties, Period, PropertyColumn, PropertyKey, PropertyRow,
    PropertyTable, PropertyValue,
};
use crate::structure::{
    Geometry, GeometryIndex, GeometryView, Order, Sampling, Structure, StructureSet,
    ThermodynamicState,
};

use super::StructureSetDescription;
use crate::clustering::Clustering;
use crate::statistics::{WeightSource, Weights};
use crate::topology::{MoleculeClass, ResidueClass, Topology};
use crate::units::{canonical_symbol, BaseDimension, Unit};

mod report;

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
    let source = source.into();
    let reports = match source.content {
        NativeContent::InterpretedStructureSet(set, reports) => Some((set.len(), reports)),
        _ => None,
    };
    if let Some((geometries, reports)) = reports {
        if reports.len() != geometries {
            return Err(FormatError::write(
                Format::Native,
                DiagnosticKind::Inconsistent,
                format!(
                    "The structure set has {} and {}. Give one report per geometry.",
                    counted(geometries, "geometry", "geometries"),
                    counted(
                        reports.len(),
                        "interpretation report",
                        "interpretation reports"
                    ),
                ),
            ));
        }
    }
    let mut encoder = Encoder {
        sink: writer,
        buffer: Vec::with_capacity(BUFFER_BYTES),
        crc: Crc32::new(),
        perception: options.perception(),
        block: None,
        entry: None,
        spare_entry: Vec::new(),
        written: 0,
    };
    encoder.header(source.kind())?;
    match source.content {
        NativeContent::Molecule(molecule) => encoder.molecule(molecule)?,
        NativeContent::Topology(topology) => encoder.topology(topology)?,
        NativeContent::Structure(structure) => encoder.structure(structure)?,
        NativeContent::InterpretedStructure(structure, report) => {
            encoder.structure(structure)?;
            encoder.report(report)?;
        }
        NativeContent::StructureSet(set) => encoder.structure_set(set, false)?,
        NativeContent::InterpretedStructureSet(set, reports) => {
            encoder.structure_set(set, true)?;
            for report in reports {
                encoder.report(report)?;
            }
        }
        NativeContent::StructureSetDescription(description) => {
            encoder.structure_set_head(SetHead::of_description(description))?;
            encoder.chunk(GEXT, |_| Ok(()))?;
        }
        NativeContent::Weights(weights) => encoder.chunk(WGHT, |e| e.weights(weights))?,
        NativeContent::Clustering(clustering) => {
            encoder.chunk(CLST, |e| e.clustering(clustering))?;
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
    sampling: Option<&'a Sampling>,
    /// Whether one report per geometry follows the geometries.
    reports: bool,
    periods: &'a [(PropertyKey, Period)],
}

impl<'a> SetHead<'a> {
    fn of_set(set: &'a StructureSet, reports: bool) -> Self {
        Self {
            topology: set.topology(),
            properties: set.properties(),
            geometry_count: set.len(),
            order: set.order(),
            columns: set.columns(),
            sampling: set.sampling(),
            reports,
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
            sampling: description.sampling(),
            reports: false,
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
    perception: bool,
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

/// The payload length of a unit entry with `symbol`: seven exponents, the
/// scale, and the symbol.
fn unit_length(symbol: Option<&str>) -> usize {
    4 * BASE_DIMENSIONS.len() + 8 + 4 + symbol.map_or(0, str::len)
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

    fn u16(&mut self, value: u16) -> Result {
        self.bytes(&value.to_le_bytes())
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

    /// A counted list of IDs.
    fn ids(&mut self, ids: impl ExactSizeIterator<Item = u32>) -> Result {
        self.count(ids.len())?;
        self.records(ids.map(u32::to_le_bytes))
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

    // Molecules.

    /// A molecule's `MOLE` chunk and its perception chunks.
    fn molecule(&mut self, molecule: &Molecule) -> Result {
        self.chunk(MOLE, |e| e.represented(molecule))?;
        self.perception(molecule.perception())
    }

    fn represented(&mut self, molecule: &Molecule) -> Result {
        let atoms = || molecule.atoms().map(|(_, atom)| atom);
        self.count(molecule.atom_count())?;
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
        self.records(atoms().map(|atom| atom.atom_map().map_or(0, |map| map.get()).to_le_bytes()))?;

        let bonds = || molecule.bonds().map(|(_, bond)| bond);
        self.count(molecule.bond_count())?;
        self.records(bonds().map(|bond| bond.a().raw().to_le_bytes()))?;
        self.records(bonds().map(|bond| bond.b().raw().to_le_bytes()))?;
        self.records(bonds().map(|bond| [bond_order_code(bond.order)]))?;
        let adjacency = &molecule.graph().adjacency;
        if adjacency
            .iter()
            .all(|bonds| bonds.windows(2).all(|pair| pair[0] < pair[1]))
        {
            self.u8(0)?;
        } else {
            self.u8(1)?;
            self.records(
                adjacency
                    .iter()
                    .flatten()
                    .map(|bond| bond.raw().to_le_bytes()),
            )?;
        }

        self.count(molecule.stereo_elements().count())?;
        for (_, element) in molecule.stereo_elements() {
            self.stereo_element(&element.kind)?;
        }
        let groups = || molecule.stereo_groups().map(|(_, group)| group);
        self.count(groups().count())?;
        self.records(groups().map(|group| [group_kind_code(group.kind)]))?;
        self.lists(|| groups().map(|group| group.members.iter().map(|member| member.raw())))?;

        let properties = molecule.properties();
        self.owner(properties.owner())?;
        self.table(properties.atoms())?;
        self.table(properties.bonds())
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

    /// The perception chunks: every installed section, or with perception
    /// off only valence.
    fn perception(&mut self, perception: &Perception) -> Result {
        if let Some(valence) = perception.valence() {
            self.chunk(PVAL, |e| {
                e.u8(match valence.model() {
                    ValenceModel::RdkitLike => 0,
                })?;
                e.u16(valence.revision())?;
                e.u8(match valence.validation() {
                    ValenceValidation::Strict => 0,
                    ValenceValidation::Permissive => 1,
                })?;
                e.count(valence.inferred_hydrogens().len())?;
                e.records(
                    valence
                        .inferred_hydrogens()
                        .map(|(atom, _)| atom.raw().to_le_bytes()),
                )?;
                e.records(valence.inferred_hydrogens().map(|(_, count)| [count]))
            })?;
        }
        if !self.perception {
            return Ok(());
        }
        if let Some(rings) = perception.rings() {
            self.chunk(PRNG, |e| {
                let membership = rings.membership();
                e.bits(membership.atom_flags().iter().copied())?;
                e.bits(membership.bond_flags().iter().copied())?;
                match rings.basis() {
                    None => e.u8(0),
                    Some(basis) => {
                        e.u8(1)?;
                        e.u8(match basis.model() {
                            RingBasisModel::FiguerasSssrLike => 0,
                        })?;
                        e.u16(basis.revision())?;
                        e.bool(basis.used_depth_first_fallback())?;
                        let rings = basis.ring_set().rings();
                        e.count(rings.len())?;
                        e.lists(|| {
                            rings
                                .iter()
                                .map(|ring| ring.atoms.iter().map(|atom| atom.raw()))
                        })?;
                        e.lists(|| {
                            rings
                                .iter()
                                .map(|ring| ring.bonds.iter().map(|bond| bond.raw()))
                        })
                    }
                }
            })?;
        }
        if let Some(aromaticity) = perception.aromaticity() {
            self.chunk(PARO, |e| {
                e.u8(match aromaticity.model() {
                    AromaticityModel::RdkitLike => 0,
                    AromaticityModel::Mdl => 1,
                })?;
                e.u16(aromaticity.revision())?;
                e.ids(aromaticity.atoms().map(|atom| atom.raw()))?;
                e.ids(aromaticity.bonds().map(|bond| bond.raw()))
            })?;
        }
        if let Some(conjugation) = perception.conjugation() {
            self.chunk(PCNJ, |e| {
                e.u8(match conjugation.model() {
                    ConjugationModel::RdkitLike => 0,
                })?;
                e.u16(conjugation.revision())?;
                e.ids(conjugation.atoms().map(|atom| atom.raw()))?;
                e.ids(conjugation.bonds().map(|bond| bond.raw()))
            })?;
        }
        if let Some(resonance) = perception.resonance() {
            self.chunk(PRES, |e| {
                e.u8(match resonance.model() {
                    ResonanceModel::ChargeMoves => 0,
                })?;
                e.u16(resonance.revision())?;
                let groups = resonance.groups();
                e.count(groups.len())?;
                e.lists(|| {
                    groups
                        .iter()
                        .map(|group| group.atoms.iter().map(|atom| atom.raw()))
                })?;
                e.lists(|| {
                    groups
                        .iter()
                        .map(|group| group.bonds.iter().map(|bond| bond.raw()))
                })
            })?;
        }
        if let Some(cip) = perception.cip() {
            self.chunk(PCIP, |e| e.cip(cip))?;
        }
        Ok(())
    }

    fn cip(&mut self, cip: &CipPerception) -> Result {
        self.u16(cip.revision())?;
        self.count(cip.cip_descriptors().len())?;
        self.records(
            cip.cip_descriptors()
                .map(|(element, _)| element.raw().to_le_bytes()),
        )?;
        self.records(
            cip.cip_descriptors()
                .map(|(_, descriptor)| [descriptor_code(descriptor)]),
        )
    }

    // Properties.

    /// A unit as an entry: its dimension, scale, and the symbol the reader
    /// restores, if any.
    fn unit(&mut self, unit: Unit) -> Result {
        let symbol = canonical_symbol(unit);
        self.sized(unit_length(symbol), |e| {
            let dimension = unit.dimension();
            for base in BASE_DIMENSIONS {
                e.i32(dimension.exponent(base))?;
            }
            e.f64(unit.scale())?;
            e.opt_str(symbol)
        })
    }

    /// Owner values: each a key, a type, and the value as an entry.
    fn owner(&mut self, owner: &OwnerProperties) -> Result {
        self.count(owner.len())?;
        for (key, value) in owner.iter() {
            self.str(key.as_str())?;
            let (code, length) = match value {
                PropertyValue::Bool(_) => (0, 1),
                PropertyValue::Int(_) => (1, 8),
                PropertyValue::Real { unit, .. } => (2, 12 + unit_length(canonical_symbol(*unit))),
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
                    4 + unit_length(canonical_symbol(*unit))
                        + flags
                        + 8 * values.iter().flatten().count(),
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

    // Topology.

    /// A topology's molecule definitions and its `TOPO` chunk.
    fn topology(&mut self, topology: &Topology) -> Result {
        for definition in topology.definitions() {
            self.molecule(definition.molecule())?;
        }
        self.chunk(TOPO, |e| e.topology_record(topology))
    }

    fn topology_record(&mut self, topology: &Topology) -> Result {
        self.count(topology.definition_count())?;
        self.records(
            topology
                .definitions()
                .map(|definition| [molecule_class_code(definition.class())]),
        )?;
        self.bits(
            topology
                .definitions()
                .map(|definition| topology.definition_class_is_explicit(definition.id())),
        )?;
        self.count(topology.instance_count())?;
        self.records(
            topology
                .instances()
                .map(|instance| instance.definition_id().raw().to_le_bytes()),
        )?;
        let instance_order = topology
            .instances()
            .flat_map(|instance| {
                let id = instance.id();
                instance
                    .molecule()
                    .atom_ids()
                    .map(move |atom| crate::topology::InstanceAtomId::new(id, atom))
            })
            .eq(topology.atom_ids().iter().copied());
        if instance_order {
            self.u8(0)?;
        } else {
            self.u8(1)?;
            self.records(topology.atom_ids().iter().map(|atom| instance_atom(*atom)))?;
        }
        let chains = || topology.chains();
        self.count(chains().len())?;
        self.strings(|| chains().map(|chain| Some(chain.label_id())))?;
        self.strings(|| chains().map(|chain| chain.author_id()))?;
        self.lists(|| chains().map(|chain| chain.residues().map(|residue| residue.id().raw())))?;
        // Each node's labels are found once, not once per column.
        let hierarchy = topology.hierarchy();
        let labels = hierarchy
            .residue_ids()
            .map(|residue| hierarchy.residue_labels(residue))
            .collect::<Vec<_>>();
        self.count(labels.len())?;
        self.strings(|| labels.iter().map(|row| Some(row.name())))?;
        self.strings(|| labels.iter().map(|row| row.label_comp_id()))?;
        self.strings(|| labels.iter().map(|row| row.author_comp_id()))?;
        self.bits(labels.iter().map(|row| row.label_seq_id().is_some()))?;
        self.records(
            labels
                .iter()
                .filter_map(|row| row.label_seq_id())
                .map(i32::to_le_bytes),
        )?;
        self.strings(|| labels.iter().map(|row| row.author_seq_id()))?;
        self.strings(|| labels.iter().map(|row| row.insertion_code()))?;
        self.records(
            hierarchy
                .residue_ids()
                .map(|residue| [residue_class_code(hierarchy.residue_class(residue))]),
        )?;
        self.bits(
            hierarchy
                .residue_ids()
                .map(|residue| hierarchy.explicit_residue_class(residue).is_some()),
        )?;
        self.lists(|| {
            hierarchy.residue_ids().map(|residue| {
                hierarchy
                    .residue_sites(residue)
                    .iter()
                    .map(|site| site.raw())
            })
        })?;
        let atoms = hierarchy.site_atom_ids();
        self.count(atoms.len())?;
        self.records(atoms.iter().map(|atom| instance_atom(*atom)))?;
        let rows = hierarchy.metadata_rows();
        let metadata = hierarchy
            .site_metadata_keys()
            .iter()
            .map(|&key| rows.get(key))
            .collect::<Vec<_>>();
        self.strings(|| metadata.iter().map(|row| row.type_symbol()))?;
        self.strings(|| metadata.iter().map(|row| row.label_asym_id()))?;
        self.strings(|| metadata.iter().map(|row| row.auth_asym_id()))?;
        self.strings(|| metadata.iter().map(|row| row.label_atom_id()))?;
        self.strings(|| metadata.iter().map(|row| row.auth_atom_id()))?;
        let properties = topology.properties();
        self.owner(properties.owner())?;
        self.table(properties.molecule_instances())?;
        self.table(properties.atoms())?;
        self.table(properties.bonds())?;
        self.table(properties.chains())?;
        self.table(properties.residues())?;
        self.table(properties.atom_sites())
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
        self.vectors(cell.vectors().value())?;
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
        self.points(geometry.positions().values().value())?;
        self.cell(geometry.cell())?;
        self.scalars(geometry.occupancies())?;
        self.scalars(geometry.b_factors().map(|values| *values.value()))?;
        self.geometry_properties(geometry.properties())?;
        match geometry.velocities() {
            None => self.u8(0)?,
            Some(velocities) => {
                self.u8(1)?;
                self.vectors(velocities.values().value())?;
            }
        }
        match geometry.forces() {
            None => self.u8(0)?,
            Some(forces) => {
                self.u8(1)?;
                self.vectors(forces.values().value())?;
            }
        }
        // A trailing field, left out for a cell at the coordinate origin so
        // that such a geometry encodes as before the field existed.
        match geometry.cell().map(|cell| cell.origin().into_value()) {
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

    fn structure_set(&mut self, set: &StructureSet, reports: bool) -> Result {
        self.structure_set_head(SetHead::of_set(set, reports))?;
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
                        self.f64s(times.value())?;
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
        match head.sampling {
            None => self.u8(0)?,
            Some(sampling) => {
                self.u8(1)?;
                self.sampling(sampling)?;
            }
        }
        self.bool(head.reports)?;
        // A trailing field, left out without periods.
        if !head.periods.is_empty() {
            self.count(head.periods.len())?;
            for (key, period) in head.periods {
                self.str(key.as_str())?;
                self.unit(period.unit())?;
                self.f64(*period.min().value())?;
                self.f64(*period.max().value())?;
            }
        }
        Ok(())
    }

    /// A set's sampling record: the state, the first step, and the named
    /// columns.
    fn sampling(&mut self, sampling: &Sampling) -> Result {
        self.thermodynamic_state(sampling.state())?;
        self.u64(sampling.from_step())?;
        self.opt_str(sampling.potential_energy().map(PropertyKey::as_str))?;
        self.opt_str(sampling.method())?;
        self.count(sampling.bias().len())?;
        for column in sampling.bias() {
            self.str(column.as_str())?;
        }
        Ok(())
    }

    /// Weights: the geometry count, the source, and an optional log weight
    /// per geometry.
    fn weights(&mut self, weights: &Weights) -> Result {
        self.count(weights.len())?;
        match weights.source() {
            WeightSource::Equal => self.u8(0)?,
            WeightSource::Given { temperature } => {
                self.u8(1)?;
                self.opt_f64(temperature.map(|temperature| *temperature.value()))?;
            }
            WeightSource::Boltzmann {
                temperature,
                energy,
            } => {
                self.u8(2)?;
                self.f64(*temperature.value())?;
                self.str(energy.as_str())?;
            }
            WeightSource::Bias { state } => {
                self.u8(3)?;
                self.thermodynamic_state(state)?;
            }
        }
        let log_weights = weights.log_weights();
        self.bits(log_weights.iter().map(Option::is_some))?;
        self.records(
            log_weights
                .iter()
                .flatten()
                .map(|value| value.to_le_bytes()),
        )
    }

    /// A clustering: the geometry count, the cluster count, an optional
    /// cluster per geometry, and a representative per cluster.
    fn clustering(&mut self, clustering: &Clustering) -> Result {
        self.count(clustering.len())?;
        self.count(clustering.cluster_count())?;
        let assignments = clustering.assignments();
        self.bits(assignments.iter().map(Option::is_some))?;
        for cluster in assignments.iter().flatten() {
            self.count(*cluster)?;
        }
        for representative in clustering.representatives() {
            self.count(*representative)?;
        }
        Ok(())
    }

    /// A thermodynamic state: its temperature and its pressure, if any.
    fn thermodynamic_state(&mut self, state: &ThermodynamicState) -> Result {
        self.f64(*state.temperature().value())?;
        self.opt_f64(state.pressure().map(|pressure| *pressure.value()))
    }

    fn f64s(&mut self, values: &[f64]) -> Result {
        self.records(values.iter().map(|value| value.to_le_bytes()))
    }

    fn opt_f64(&mut self, value: Option<f64>) -> Result {
        match value {
            None => self.u8(0),
            Some(value) => {
                self.u8(1)?;
                self.f64(value)
            }
        }
    }

    /// One structure interpretation report as its `REPT` chunk.
    fn report(&mut self, report: &StructureInterpretationReport) -> Result {
        self.chunk(REPT, |e| e.report_record(report))
    }
}

pub(super) const BASE_DIMENSIONS: [BaseDimension; 7] = [
    BaseDimension::Length,
    BaseDimension::Mass,
    BaseDimension::Time,
    BaseDimension::Temperature,
    BaseDimension::Amount,
    BaseDimension::Charge,
    BaseDimension::Angle,
];

/// Three coordinates as one record.
fn xyz(x: f64, y: f64, z: f64) -> [u8; 24] {
    let mut record = [0; 24];
    record[..8].copy_from_slice(&x.to_le_bytes());
    record[8..16].copy_from_slice(&y.to_le_bytes());
    record[16..].copy_from_slice(&z.to_le_bytes());
    record
}

/// An instance atom as its instance and local atom ID.
fn instance_atom(atom: crate::topology::InstanceAtomId) -> [u8; 8] {
    let mut record = [0; 8];
    record[..4].copy_from_slice(&atom.instance().raw().to_le_bytes());
    record[4..].copy_from_slice(&atom.atom().raw().to_le_bytes());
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

fn descriptor_code(descriptor: StereoDescriptor) -> u8 {
    match descriptor {
        StereoDescriptor::R => 0,
        StereoDescriptor::S => 1,
        StereoDescriptor::LowerR => 2,
        StereoDescriptor::LowerS => 3,
        StereoDescriptor::SeqTrans => 4,
        StereoDescriptor::SeqCis => 5,
        StereoDescriptor::E => 6,
        StereoDescriptor::Z => 7,
        StereoDescriptor::M => 8,
        StereoDescriptor::P => 9,
        StereoDescriptor::LowerM => 10,
        StereoDescriptor::LowerP => 11,
    }
}

fn molecule_class_code(class: MoleculeClass) -> u8 {
    match class {
        MoleculeClass::Protein => 0,
        MoleculeClass::Dna => 1,
        MoleculeClass::Rna => 2,
        MoleculeClass::Carbohydrate => 3,
        MoleculeClass::Water => 4,
        MoleculeClass::Ion => 5,
        MoleculeClass::SmallMolecule => 6,
        MoleculeClass::Other => 7,
    }
}

fn residue_class_code(class: ResidueClass) -> u8 {
    match class {
        ResidueClass::AminoAcid => 0,
        ResidueClass::DnaNucleotide => 1,
        ResidueClass::RnaNucleotide => 2,
        ResidueClass::Carbohydrate => 3,
        ResidueClass::Water => 4,
        ResidueClass::Ion => 5,
        ResidueClass::Other => 6,
    }
}
