//! Encoding of structure provenance.

use crate::assembly::Assembly;
use crate::provenance::{
    AtomProvenance, EntityKind, EntityPolymerType, PolymerEntity, SequenceSource,
    StructureProvenance, SymmetryLink,
};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Write;

use super::{Encoder, Result};
use crate::crystal::Crystal;
use crate::math::Vector3;
use crate::sequence::CodeOrigin;

impl<W: Write> Encoder<'_, W> {
    /// Unsigned values in the narrowest of 1, 2, 4, or 8 bytes that holds
    /// the largest.
    pub(super) fn packed<I: Iterator<Item = u64>>(&mut self, values: impl Fn() -> I) -> Result {
        let width = match values().max().unwrap_or(0) {
            0..=0xFF => 1,
            0x100..=0xFFFF => 2,
            0x1_0000..=0xFFFF_FFFF => 4,
            _ => 8,
        };
        self.u8(width)?;
        let width = usize::from(width);
        let mut chunk = Vec::with_capacity(PACKED_CHUNK + 8);
        for value in values() {
            chunk.extend_from_slice(&value.to_le_bytes()[..width]);
            if chunk.len() >= PACKED_CHUNK {
                self.bytes(&chunk)?;
                chunk.clear();
            }
        }
        self.bytes(&chunk)
    }

    fn usize(&mut self, value: usize) -> Result {
        self.u64(value as u64)
    }

    fn opt_usize(&mut self, value: Option<usize>) -> Result {
        match value {
            None => self.u8(0),
            Some(value) => {
                self.u8(1)?;
                self.usize(value)
            }
        }
    }

    fn str_list(&mut self, values: &[String]) -> Result {
        self.count(values.len())?;
        for value in values {
            self.str(value)?;
        }
        Ok(())
    }

    /// A string column through a table of its distinct values, in order of
    /// first appearance, and each row's index into it.
    fn dictionary<'s>(&mut self, values: impl Iterator<Item = Option<&'s str>>) -> Result {
        let mut column = Dictionary::default();
        for value in values {
            column.push(value);
        }
        self.dictionary_column(&column)
    }

    fn dictionary_column(&mut self, column: &Dictionary<'_>) -> Result {
        self.count(column.table.len())?;
        self.strings(|| column.table.iter().copied())?;
        self.packed(|| column.indices.iter().map(|&index| u64::from(index)))
    }

    /// A column of entity kinds: every kind's code, then the values of the
    /// other kinds.
    fn entity_kinds(&mut self, kinds: &[&EntityKind]) -> Result {
        self.packed(|| kinds.iter().map(|kind| u64::from(entity_kind_code(kind))))?;
        self.dictionary(kinds.iter().filter_map(|kind| match kind {
            EntityKind::Other(value) => Some(Some(value.as_str())),
            _ => None,
        }))
    }

    pub(super) fn provenance_record(&mut self, provenance: &StructureProvenance) -> Result {
        self.str(&provenance.block_name)?;
        self.opt_str(provenance.selected_model.as_deref())?;
        self.usize(provenance.entity_definitions)?;
        self.usize(provenance.coordinate_models)?;
        self.str_list(&provenance.ignored_coordinate_models)?;
        self.opt_str(provenance.space_group.as_deref())?;
        self.atom_provenance(&provenance.atoms)?;
        let coordination = &provenance.coordination;
        self.count(coordination.len())?;
        self.records(
            coordination
                .iter()
                .map(|record| record.atoms[0].raw().to_le_bytes()),
        )?;
        self.records(
            coordination
                .iter()
                .map(|record| record.atoms[1].raw().to_le_bytes()),
        )?;
        self.strings(|| {
            coordination
                .iter()
                .map(|record| record.connection_id.as_deref())
        })?;
        self.strings(|| {
            coordination
                .iter()
                .map(|record| Some(record.connection_type.as_str()))
        })?;
        self.bits(
            coordination
                .iter()
                .map(|record| record.source_line.is_some()),
        )?;
        self.packed(|| {
            coordination
                .iter()
                .filter_map(|record| record.source_line)
                .map(|line| line as u64)
        })?;
        self.count(provenance.polymer_entities.len())?;
        for entity in &provenance.polymer_entities {
            self.entry(|e| e.polymer_entity(entity))?;
        }
        self.count(provenance.assemblies.len())?;
        for assembly in &provenance.assemblies {
            self.entry(|e| e.assembly(assembly))?;
        }
        // The crystal and its links end the record, and a record without
        // them ends before them.
        if provenance.crystal.is_none() && provenance.symmetry_links.is_empty() {
            return Ok(());
        }
        match &provenance.crystal {
            None => self.u8(0)?,
            Some(crystal) => {
                self.u8(1)?;
                self.entry(|e| e.crystal(crystal))?;
            }
        }
        self.count(provenance.symmetry_links.len())?;
        for link in &provenance.symmetry_links {
            self.entry(|e| e.symmetry_link(link))?;
        }
        Ok(())
    }

    fn crystal(&mut self, crystal: &Crystal) -> Result {
        let cell = crystal.cell();
        self.vectors(&cell.vectors())?;
        self.points(&[cell.origin()])?;
        let operations = crystal.space_group().operations();
        self.count(operations.len())?;
        for operation in operations {
            self.str(&operation.to_string())?;
        }
        Ok(())
    }

    fn symmetry_link(&mut self, link: &SymmetryLink) -> Result {
        for (atom, copy) in link.atoms.iter().zip(link.copies) {
            self.u32(atom.raw())?;
            self.usize(copy.operation())?;
            for cells in copy.translation() {
                self.i32(cells)?;
            }
        }
        self.opt_str(link.connection_id.as_deref())?;
        self.str(&link.connection_type)?;
        self.opt_usize(link.source_line)
    }

    fn assembly(&mut self, assembly: &Assembly) -> Result {
        self.str(&assembly.id)?;
        self.opt_str(assembly.details.as_deref())?;
        self.opt_str(assembly.oligomeric_details.as_deref())?;
        self.opt_usize(assembly.oligomeric_count)?;
        self.count(assembly.generators.len())?;
        for generator in &assembly.generators {
            self.str_list(&generator.chains)?;
            self.count(generator.operations.len())?;
            for operation in &generator.operations {
                self.str_list(&operation.operators)?;
                let [a, b, c] = operation.rotation.columns();
                for vector in [a, b, c, operation.translation] {
                    let Vector3 { x, y, z } = vector;
                    for value in [x, y, z] {
                        self.f64(value)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// The source identity of each atom: whether the atom has one, then
    /// the columns of the atoms that do.
    fn atom_provenance(&mut self, atoms: &[Option<AtomProvenance>]) -> Result {
        self.count(atoms.len())?;
        self.bits(atoms.iter().map(Option::is_some))?;
        // One pass over the atoms gathers every column, since the strings of
        // one atom lie together in memory.
        let present = atoms.iter().flatten().collect::<Vec<_>>();
        let mut kinds = Vec::with_capacity(present.len());
        let mut texts: [Dictionary<'_>; ATOM_TEXTS] = Default::default();
        for atom in &present {
            kinds.push(&atom.entity_kind);
            for (column, value) in texts.iter_mut().zip(atom_texts(atom)) {
                column.push(value);
            }
        }
        self.packed(|| present.iter().map(|atom| atom.source_line as u64))?;
        self.packed(|| present.iter().map(|atom| atom.source_order as u64))?;
        self.strings(|| present.iter().map(|atom| atom.atom_site_id.as_deref()))?;
        for column in &texts {
            self.dictionary_column(column)?;
        }
        self.entity_kinds(&kinds)?;
        self.bits(present.iter().map(|atom| atom.label_sequence_id.is_some()))?;
        for sequence in present.iter().filter_map(|atom| atom.label_sequence_id) {
            self.i32(sequence)?;
        }
        self.bits(present.iter().map(|atom| atom.occurrence.is_some()))?;
        self.packed(|| {
            present
                .iter()
                .filter_map(|atom| atom.occurrence)
                .map(|value| value as u64)
        })
    }

    fn polymer_entity(&mut self, entity: &PolymerEntity) -> Result {
        self.str(&entity.id)?;
        match &entity.polymer_type {
            None => self.u8(0)?,
            Some(polymer_type) => {
                self.u8(1)?;
                self.u8(polymer_type_code(polymer_type))?;
                if let EntityPolymerType::Other(value) = polymer_type {
                    self.str(value)?;
                }
            }
        }
        self.u8(sequence_source_code(entity.monomers_source))?;
        self.str(&entity.sequence)?;
        self.u8(sequence_source_code(entity.sequence_source))?;
        self.count(entity.monomers.len())?;
        for monomer in &entity.monomers {
            self.i32(monomer.number)?;
            self.str(&monomer.component_id)?;
            self.str_list(&monomer.alternatives)?;
            self.str(&monomer.code.code)?;
            self.u8(match monomer.code.origin {
                CodeOrigin::Component => 0,
                CodeOrigin::Parent => 1,
                CodeOrigin::Sequence => 2,
                CodeOrigin::Unknown => 3,
            })?;
            self.count(monomer.code.parents.len())?;
            for parent in &monomer.code.parents {
                self.str(parent)?;
            }
        }
        self.count(entity.instances.len())?;
        for instance in &entity.instances {
            self.str(&instance.asym_id)?;
            self.opt_str(instance.author_chain_id.as_deref())?;
            self.opt_u32(instance.chain.map(|chain| chain.raw()))?;
            self.count(instance.positions.len())?;
            for position in &instance.positions {
                self.opt_u32(position.residue.map(|residue| residue.raw()))?;
                self.opt_str(position.author_seq_id.as_deref())?;
                self.opt_str(position.insertion_code.as_deref())?;
            }
        }
        Ok(())
    }

    fn opt_u32(&mut self, value: Option<u32>) -> Result {
        match value {
            None => self.u8(0),
            Some(value) => {
                self.u8(1)?;
                self.u32(value)
            }
        }
    }
}

/// A string column being gathered: its table of distinct values, in order
/// of first appearance, and each row's index into it.
#[derive(Default)]
struct Dictionary<'s> {
    table: Vec<Option<&'s str>>,
    positions: HashMap<Option<&'s str>, u32, BuildHasherDefault<WordHasher>>,
    previous: Option<(Option<&'s str>, u32)>,
    indices: Vec<u32>,
}

impl<'s> Dictionary<'s> {
    fn push(&mut self, value: Option<&'s str>) {
        // Rows of one residue repeat their value, so a repeat of
        // the previous row's value skips the lookup.
        let index = match self.previous {
            Some((last, index)) if last == value => index,
            _ => {
                let table = &mut self.table;
                let index = *self.positions.entry(value).or_insert_with(|| {
                    table.push(value);
                    // A column has at most one value per row, and rows are
                    // counted in `u32`.
                    u32::try_from(table.len() - 1).unwrap_or(u32::MAX)
                });
                self.previous = Some((value, index));
                index
            }
        };
        self.indices.push(index);
    }
}

/// The dictionary columns of atom provenance.
const ATOM_TEXTS: usize = 13;

/// The dictionary columns of one atom, in their stored order.
fn atom_texts(atom: &AtomProvenance) -> [Option<&str>; ATOM_TEXTS] {
    [
        Some(&atom.type_symbol),
        Some(&atom.atom_name),
        atom.label_component_id.as_deref(),
        Some(&atom.component_id),
        atom.auth_component_id.as_deref(),
        atom.label_asym_id.as_deref(),
        Some(&atom.asym_id),
        atom.auth_asym_id.as_deref(),
        atom.entity_id.as_deref(),
        Some(&atom.residue_key),
        atom.author_sequence_id.as_deref(),
        atom.insertion_code.as_deref(),
        atom.selected_alternate_location.as_deref(),
    ]
}

/// Bytes of packed values staged before they reach the encoder.
const PACKED_CHUNK: usize = 8 * 1024;

/// A fast hash of short strings, which the encoder's own data, not input,
/// feeds.
#[derive(Default)]
struct WordHasher(u64);

impl Hasher for WordHasher {
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for word in words {
            self.add(u64::from_le_bytes(*word));
        }
        let mut last = [0; 8];
        last[..rest.len()].copy_from_slice(rest);
        self.add(u64::from_le_bytes(last) ^ ((rest.len() as u64) << 59));
    }

    fn finish(&self) -> u64 {
        self.0
    }
}

impl WordHasher {
    fn add(&mut self, word: u64) {
        self.0 = (self.0.rotate_left(5) ^ word).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

fn entity_kind_code(kind: &EntityKind) -> u8 {
    match kind {
        EntityKind::Polymer => 0,
        EntityKind::Branched => 1,
        EntityKind::NonPolymer => 2,
        EntityKind::Water => 3,
        EntityKind::Other(_) => 4,
    }
}

fn polymer_type_code(polymer_type: &EntityPolymerType) -> u8 {
    match polymer_type {
        EntityPolymerType::PolypeptideL => 0,
        EntityPolymerType::PolypeptideD => 1,
        EntityPolymerType::Polydeoxyribonucleotide => 2,
        EntityPolymerType::Polyribonucleotide => 3,
        EntityPolymerType::NucleotideHybrid => 4,
        EntityPolymerType::PeptideNucleicAcid => 5,
        EntityPolymerType::CyclicPseudoPeptide => 6,
        EntityPolymerType::PolysaccharideD => 7,
        EntityPolymerType::PolysaccharideL => 8,
        EntityPolymerType::Other(_) => 9,
    }
}

const fn sequence_source_code(source: SequenceSource) -> u8 {
    match source {
        SequenceSource::Stated => 0,
        SequenceSource::Derived => 1,
    }
}
