//! Encoding of structure provenance.

use crate::assembly::Assembly;
use crate::provenance::{
    AtomProvenance, EntityKind, EntityPolymerType, InstanceProvenance, PolymerEntity,
    SequenceSource, StructureProvenance, SymmetryLink,
};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Write;

use super::{Encoder, Result};
use crate::crystal::Crystal;
use crate::math::Vector3;
use crate::sequence::CodeOrigin;
use crate::topology::InstanceAtomId;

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

    /// Atom references of one instance each, as local atom IDs when every
    /// reference is to its instance and as full IDs otherwise.
    fn atom_refs(&mut self, refs: &[(InstanceAtomId, u32)]) -> Result {
        if refs
            .iter()
            .all(|(atom, instance)| atom.instance().raw() == *instance)
        {
            self.u8(0)?;
            self.packed(|| refs.iter().map(|(atom, _)| u64::from(atom.atom().raw())))
        } else {
            self.u8(1)?;
            self.packed(|| refs.iter().map(|(atom, _)| atom.to_bits()))
        }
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
        self.instance_provenance(&provenance.instances)?;
        let coordination = &provenance.coordination;
        self.count(coordination.len())?;
        self.records(
            coordination
                .iter()
                .map(|record| record.atoms[0].to_bits().to_le_bytes()),
        )?;
        self.records(
            coordination
                .iter()
                .map(|record| record.atoms[1].to_bits().to_le_bytes()),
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
        self.vectors(cell.vectors().value())?;
        self.points(&[*cell.origin().value()])?;
        let operations = crystal.space_group().operations();
        self.count(operations.len())?;
        for operation in operations {
            self.str(&operation.to_string())?;
        }
        Ok(())
    }

    fn symmetry_link(&mut self, link: &SymmetryLink) -> Result {
        for (atom, copy) in link.atoms.iter().zip(link.copies) {
            self.u64(atom.to_bits())?;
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

    fn instance_provenance(&mut self, instances: &[InstanceProvenance]) -> Result {
        self.count(instances.len())?;
        self.packed(|| {
            instances
                .iter()
                .map(|instance| u64::from(instance.molecule.raw()))
        })?;
        self.dictionary(
            instances
                .iter()
                .map(|instance| Some(instance.coordinate_model_id.as_str())),
        )?;
        for lists in [
            instances
                .iter()
                .map(|instance| &instance.asym_ids)
                .collect::<Vec<_>>(),
            instances
                .iter()
                .map(|instance| &instance.entity_ids)
                .collect(),
        ] {
            self.packed(|| lists.iter().map(|list| list.len() as u64))?;
            self.dictionary(
                lists
                    .iter()
                    .flat_map(|list| list.iter().map(|value| Some(value.as_str()))),
            )?;
        }
        self.packed(|| {
            instances
                .iter()
                .map(|instance| instance.entity_kinds.len() as u64)
        })?;
        let kinds = instances
            .iter()
            .flat_map(|instance| &instance.entity_kinds)
            .collect::<Vec<_>>();
        self.entity_kinds(&kinds)?;
        self.packed(|| instances.iter().map(|instance| instance.atoms.len() as u64))?;

        // One pass over the atoms gathers every column, since the strings of
        // one atom lie together in memory.
        let atom_count = instances.iter().map(|instance| instance.atoms.len()).sum();
        let mut refs = Vec::with_capacity(atom_count);
        let mut lines = Vec::with_capacity(atom_count);
        let mut orders = Vec::with_capacity(atom_count);
        let mut kinds = Vec::with_capacity(atom_count);
        let mut sequences = Vec::with_capacity(atom_count);
        let mut occurrences = Vec::with_capacity(atom_count);
        let mut texts: [Dictionary<'_>; ATOM_TEXTS] = Default::default();
        for instance in instances {
            for atom in &instance.atoms {
                refs.push((atom.atom, instance.molecule.raw()));
                lines.push(atom.source_line as u64);
                orders.push(atom.source_order as u64);
                kinds.push(&atom.entity_kind);
                sequences.push(atom.label_sequence_id);
                occurrences.push(atom.occurrence);
                for (column, value) in texts.iter_mut().zip(atom_texts(atom)) {
                    column.push(value);
                }
            }
        }
        self.atom_refs(&refs)?;
        self.packed(|| lines.iter().copied())?;
        self.packed(|| orders.iter().copied())?;
        self.strings(|| {
            instances
                .iter()
                .flat_map(|instance| &instance.atoms)
                .map(|atom| atom.atom_site_id.as_deref())
        })?;
        for column in &texts {
            self.dictionary_column(column)?;
        }
        self.entity_kinds(&kinds)?;
        self.bits(sequences.iter().map(Option::is_some))?;
        for &sequence in sequences.iter().flatten() {
            self.i32(sequence)?;
        }
        self.bits(occurrences.iter().map(Option::is_some))?;
        self.packed(|| occurrences.iter().flatten().map(|&value| value as u64))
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
        // Rows of one residue or instance repeat their value, so a repeat of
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
const ATOM_TEXTS: usize = 15;

/// The dictionary columns of one atom, in their stored order.
fn atom_texts(atom: &AtomProvenance) -> [Option<&str>; ATOM_TEXTS] {
    [
        Some(&atom.type_symbol),
        atom.label_atom_name.as_deref(),
        Some(&atom.atom_name),
        atom.auth_atom_name.as_deref(),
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
