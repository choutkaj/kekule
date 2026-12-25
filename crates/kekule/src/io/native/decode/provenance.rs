//! Decoding of structure provenance.

use std::io::Read;

use super::{Decoder, Result};
use crate::crystal::{Crystal, CrystalError, SpaceGroup, SymmetryCopy, SymmetryOperation};
use crate::diagnostics::{EntityKind, Resource};
use crate::io::{
    Assembly, AssemblyGenerator, AssemblyOperation, AtomProvenance, CoordinationProvenance,
    EntityMonomer, EntityPolymerType, InstanceProvenance, PolymerEntity, PolymerEntityInstance,
    SequencePosition, SequenceSource, StructureProvenance, SymmetryLink,
};
use crate::math::{Matrix3, PeriodicCell, Vector3};
use crate::molecule::AtomId;
use crate::sequence::{CodeOrigin, ResidueCode};
use crate::topology::{ChainId, InstanceAtomId, MoleculeInstanceId, ResidueId};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

impl<R: Read> Decoder<'_, R> {
    /// `count` unsigned values of the width the input states.
    pub(super) fn packed(&mut self, count: usize) -> Result<Vec<u64>> {
        let width = match self.u8()? {
            width @ (1 | 2 | 4 | 8) => usize::from(width),
            other => {
                return Err(self.invalid(format!(
                    "The integer width {other} is not 1, 2, 4, or 8 bytes."
                )))
            }
        };
        let mut values = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        self.chunks(count.saturating_mul(width), |bytes| {
            values.extend(bytes.chunks_exact(width).map(|raw| {
                let mut value = [0; 8];
                value[..width].copy_from_slice(raw);
                u64::from_le_bytes(value)
            }));
            Ok(())
        })?;
        Ok(values)
    }

    /// `count` packed values, each at most `max`.
    fn packed_codes(&mut self, count: usize, max: u64, what: &str) -> Result<Vec<u64>> {
        let values = self.packed(count)?;
        if let Some(value) = values.iter().find(|&&value| value > max) {
            return Err(self.invalid(format!("The {what} {value} is unknown.")));
        }
        Ok(values)
    }

    fn to_usize(&self, value: u64) -> Result<usize> {
        usize::try_from(value)
            .map_err(|_| self.invalid(format!("The value {value} is too large for this platform.")))
    }

    fn to_u32(&self, value: u64) -> Result<u32> {
        u32::try_from(value).map_err(|_| self.invalid(format!("The ID {value} is out of range.")))
    }

    fn usize(&mut self) -> Result<usize> {
        let value = self.u64()?;
        self.to_usize(value)
    }

    fn opt_usize(&mut self) -> Result<Option<usize>> {
        Ok(if self.tag("optional value")? {
            Some(self.usize()?)
        } else {
            None
        })
    }

    fn opt_u32(&mut self) -> Result<Option<u32>> {
        Ok(if self.tag("optional value")? {
            Some(self.u32()?)
        } else {
            None
        })
    }

    fn items(&mut self) -> Result<usize> {
        self.count(self.options.max_items(), Resource::Values)
    }

    fn str_list(&mut self) -> Result<Vec<String>> {
        let count = self.items()?;
        let mut values = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        for _ in 0..count {
            values.push(self.str()?);
        }
        Ok(values)
    }

    fn i32_array(&mut self, count: usize) -> Result<Vec<i32>> {
        let mut values = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        self.chunks(count.saturating_mul(4), |bytes| {
            values.extend(
                bytes
                    .as_chunks::<4>()
                    .0
                    .iter()
                    .map(|raw| i32::from_le_bytes(*raw)),
            );
            Ok(())
        })?;
        Ok(values)
    }

    /// A string column of `rows` entries stored as a table of distinct
    /// values and one index per row; absent values are rejected when
    /// `required`.
    fn dictionary_column(&mut self, rows: usize, required: bool) -> Result<Dictionary> {
        let count = self.u32()? as usize;
        if count > rows {
            return Err(self.invalid(format!(
                "A string column of {rows} rows has {count} distinct values."
            )));
        }
        let table = self.strings(count, required)?;
        let indices = self.packed(rows)?;
        if let Some(index) = indices.iter().find(|&&index| index >= count as u64) {
            return Err(self.invalid(format!("The string index {index} is out of range.")));
        }
        Ok(Dictionary {
            table,
            // Every index is below the table length, a `u32` count.
            indices: indices.into_iter().map(|index| index as u32).collect(),
        })
    }

    fn required_dictionary(&mut self, rows: usize) -> Result<Vec<String>> {
        let column = self.dictionary_column(rows, true)?;
        Ok((0..rows).map(|row| column.required(row)).collect())
    }

    /// A column of atom references, one for each of the `lengths` items of
    /// each instance in `instances`. A reference stored as a local atom ID is
    /// to the instance of its item.
    fn atom_refs(
        &mut self,
        instances: &[MoleculeInstanceId],
        lengths: &[usize],
    ) -> Result<Vec<InstanceAtomId>> {
        let count = lengths.iter().sum::<usize>();
        let local = !self.tag("atom reference mode")?;
        // The values are read first, so that storage grows only as input
        // bytes arrive.
        let values = self.packed(count)?;
        if local {
            let instances = instances
                .iter()
                .zip(lengths)
                .flat_map(|(&instance, &length)| std::iter::repeat_n(instance, length));
            values
                .into_iter()
                .zip(instances)
                .map(|(value, instance)| {
                    Ok(InstanceAtomId::new(
                        instance,
                        AtomId::new(self.to_u32(value)?),
                    ))
                })
                .collect()
        } else {
            Ok(values.into_iter().map(InstanceAtomId::from_bits).collect())
        }
    }

    fn entity_kinds(&mut self, count: usize) -> Result<Vec<EntityKind>> {
        let codes = self.packed_codes(count, 4, "entity kind")?;
        let others = codes.iter().filter(|&&code| code == 4).count();
        let mut others = self.required_dictionary(others)?.into_iter();
        Ok(codes
            .into_iter()
            .map(|code| match code {
                0 => EntityKind::Polymer,
                1 => EntityKind::Branched,
                2 => EntityKind::NonPolymer,
                3 => EntityKind::Water,
                _ => EntityKind::Other(others.next().unwrap_or_default()),
            })
            .collect())
    }

    pub(super) fn provenance(&mut self) -> Result<StructureProvenance> {
        let mut provenance = StructureProvenance {
            block_name: self.str()?,
            selected_model: self.opt_str()?,
            entity_definitions: self.usize()?,
            coordinate_models: self.usize()?,
            ignored_coordinate_models: self.str_list()?,
            space_group: self.opt_str()?,
            instances: self.instance_provenance()?,
            coordination: self.coordination()?,
            polymer_entities: self.entries(Self::polymer_entity)?,
            assemblies: self.entries(Self::assembly)?,
            crystal: None,
            symmetry_links: Vec::new(),
        };
        // A record without a crystal or links to symmetry mates ends here.
        if self.more()? {
            if self.tag("crystal")? {
                provenance.crystal = Some(self.entry(Self::crystal)?);
            }
            provenance.symmetry_links = self.entries(Self::symmetry_link)?;
        }
        Ok(provenance)
    }

    fn crystal(&mut self) -> Result<Crystal> {
        let vectors = self.vectors(3)?;
        let origin = self.points(1)?[0];
        let count = self.items()?;
        let mut operations = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        for _ in 0..count {
            let text = self.str()?;
            operations.push(text.parse::<SymmetryOperation>().map_err(|error| {
                self.invalid("A stored symmetry operation is not valid.")
                    .with_source(error)
            })?);
        }
        PeriodicCell::new(
            Quantity::new([vectors[0], vectors[1], vectors[2]], CANONICAL_LENGTH_UNIT),
            [true; 3],
        )
        .and_then(|cell| cell.with_origin(Quantity::new(origin, CANONICAL_LENGTH_UNIT)))
        .map_err(|error| CrystalError::Cell(Some(error)))
        .and_then(|cell| Crystal::new(cell, SpaceGroup::from_operations(operations)?))
        .map_err(|error| {
            self.invalid("The stored crystal is not valid.")
                .with_source(error)
        })
    }

    fn symmetry_link(&mut self) -> Result<SymmetryLink> {
        let mut atoms = [InstanceAtomId::from_bits(0); 2];
        let mut copies = [SymmetryCopy::new(0, [0; 3]); 2];
        for (atom, copy) in atoms.iter_mut().zip(&mut copies) {
            *atom = InstanceAtomId::from_bits(self.u64()?);
            let operation = self.usize()?;
            *copy = SymmetryCopy::new(operation, [self.i32()?, self.i32()?, self.i32()?]);
        }
        Ok(SymmetryLink {
            atoms,
            copies,
            connection_id: self.opt_str()?,
            connection_type: self.str()?,
            source_line: self.opt_usize()?,
        })
    }

    /// A counted list of entries, each read with `read`.
    fn entries<T>(&mut self, read: impl Fn(&mut Self) -> Result<T>) -> Result<Vec<T>> {
        let count = self.items()?;
        let mut entries = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        for _ in 0..count {
            entries.push(self.entry(&read)?);
        }
        Ok(entries)
    }

    /// The coordination records, column by column.
    fn coordination(&mut self) -> Result<Vec<CoordinationProvenance>> {
        let count = self.items()?;
        let first = self.u64_array(count)?;
        let second = self.u64_array(count)?;
        let connection_ids = self.strings(count, false)?;
        let connection_types = self.strings(count, true)?;
        let has_line = self.bits(count)?;
        let lines = self.packed(has_line.iter().filter(|&&has| has).count())?;
        let mut lines = lines.into_iter();
        let mut records = Vec::with_capacity(count);
        for (index, ((connection_id, connection_type), has_line)) in connection_ids
            .into_iter()
            .zip(connection_types)
            .zip(has_line)
            .enumerate()
        {
            let source_line = match has_line {
                true => Some(self.to_usize(lines.next().unwrap_or_default())?),
                false => None,
            };
            records.push(CoordinationProvenance {
                atoms: [
                    InstanceAtomId::from_bits(first[index]),
                    InstanceAtomId::from_bits(second[index]),
                ],
                connection_id,
                connection_type: connection_type.unwrap_or_default(),
                source_line,
            });
        }
        Ok(records)
    }

    fn assembly(&mut self) -> Result<Assembly> {
        let id = self.str()?;
        let details = self.opt_str()?;
        let oligomeric_details = self.opt_str()?;
        let oligomeric_count = self.opt_usize()?;
        let count = self.items()?;
        let mut generators = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        for _ in 0..count {
            let chains = self.str_list()?;
            let count = self.items()?;
            let mut operations = Vec::with_capacity(count.min(super::CHUNK_BYTES));
            for _ in 0..count {
                let operators = self.str_list()?;
                let mut vectors = [Vector3::zero(); 4];
                for vector in &mut vectors {
                    *vector = Vector3::new(self.f64()?, self.f64()?, self.f64()?);
                }
                let [a, b, c, translation] = vectors;
                let operation = AssemblyOperation {
                    operators,
                    rotation: Matrix3::from_columns(a, b, c),
                    translation,
                };
                // Reading refuses what is not a rigid motion, and so does
                // decoding, so a structure built from it keeps its geometry.
                if !operation.is_rigid() {
                    return Err(self.invalid(format!(
                        "Assembly operation {:?} is not a rotation and a translation.",
                        operation.name()
                    )));
                }
                operations.push(operation);
            }
            generators.push(AssemblyGenerator { chains, operations });
        }
        Ok(Assembly {
            id,
            details,
            oligomeric_details,
            oligomeric_count,
            generators,
        })
    }

    /// Splits `values` into consecutive lists of the given lengths.
    fn split<T>(values: impl IntoIterator<Item = T>, lengths: &[usize]) -> Vec<Vec<T>> {
        let mut values = values.into_iter();
        lengths
            .iter()
            .map(|&length| values.by_ref().take(length).collect())
            .collect()
    }

    /// `count` lengths whose sum is at most `limit`.
    fn lengths(
        &mut self,
        count: usize,
        limit: usize,
        resource: Resource,
    ) -> Result<(Vec<usize>, usize)> {
        let lengths = self
            .packed(count)?
            .into_iter()
            .map(|value| self.to_usize(value))
            .collect::<Result<Vec<_>>>()?;
        let total = lengths
            .iter()
            .fold(0usize, |total, &length| total.saturating_add(length));
        if total > limit {
            return Err(self.limit(resource, limit, total));
        }
        Ok((lengths, total))
    }

    fn instance_provenance(&mut self) -> Result<Vec<InstanceProvenance>> {
        let max_items = self.options.max_items();
        let count = self.count(max_items, Resource::Components)?;
        let molecules = self
            .packed(count)?
            .into_iter()
            .map(|value| Ok(MoleculeInstanceId::new(self.to_u32(value)?)))
            .collect::<Result<Vec<_>>>()?;
        let coordinate_models = self.required_dictionary(count)?;
        let (lengths, total) = self.lengths(count, max_items, Resource::Values)?;
        let asym_ids = Self::split(self.required_dictionary(total)?, &lengths);
        let (lengths, total) = self.lengths(count, max_items, Resource::Values)?;
        let entity_ids = Self::split(self.required_dictionary(total)?, &lengths);
        let (lengths, total) = self.lengths(count, max_items, Resource::Values)?;
        let entity_kinds = Self::split(self.entity_kinds(total)?, &lengths);
        let (atom_lengths, atom_total) =
            self.lengths(count, self.options.max_atoms(), Resource::Atoms)?;

        let refs = self.atom_refs(&molecules, &atom_lengths)?;
        let source_lines = self.packed(atom_total)?;
        let source_orders = self.packed(atom_total)?;
        let atom_site_ids = self.strings(atom_total, false)?;
        // The dictionary columns in the order of the encoder's `atom_texts`.
        let mut texts = Vec::with_capacity(ATOM_TEXTS_REQUIRED.len());
        for required in ATOM_TEXTS_REQUIRED {
            texts.push(self.dictionary_column(atom_total, required)?);
        }
        let mut entity_kinds_of_atoms = self.entity_kinds(atom_total)?.into_iter();
        let has_label_sequence = self.bits(atom_total)?;
        let present = has_label_sequence
            .iter()
            .filter(|&&present| present)
            .count();
        let mut label_sequences = self.i32_array(present)?.into_iter();
        let has_occurrence = self.bits(atom_total)?;
        let present = has_occurrence.iter().filter(|&&present| present).count();
        let mut occurrences = self.packed(present)?.into_iter();

        let mut atom_site_ids = atom_site_ids.into_iter();
        let mut atoms = Vec::with_capacity(count);
        let mut row = 0;
        for &length in &atom_lengths {
            let mut instance_atoms = Vec::with_capacity(length);
            for _ in 0..length {
                let text = |column: usize| texts[column].get(row);
                let required = |column: usize| texts[column].required(row);
                let occurrence = match has_occurrence[row] {
                    true => Some(self.to_usize(occurrences.next().unwrap_or_default())?),
                    false => None,
                };
                instance_atoms.push(AtomProvenance {
                    atom: refs[row],
                    type_symbol: required(0),
                    source_line: self.to_usize(source_lines[row])?,
                    source_order: self.to_usize(source_orders[row])?,
                    atom_site_id: atom_site_ids.next().flatten(),
                    label_atom_name: text(1),
                    atom_name: required(2),
                    auth_atom_name: text(3),
                    label_component_id: text(4),
                    component_id: required(5),
                    auth_component_id: text(6),
                    label_asym_id: text(7),
                    asym_id: required(8),
                    auth_asym_id: text(9),
                    entity_id: text(10),
                    entity_kind: entity_kinds_of_atoms.next().unwrap_or(EntityKind::Water),
                    residue_key: required(11),
                    label_sequence_id: has_label_sequence[row]
                        .then(|| label_sequences.next().unwrap_or_default()),
                    author_sequence_id: text(12),
                    insertion_code: text(13),
                    occurrence,
                    selected_alternate_location: text(14),
                });
                row += 1;
            }
            atoms.push(instance_atoms);
        }

        Ok(molecules
            .into_iter()
            .zip(coordinate_models)
            .zip(asym_ids.into_iter().zip(entity_ids).zip(entity_kinds))
            .zip(atoms)
            .map(
                |(
                    ((molecule, coordinate_model_id), ((asym_ids, entity_ids), entity_kinds)),
                    atoms,
                )| {
                    InstanceProvenance {
                        molecule,
                        coordinate_model_id,
                        asym_ids,
                        entity_ids,
                        entity_kinds,
                        atoms,
                    }
                },
            )
            .collect())
    }

    fn sequence_source(&mut self) -> Result<SequenceSource> {
        match self.u8()? {
            0 => Ok(SequenceSource::Stated),
            1 => Ok(SequenceSource::Derived),
            other => Err(self.invalid(format!("The sequence source {other} is unknown."))),
        }
    }

    fn polymer_entity(&mut self) -> Result<PolymerEntity> {
        let id = self.str()?;
        let polymer_type = if self.tag("polymer type")? {
            Some(match self.u8()? {
                0 => EntityPolymerType::PolypeptideL,
                1 => EntityPolymerType::PolypeptideD,
                2 => EntityPolymerType::Polydeoxyribonucleotide,
                3 => EntityPolymerType::Polyribonucleotide,
                4 => EntityPolymerType::NucleotideHybrid,
                5 => EntityPolymerType::PeptideNucleicAcid,
                6 => EntityPolymerType::CyclicPseudoPeptide,
                7 => EntityPolymerType::PolysaccharideD,
                8 => EntityPolymerType::PolysaccharideL,
                9 => EntityPolymerType::Other(self.str()?),
                other => return Err(self.invalid(format!("The polymer type {other} is unknown."))),
            })
        } else {
            None
        };
        let monomers_source = self.sequence_source()?;
        let sequence = self.str()?;
        let sequence_source = self.sequence_source()?;
        let count = self.items()?;
        let mut monomers = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        for _ in 0..count {
            let number = self.i32()?;
            let component_id = self.str()?;
            let alternatives = self.str_list()?;
            let code = self.str()?;
            let origin = match self.u8()? {
                0 => CodeOrigin::Component,
                1 => CodeOrigin::Parent,
                2 => CodeOrigin::Sequence,
                3 => CodeOrigin::Unknown,
                other => return Err(self.invalid(format!("The code origin {other} is unknown."))),
            };
            let parents = self.str_list()?;
            monomers.push(EntityMonomer {
                number,
                component_id,
                alternatives,
                code: ResidueCode {
                    code: code.into(),
                    origin,
                    parents: parents.into_iter().map(String::into_boxed_str).collect(),
                },
            });
        }
        let count = self.items()?;
        let mut instances = Vec::with_capacity(count.min(super::CHUNK_BYTES));
        for _ in 0..count {
            let asym_id = self.str()?;
            let author_chain_id = self.opt_str()?;
            let chain = self.opt_u32()?.map(ChainId::new);
            let count = self.items()?;
            let mut positions = Vec::with_capacity(count.min(super::CHUNK_BYTES));
            for _ in 0..count {
                positions.push(SequencePosition {
                    residue: self.opt_u32()?.map(ResidueId::new),
                    author_seq_id: self.opt_str()?,
                    insertion_code: self.opt_str()?,
                });
            }
            instances.push(PolymerEntityInstance {
                asym_id,
                author_chain_id,
                chain,
                positions,
            });
        }
        Ok(PolymerEntity {
            id,
            polymer_type,
            monomers,
            monomers_source,
            sequence,
            sequence_source,
            instances,
        })
    }
}

/// Whether each dictionary column of atom provenance is required, in the
/// order of the encoder's `atom_texts`.
const ATOM_TEXTS_REQUIRED: [bool; 15] = [
    true, false, true, false, false, true, false, false, true, false, false, true, false, false,
    false,
];

/// A decoded string column: its distinct values and each row's index into
/// them, every index checked.
struct Dictionary {
    table: Vec<Option<String>>,
    indices: Vec<u32>,
}

impl Dictionary {
    fn get(&self, row: usize) -> Option<String> {
        self.table[self.indices[row] as usize].clone()
    }

    /// The value of a row of a required column, whose table has no absent
    /// values.
    fn required(&self, row: usize) -> String {
        self.get(row).unwrap_or_default()
    }
}
