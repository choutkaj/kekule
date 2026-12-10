//! Encoding of structure interpretation reports.

use std::collections::{BTreeMap, HashMap};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Write;

use super::{Encoder, Result};
use crate::io::{
    AltLocDecision, AltLocSelectionReason, Assembly, AssemblyOmissionReason, AtomProvenance,
    BondEvidence, CellOmissionReason, ConflictingSelector, ConnectionResolutionReason, EntityKind,
    NumberField, PolymerEntity, PolymerType, SequenceSource, SourceResidueId,
    SourceResiduePosition, StructureInterpretIssue, StructureInterpretationReport,
};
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

    /// A counted list of unsigned values.
    fn usizes(&mut self, values: &[usize]) -> Result {
        self.count(values.len())?;
        self.packed(|| values.iter().map(|&value| value as u64))
    }

    fn str_list(&mut self, values: &[String]) -> Result {
        self.count(values.len())?;
        for value in values {
            self.str(value)?;
        }
        Ok(())
    }

    /// The onium centres an issue about unknown bond orders left neutral:
    /// each atom name and the hydrogens it took.
    fn neutral_centres(&mut self, centres: &[(String, u8)]) -> Result {
        self.count(centres.len())?;
        for (name, hydrogens) in centres {
            self.str(name)?;
            self.u8(*hydrogens)?;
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

    fn entity_kind(&mut self, kind: &EntityKind) -> Result {
        self.u8(entity_kind_code(kind))?;
        if let EntityKind::Other(value) = kind {
            self.str(value)?;
        }
        Ok(())
    }

    pub(super) fn report_record(&mut self, report: &StructureInterpretationReport) -> Result {
        self.str(&report.block_name)?;
        self.opt_str(report.selected_model.as_deref())?;
        for value in [
            report.entity_definitions,
            report.coordinate_models,
            report.macromolecules,
            report.small_molecules,
            report.solvent_molecules,
            report.applied_connections,
            report.connectivity_candidates,
        ] {
            self.usize(value)?;
        }
        self.str_list(&report.ignored_coordinate_models)?;
        self.instance_provenance(report)?;
        let coordination = &report.coordination;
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
        self.count(report.alternate_locations.len())?;
        for decision in &report.alternate_locations {
            self.entry(|e| e.alternate_location(decision))?;
        }
        self.count(report.issues.len())?;
        for issue in &report.issues {
            self.issue(issue)?;
        }
        self.count(report.polymer_entities.len())?;
        for entity in &report.polymer_entities {
            self.entry(|e| e.polymer_entity(entity))?;
        }
        self.count(report.assemblies.len())?;
        for assembly in &report.assemblies {
            self.entry(|e| e.assembly(assembly))?;
        }
        self.author_names(report)
    }

    /// The author names of the residues the report names, once each: a
    /// trailing field, so readers without it name residues by their keys.
    fn author_names(&mut self, report: &StructureInterpretationReport) -> Result {
        let names = report
            .alternate_locations
            .iter()
            .map(|decision| &decision.residue)
            .chain(
                report
                    .issues
                    .iter()
                    .flat_map(StructureInterpretIssue::residues),
            )
            .filter_map(|residue| Some((residue, residue.author_name()?)))
            .collect::<BTreeMap<_, _>>();
        self.count(names.len())?;
        for (residue, (chain, number)) in names {
            self.entry(|e| {
                e.residue(residue)?;
                e.str(chain)?;
                e.str(number)
            })?;
        }
        Ok(())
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

    fn instance_provenance(&mut self, report: &StructureInterpretationReport) -> Result {
        let instances = &report.instances;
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
        self.packed(|| instances.iter().map(|instance| instance.bonds.len() as u64))?;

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
        self.packed(|| occurrences.iter().flatten().map(|&value| value as u64))?;

        let bonds = instances
            .iter()
            .flat_map(|instance| {
                instance
                    .bonds
                    .iter()
                    .map(move |bond| (bond, instance.molecule.raw()))
            })
            .collect::<Vec<_>>();
        let refs = bonds
            .iter()
            .flat_map(|(bond, instance)| bond.atoms.map(|atom| (atom, *instance)))
            .collect::<Vec<_>>();
        self.atom_refs(&refs)?;
        let evidence = bonds
            .iter()
            .map(|(bond, _)| &bond.evidence)
            .collect::<Vec<_>>();
        self.packed(|| {
            evidence
                .iter()
                .map(|evidence| u64::from(evidence_code(evidence)))
        })?;
        let templates = || {
            evidence.iter().filter_map(|evidence| match evidence {
                BondEvidence::Template {
                    component_id,
                    variant,
                } => Some((component_id.as_str(), variant.as_deref())),
                _ => None,
            })
        };
        self.dictionary(templates().map(|(component, _)| Some(component)))?;
        self.dictionary(templates().map(|(_, variant)| variant))?;
        let connections = || {
            evidence.iter().filter_map(|evidence| match evidence {
                BondEvidence::Connection {
                    connection_id,
                    connection_type,
                } => Some((connection_id.as_deref(), connection_type.as_str())),
                _ => None,
            })
        };
        self.dictionary(connections().map(|(id, _)| id))?;
        self.dictionary(connections().map(|(_, kind)| Some(kind)))
    }

    fn residue(&mut self, residue: &SourceResidueId) -> Result {
        self.str(&residue.model_id)?;
        self.str(&residue.asym_id)?;
        match &residue.position {
            SourceResiduePosition::Label(sequence) => {
                self.u8(0)?;
                self.i32(*sequence)?;
            }
            SourceResiduePosition::Author(sequence) => {
                self.u8(1)?;
                self.str(sequence)?;
            }
            SourceResiduePosition::RepeatedAuthor { sequence, repeat } => {
                self.u8(2)?;
                self.str(sequence)?;
                self.usize(*repeat)?;
            }
            SourceResiduePosition::Occurrence {
                component_id,
                index,
            } => {
                self.u8(3)?;
                self.str(component_id)?;
                self.usize(*index)?;
            }
        }
        self.opt_str(residue.insertion_code.as_deref())
    }

    fn alternate_location(&mut self, decision: &AltLocDecision) -> Result {
        self.residue(&decision.residue)?;
        self.str_list(&decision.available_labels)?;
        self.str_list(&decision.selected_labels)?;
        match &decision.reason {
            AltLocSelectionReason::HighestOccupancy => self.u8(0)?,
            AltLocSelectionReason::ExactSelection => self.u8(1)?,
            AltLocSelectionReason::PreferredLabel => self.u8(2)?,
            AltLocSelectionReason::PreferredLabelUnavailable => self.u8(3)?,
            AltLocSelectionReason::SourceConformation { id } => {
                self.u8(4)?;
                self.str(id)?;
            }
        }
        self.usizes(&decision.selected_source_lines)?;
        self.usizes(&decision.omitted_source_lines)
    }

    fn charged_atoms(&mut self, atoms: &[(String, i8)]) -> Result {
        self.count(atoms.len())?;
        for (name, charge) in atoms {
            self.str(name)?;
            self.bytes(&charge.to_le_bytes())?;
        }
        Ok(())
    }

    fn connection_reason(&mut self, reason: &ConnectionResolutionReason) -> Result {
        match reason {
            ConnectionResolutionReason::UnsupportedSymmetry { symmetry } => {
                self.u8(0)?;
                self.str(symmetry)
            }
            ConnectionResolutionReason::MissingSelector => self.u8(1),
            ConnectionResolutionReason::ConflictingSelectorValues { selector } => {
                self.u8(2)?;
                self.u8(match selector {
                    ConflictingSelector::LabelAlternateLocationAliases => 0,
                    ConflictingSelector::LabelAndAuthorAlternateLocations => 1,
                })
            }
            ConnectionResolutionReason::ConflictingLabelAndAuthorSelectors => self.u8(3),
            ConnectionResolutionReason::AlternateLocationOmitted { alternate_location } => {
                self.u8(4)?;
                self.str(alternate_location)
            }
            ConnectionResolutionReason::NoMatchingAtom => self.u8(5),
            ConnectionResolutionReason::MultipleMatchingAtoms => self.u8(6),
        }
    }

    /// One issue: its kind, then its fields as an entry. An unrecognized
    /// issue is written back as it was read, unless its fields decode as its
    /// kind: it would read back as that issue.
    fn issue(&mut self, issue: &StructureInterpretIssue) -> Result {
        if let StructureInterpretIssue::Unrecognized { kind, bytes } = issue {
            if super::super::decode::known_issue(*kind, bytes).is_some() {
                return Err(super::unrepresentable(format!(
                    "An unrecognized issue of kind {kind} holds fields that decode as that kind."
                )));
            }
        }
        self.u16(issue_kind(issue))?;
        self.entry(|e| e.issue_fields(issue))
    }

    fn issue_fields(&mut self, issue: &StructureInterpretIssue) -> Result {
        use StructureInterpretIssue as Issue;
        match issue {
            Issue::Unrecognized { bytes, .. } => self.bytes(bytes),
            Issue::EntityTypeInferred { asym_id, kind } => {
                self.str(asym_id)?;
                self.entity_kind(kind)
            }
            Issue::ElementsInferredFromAtomNames { source_lines } => self.usizes(source_lines),
            Issue::ConnectionsIgnored {
                connection_type,
                count,
            } => {
                self.str(connection_type)?;
                self.usize(*count)
            }
            Issue::ConnectionUnresolved {
                connection_id,
                connection_type,
                partner,
                source_line,
                reason,
            } => {
                self.opt_str(connection_id.as_deref())?;
                self.str(connection_type)?;
                self.u8(*partner)?;
                self.opt_usize(*source_line)?;
                self.connection_reason(reason)
            }
            Issue::ConnectionAmbiguous {
                connection_id,
                connection_type,
                partner,
                source_line,
                candidates,
                reason,
            } => {
                self.opt_str(connection_id.as_deref())?;
                self.str(connection_type)?;
                self.u8(*partner)?;
                self.opt_usize(*source_line)?;
                self.usize(*candidates)?;
                self.connection_reason(reason)
            }
            Issue::CoordinateModelIgnored {
                model_id,
                atom_site_rows,
            } => {
                self.str(model_id)?;
                self.usize(*atom_site_rows)
            }
            Issue::AlternateLocationOmitted {
                atom_name,
                alt_id,
                residue,
                source_line,
            } => {
                self.str(atom_name)?;
                self.opt_str(alt_id.as_deref())?;
                self.residue(residue)?;
                self.usize(*source_line)
            }
            Issue::AlternateLocationIncomplete {
                residue,
                alternative,
                missing_atoms,
            } => {
                self.residue(residue)?;
                self.str(alternative)?;
                self.str_list(missing_atoms)
            }
            Issue::AlternateLocationOccupancyMissing {
                residue,
                source_lines,
            } => {
                self.residue(residue)?;
                self.usizes(source_lines)
            }
            Issue::AlternateLocationCombinationRejected {
                residue,
                alternative,
                reason,
            } => {
                self.residue(residue)?;
                self.str(alternative)?;
                self.str(reason)
            }
            Issue::AlternateLocationOccupancyTie {
                residues,
                alternatives,
            } => {
                self.count(residues.len())?;
                for residue in residues {
                    self.residue(residue)?;
                }
                self.str_list(alternatives)
            }
            Issue::ConnectivityCandidatesInferred {
                atom_count,
                candidate_count,
            } => {
                self.usize(*atom_count)?;
                self.usize(*candidate_count)
            }
            Issue::ResidueBondsInferred {
                residue,
                component_id,
                bonds,
                neutral_centres,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.usize(*bonds)?;
                self.neutral_centres(neutral_centres)
            }
            Issue::HydrogenAttachedByDistance {
                residue,
                atom_name,
                heavy_atom_name,
            } => {
                self.residue(residue)?;
                self.str(atom_name)?;
                self.str(heavy_atom_name)
            }
            Issue::ChainBreak { residue, next } => {
                self.residue(residue)?;
                self.residue(next)
            }
            Issue::DisulfideInferred {
                residues: [left, right],
            } => {
                self.residue(left)?;
                self.residue(right)
            }
            Issue::ForceFieldTemplate {
                residue,
                component_id,
                force_field,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(force_field)
            }
            Issue::ResidueBondOrdersUnstated {
                residue,
                component_id,
                bonds,
                neutral_centres,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.usize(*bonds)?;
                self.neutral_centres(neutral_centres)
            }
            Issue::BondNotInTemplate {
                residue,
                component_id,
                atoms: [left, right],
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(left)?;
                self.str(right)
            }
            Issue::BondOrderDiffersFromTemplate {
                residue,
                component_id,
                atoms: [left, right],
                order,
                template_order,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(left)?;
                self.str(right)?;
                self.u8(super::bond_order_code(*order))?;
                self.u8(template_order.map_or(
                    super::super::AROMATIC_TEMPLATE_ORDER,
                    super::bond_order_code,
                ))
            }
            Issue::PolymerLinkSkipped { residue, next } => {
                self.residue(residue)?;
                self.residue(next)
            }
            Issue::LinkingAtomMissing { residue, next } => {
                self.residue(residue)?;
                self.residue(next)
            }
            Issue::ResidueFitsNoTemplate {
                residue,
                component_id,
            } => {
                self.residue(residue)?;
                self.str(component_id)
            }
            Issue::StatedOrdersDisagreeWithHydrogens {
                residue,
                component_id,
            } => {
                self.residue(residue)?;
                self.str(component_id)
            }
            Issue::MetalValenceIncomplete {
                residue,
                component_id,
                atom_name,
                valence,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(atom_name)?;
                self.u8(*valence)
            }
            Issue::MetalDonors {
                residue,
                component_id,
                atom_names,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str_list(atom_names)
            }
            Issue::ElementsFromTemplates { source_lines } => self.usizes(source_lines),
            Issue::UnsignedCharges { source_lines } => self.usizes(source_lines),
            Issue::ChainIdentifierMissing { source_lines } => self.usizes(source_lines),
            Issue::AtomNamesRepeated {
                residue,
                atom_names,
                source_lines,
            } => {
                self.residue(residue)?;
                self.str_list(atom_names)?;
                self.usizes(source_lines)
            }
            Issue::HexadecimalNumbers { field, source_line } => {
                self.u8(number_field_code(*field))?;
                self.usize(*source_line)
            }
            Issue::NumbersRestart { field, source_line } => {
                self.u8(number_field_code(*field))?;
                self.usize(*source_line)
            }
            Issue::MetalBondsUnstated { residue, bonds } => {
                self.residue(residue)?;
                self.usize(*bonds)
            }
            Issue::ChargesFromBonds {
                residue,
                component_id,
                charged_atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.charged_atoms(charged_atoms)
            }
            Issue::ProtonationFromHydrogens {
                residue,
                component_id,
                variant,
                charged_atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.opt_str(variant.as_deref())?;
                self.charged_atoms(charged_atoms)
            }
            Issue::ProtonationAssumed { components } => {
                self.count(components.len())?;
                for (component, residues) in components {
                    self.str(component)?;
                    self.usize(*residues)?;
                }
                Ok(())
            }
            Issue::HydrogensMissing {
                residue,
                component_id,
                atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str_list(atoms)
            }
            Issue::ZeroOccupancyHydrogens { residue, atoms } => {
                self.residue(residue)?;
                self.str_list(atoms)
            }
            Issue::HydrogenReplacedByCoordination {
                residue,
                component_id,
                atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str_list(atoms)
            }
            Issue::StatedChargeKept {
                residue,
                component_id,
                atom_name,
                stated,
                derived,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(atom_name)?;
                self.bytes(&stated.to_le_bytes())?;
                self.bytes(&derived.to_le_bytes())
            }
            Issue::StatedChargeRejected {
                residue,
                component_id,
                atom_name,
                stated,
                kept,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(atom_name)?;
                self.bytes(&stated.to_le_bytes())?;
                self.bytes(&kept.to_le_bytes())
            }
            Issue::TemplateChargeUnknown {
                residue,
                component_id,
                atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str_list(atoms)
            }
            Issue::TemplateMissing {
                residue,
                component_id,
            } => {
                self.residue(residue)?;
                self.str(component_id)
            }
            Issue::AtomsMissing {
                residue,
                component_id,
                atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str_list(atoms)
            }
            Issue::TerminalAtomMissing {
                residue,
                component_id,
                atom_name,
                anchor,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(atom_name)?;
                self.str(anchor)
            }
            Issue::PolymerLinkMissing {
                residue,
                component_id,
                atom_name,
            }
            | Issue::PolymerNeighbourUnmodelled {
                residue,
                component_id,
                atom_name,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str(atom_name)
            }
            Issue::StatedChargeResonance {
                residue,
                component_id,
                charged_atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.charged_atoms(charged_atoms)
            }
            Issue::SequenceNotPlaced { chain_id } => self.str(chain_id),
            Issue::ChargesFromDictionary {
                residue,
                component_id,
                charged_atoms,
                unheld,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.charged_atoms(charged_atoms)?;
                self.charged_atoms(unheld)
            }
            Issue::DictionaryAtomsUnmatched {
                residue,
                component_id,
                atoms,
            } => {
                self.residue(residue)?;
                self.str(component_id)?;
                self.str_list(atoms)
            }
            Issue::HydrogenWithSeveralBonds {
                residue,
                atom_name,
                bonds,
            } => {
                self.residue(residue)?;
                self.str(atom_name)?;
                self.usize(*bonds)
            }
            Issue::HydrogenBeyondTemplateBond {
                residue,
                atom_name,
                anchor_name,
            } => {
                self.residue(residue)?;
                self.str(atom_name)?;
                self.str(anchor_name)
            }
            Issue::ResidueFragmented { residue, fragments } => {
                self.residue(residue)?;
                self.usize(*fragments)
            }
            Issue::CellOmitted { reason, location } => {
                match reason {
                    CellOmissionReason::Incomplete => self.u8(0)?,
                    CellOmissionReason::SpaceGroup { name } => {
                        self.u8(1)?;
                        self.str(name)?;
                    }
                    CellOmissionReason::Placeholder => self.u8(2)?,
                }
                self.usize(location.line())?;
                self.opt_usize(location.column())
            }
            Issue::AssemblyOmitted {
                assembly,
                reason,
                line,
            } => {
                self.opt_str(assembly.as_deref())?;
                match reason {
                    AssemblyOmissionReason::Unidentified => self.u8(0)?,
                    AssemblyOmissionReason::NoGenerators => self.u8(1)?,
                    AssemblyOmissionReason::Expression { expression } => {
                        self.u8(2)?;
                        self.str(expression)?;
                    }
                    AssemblyOmissionReason::UnknownOperator { operator } => {
                        self.u8(3)?;
                        self.str(operator)?;
                    }
                    AssemblyOmissionReason::UnreadableOperator { operator } => {
                        self.u8(4)?;
                        self.str(operator)?;
                    }
                    AssemblyOmissionReason::NotRotation { operator } => {
                        self.u8(5)?;
                        self.str(operator)?;
                    }
                    AssemblyOmissionReason::TooManyOperations => self.u8(6)?,
                }
                self.opt_usize(*line)
            }
        }
    }

    fn polymer_entity(&mut self, entity: &PolymerEntity) -> Result {
        self.str(&entity.id)?;
        match &entity.polymer_type {
            None => self.u8(0)?,
            Some(polymer_type) => {
                self.u8(1)?;
                self.u8(polymer_type_code(polymer_type))?;
                if let PolymerType::Other(value) = polymer_type {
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

fn evidence_code(evidence: &BondEvidence) -> u8 {
    match evidence {
        BondEvidence::ComponentTable => 0,
        BondEvidence::Template { .. } => 1,
        BondEvidence::PolymerLink => 2,
        BondEvidence::BranchLink => 3,
        BondEvidence::Connection { .. } => 4,
        BondEvidence::Distance => 5,
        BondEvidence::HydrogenDistance => 6,
        BondEvidence::Disulfide => 7,
        BondEvidence::HydrogenName => 8,
    }
}

fn polymer_type_code(polymer_type: &PolymerType) -> u8 {
    match polymer_type {
        PolymerType::PolypeptideL => 0,
        PolymerType::PolypeptideD => 1,
        PolymerType::Polydeoxyribonucleotide => 2,
        PolymerType::Polyribonucleotide => 3,
        PolymerType::NucleotideHybrid => 4,
        PolymerType::PeptideNucleicAcid => 5,
        PolymerType::CyclicPseudoPeptide => 6,
        PolymerType::PolysaccharideD => 7,
        PolymerType::PolysaccharideL => 8,
        PolymerType::Other(_) => 9,
    }
}

const fn sequence_source_code(source: SequenceSource) -> u8 {
    match source {
        SequenceSource::Stated => 0,
        SequenceSource::Derived => 1,
    }
}

fn number_field_code(field: NumberField) -> u8 {
    match field {
        NumberField::AtomSerial => 0,
        NumberField::ResidueNumber => 1,
    }
}

/// The stored kind of an issue.
fn issue_kind(issue: &StructureInterpretIssue) -> u16 {
    use StructureInterpretIssue as Issue;
    match issue {
        Issue::EntityTypeInferred { .. } => 0,
        Issue::ElementsInferredFromAtomNames { .. } => 1,
        Issue::ConnectionsIgnored { .. } => 2,
        Issue::ConnectionUnresolved { .. } => 3,
        Issue::ConnectionAmbiguous { .. } => 4,
        Issue::CoordinateModelIgnored { .. } => 5,
        Issue::AlternateLocationOmitted { .. } => 6,
        Issue::AlternateLocationIncomplete { .. } => 7,
        Issue::AlternateLocationOccupancyMissing { .. } => 8,
        Issue::AlternateLocationCombinationRejected { .. } => 9,
        Issue::AlternateLocationOccupancyTie { .. } => 10,
        Issue::ConnectivityCandidatesInferred { .. } => 11,
        Issue::ResidueBondsInferred { .. } => 12,
        Issue::HydrogenAttachedByDistance { .. } => 13,
        Issue::ChainBreak { .. } => 14,
        Issue::ChargesFromBonds { .. } => 15,
        Issue::ProtonationFromHydrogens { .. } => 16,
        Issue::ResidueFragmented { .. } => 17,
        Issue::CellOmitted { .. } => 18,
        Issue::AssemblyOmitted { .. } => 19,
        Issue::DisulfideInferred { .. } => 20,
        Issue::ForceFieldTemplate { .. } => 21,
        Issue::ResidueBondOrdersUnstated { .. } => 22,
        Issue::BondNotInTemplate { .. } => 23,
        Issue::BondOrderDiffersFromTemplate { .. } => 24,
        Issue::PolymerLinkSkipped { .. } => 25,
        Issue::LinkingAtomMissing { .. } => 26,
        Issue::ResidueFitsNoTemplate { .. } => 27,
        Issue::StatedOrdersDisagreeWithHydrogens { .. } => 28,
        Issue::MetalValenceIncomplete { .. } => 29,
        Issue::MetalDonors { .. } => 30,
        Issue::ElementsFromTemplates { .. } => 31,
        Issue::UnsignedCharges { .. } => 32,
        Issue::HexadecimalNumbers { .. } => 33,
        Issue::NumbersRestart { .. } => 34,
        Issue::MetalBondsUnstated { .. } => 35,
        Issue::ProtonationAssumed { .. } => 36,
        Issue::HydrogensMissing { .. } => 37,
        Issue::ZeroOccupancyHydrogens { .. } => 38,
        Issue::HydrogenReplacedByCoordination { .. } => 39,
        Issue::StatedChargeKept { .. } => 40,
        Issue::StatedChargeRejected { .. } => 41,
        Issue::TemplateChargeUnknown { .. } => 42,
        Issue::TemplateMissing { .. } => 43,
        Issue::AtomsMissing { .. } => 44,
        Issue::TerminalAtomMissing { .. } => 45,
        Issue::PolymerLinkMissing { .. } => 46,
        Issue::StatedChargeResonance { .. } => 47,
        Issue::SequenceNotPlaced { .. } => 48,
        Issue::ChargesFromDictionary { .. } => 49,
        Issue::DictionaryAtomsUnmatched { .. } => 50,
        Issue::HydrogenWithSeveralBonds { .. } => 51,
        Issue::HydrogenBeyondTemplateBond { .. } => 52,
        Issue::PolymerNeighbourUnmodelled { .. } => 53,
        Issue::ChainIdentifierMissing { .. } => 54,
        Issue::AtomNamesRepeated { .. } => 55,
        Issue::Unrecognized { kind, .. } => *kind,
    }
}
