//! The findings of one structure's reading as [`Issue`]s: each gets its
//! severity, and the residues, atoms and lines it names in the source
//! become the residues and atoms of the structure.
use crate::provenance::StructureProvenance;
use std::collections::BTreeMap;

use super::altloc::SourceResidueId;
use super::crystal::CrystalFinding;
use super::types::{ConnectionResolutionReason, Finding};
use kekule_core::diagnostics::{Count, Issue, Severity, SourceLocation};
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, ResidueIndex};

/// The issues of `findings`, in order. Rows of other alternate locations
/// and coordinate models that are not read become one issue each, in place
/// of the first.
pub(super) fn issues(
    findings: Vec<Finding>,
    structure: &Structure,
    provenance: &StructureProvenance,
) -> Vec<Issue> {
    let lookup = Lookup::new(structure, provenance);
    let mut issues = Vec::with_capacity(findings.len());
    let mut omitted_rows = Omitted::default();
    let mut omitted_exchange = Omitted::default();
    let mut ignored_models = Vec::new();
    for finding in &findings {
        match finding {
            Finding::AlternateLocationOmitted {
                alt_id,
                residue,
                source_line,
                ..
            } => {
                let omitted = if alt_id.is_some() {
                    &mut omitted_rows
                } else {
                    &mut omitted_exchange
                };
                if omitted.rows == 0 {
                    omitted.at = issues.len();
                }
                omitted.add(residue, *source_line);
                continue;
            }
            Finding::CoordinateModelIgnored { .. } => {
                ignored_models.push((issues.len(), finding));
                continue;
            }
            // The record names an atom of an alternate location that is not
            // read, which the rows' issue reports.
            Finding::ConnectionUnresolved {
                reason: ConnectionResolutionReason::AlternateLocationOmitted { .. },
                ..
            } => continue,
            _ => {}
        }
        issues.push(lookup.issue(finding));
    }
    // Insert in reverse order of position, so earlier positions stay put.
    let mut summaries = Vec::new();
    if let Some(issue) = omitted_rows.issue(&lookup, |rows, residues| {
        format!(
            "{} of other alternate locations in {} are not read.",
            format_args!(
                "{} {}",
                Count(rows),
                if rows == 1 { "atom site" } else { "atom sites" }
            ),
            format_args!(
                "{} {}",
                Count(residues),
                if residues == 1 { "residue" } else { "residues" }
            ),
        )
    }) {
        summaries.push((omitted_rows.at, issue));
    }
    if let Some(issue) = omitted_exchange.issue(&lookup, |rows, _| {
        format!(
            "{} of a hydrogen or deuterium that shares its exchangeable site {} not read.",
            format_args!(
                "{} {}",
                Count(rows),
                if rows == 1 { "atom site" } else { "atom sites" }
            ),
            if rows == 1 { "is" } else { "are" },
        )
    }) {
        summaries.push((omitted_exchange.at, issue));
    }
    match ignored_models.as_slice() {
        [] => {}
        [(at, finding)] => summaries.push((*at, Issue::note(finding.to_string()))),
        [(at, _), ..] => summaries.push((
            *at,
            Issue::note(format!(
                "{} other coordinate models are not read.",
                ignored_models.len()
            )),
        )),
    }
    summaries.sort_by_key(|(at, _)| std::cmp::Reverse(*at));
    for (at, issue) in summaries {
        issues.insert(at.min(issues.len()), issue);
    }
    issues
}

/// Rows left out that one issue reports together.
#[derive(Default)]
struct Omitted<'a> {
    /// The issue's position among the others.
    at: usize,
    rows: usize,
    first_line: Option<usize>,
    residues: Vec<&'a SourceResidueId>,
}

impl<'a> Omitted<'a> {
    fn add(&mut self, residue: &'a SourceResidueId, line: usize) {
        self.rows += 1;
        self.first_line = Some(self.first_line.map_or(line, |first| first.min(line)));
        if self.residues.last() != Some(&residue) && !self.residues.contains(&residue) {
            self.residues.push(residue);
        }
    }

    fn issue(&self, lookup: &Lookup, message: impl Fn(usize, usize) -> String) -> Option<Issue> {
        (self.rows > 0).then(|| {
            Issue::note(message(self.rows, self.residues.len()))
                .at_line(self.first_line)
                .with_residues((self.residues.iter()).filter_map(|residue| lookup.residue(residue)))
        })
    }
}

impl Finding {
    /// How much the finding changes the meaning of the structure.
    fn severity(&self) -> Severity {
        match self {
            Self::ProtonationFromHydrogens { .. }
            | Self::ProtonationAssumed { .. }
            | Self::HydrogenReplacedByCoordination { .. }
            | Self::ZeroOccupancyHydrogens { .. }
            | Self::StatedChargeResonance { .. }
            | Self::ChargesFromBonds { .. }
            | Self::MetalDonors { .. }
            | Self::ForceFieldTemplate { .. }
            | Self::PolymerLinkSkipped { .. }
            // A tag or loop the entry lists but does not model, as most
            // crystal structures have.
            | Self::PolymerNeighbourUnmodelled { .. }
            | Self::ElementsFromTemplates { .. }
            | Self::UnsignedCharges { .. }
            | Self::ChainIdentifierMissing { .. }
            | Self::CoordinateModelIgnored { .. }
            | Self::AlternateLocationOmitted { .. }
            | Self::ConnectionUnresolved {
                reason: ConnectionResolutionReason::UnsupportedSymmetry { .. },
                ..
            } => Severity::Note,
            // Atoms whose bonds cannot hold the dictionary's charges keep
            // their own, so the residue's net charge is not the dictionary's.
            Self::ChargesFromDictionary { unheld, .. } if unheld.is_empty() => Severity::Note,
            // A bond the entry states to a copy of the model in the crystal
            // is a contact of the model, and its atom reads as if free.
            Self::Crystal(CrystalFinding::SymmetryLink { .. }) => Severity::Warning,
            Self::Crystal(_) => Severity::Note,
            _ => Severity::Warning,
        }
    }

    /// The residues, atoms and source lines the finding names.
    fn subjects(&self) -> Subjects<'_> {
        let mut subjects = Subjects::default();
        match self {
            Self::EntityTypeInferred { asym_id, .. } => subjects.chain = Some(asym_id),
            Self::SequenceNotPlaced { chain_id } => subjects.chain = Some(chain_id),
            Self::ChainIdentifierMissing { source_lines }
            | Self::ElementsInferredFromAtomNames { source_lines }
            | Self::ElementsFromTemplates { source_lines }
            | Self::UnsignedCharges { source_lines } => subjects.lines.extend(source_lines),
            Self::AtomNamesRepeated {
                residue,
                atom_names,
                source_lines,
            } => {
                subjects.residues.push(residue);
                subjects.atoms(residue, atom_names);
                subjects.lines.extend(source_lines);
            }
            Self::AlternateLocationOccupancyMissing {
                residue,
                source_lines,
            } => {
                subjects.residues.push(residue);
                subjects.lines.extend(source_lines);
            }
            Self::ConnectionUnresolved { source_line, .. }
            | Self::ConnectionAmbiguous { source_line, .. }
            | Self::CoordinationSuperseded { source_line, .. } => {
                subjects.lines.extend(source_line);
            }
            Self::AssemblyOmitted { line, .. } => subjects.location_line = *line,
            Self::Crystal(CrystalFinding::SymmetryLink { source_line, .. }) => {
                subjects.lines.extend(source_line);
            }
            Self::Crystal(_) | Self::ProtonationAssumed { .. } => {}
            Self::CoordinateModelIgnored { .. } => {}
            Self::AlternateLocationOmitted {
                residue,
                source_line,
                ..
            }
            | Self::UnknownElementOmitted {
                residue,
                source_line,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.location_line = Some(*source_line);
            }
            Self::ResidueAlternativeOmitted { residue, kept, .. } => {
                subjects.residues.push(residue);
                subjects.residues.push(&kept.residue);
            }
            Self::AlternateLocationIncomplete {
                residue,
                missing_atoms,
                ..
            }
            | Self::AlternateLocationAtomsMissing {
                residue,
                missing_atoms,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.atoms(residue, missing_atoms);
            }
            Self::MetalBondsUnstated { residue, .. }
            | Self::AlternateLocationCombinationRejected { residue, .. }
            | Self::ForceFieldTemplate { residue, .. }
            | Self::ResidueFitsNoTemplate { residue, .. }
            | Self::StatedOrdersDisagreeWithHydrogens { residue, .. }
            | Self::TemplateMissing { residue, .. }
            | Self::ResidueFragmented { residue, .. } => subjects.residues.push(residue),
            Self::ResidueBondsInferred {
                residue,
                neutral_centres,
                ..
            }
            | Self::ResidueBondOrdersUnstated {
                residue,
                neutral_centres,
                ..
            } => {
                subjects.residues.push(residue);
                (subjects.atoms).extend(
                    neutral_centres
                        .iter()
                        .map(|(name, _)| (residue, name.as_str())),
                );
            }
            Self::ResidueBondOrdersPerceived {
                residue,
                charged_atoms,
                unresolved_atoms,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.charged(residue, charged_atoms);
                subjects.atoms(residue, unresolved_atoms);
            }
            Self::BondNotInTemplate { residue, atoms, .. }
            | Self::BondOrderDiffersFromTemplate { residue, atoms, .. } => {
                subjects.residues.push(residue);
                subjects.atoms(residue, atoms);
            }
            Self::HydrogenAttachedByDistance {
                residue,
                atom_name,
                heavy_atom_name: other,
            }
            | Self::HydrogenBeyondTemplateBond {
                residue,
                atom_name,
                anchor_name: other,
            }
            | Self::TerminalAtomMissing {
                residue,
                atom_name,
                anchor: other,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.atoms.push((residue, atom_name));
                subjects.atoms.push((residue, other));
            }
            Self::HydrogenWithSeveralBonds {
                residue, atom_name, ..
            }
            | Self::MetalValenceIncomplete {
                residue, atom_name, ..
            }
            | Self::StatedChargeKept {
                residue, atom_name, ..
            }
            | Self::StatedChargeRejected {
                residue, atom_name, ..
            }
            | Self::PolymerLinkMissing {
                residue, atom_name, ..
            }
            | Self::PolymerNeighbourUnmodelled {
                residue, atom_name, ..
            } => {
                subjects.residues.push(residue);
                subjects.atoms.push((residue, atom_name));
            }
            Self::DisulfideInferred { residues } => subjects.residues.extend(residues),
            Self::ChainBreak { residue, next }
            | Self::PolymerLinkSkipped { residue, next }
            | Self::LinkingAtomMissing { residue, next } => {
                subjects.residues.extend([residue, next]);
            }
            Self::ChargesFromBonds {
                residue,
                charged_atoms,
                ..
            }
            | Self::StatedChargeResonance {
                residue,
                charged_atoms,
                ..
            }
            | Self::ProtonationFromHydrogens {
                residue,
                charged_atoms,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.charged(residue, charged_atoms);
            }
            Self::ChargesFromDictionary {
                residue,
                charged_atoms,
                unheld,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.charged(residue, charged_atoms);
                subjects.charged(residue, unheld);
            }
            Self::LinksExceedTemplate {
                residue,
                charged_atoms,
                opened_bonds,
                ..
            } => {
                subjects.residues.push(residue);
                subjects.charged(residue, charged_atoms);
                for bond in opened_bonds {
                    subjects.atoms(residue, bond);
                }
            }
            Self::MetalDonors {
                residue,
                atom_names: atoms,
                ..
            }
            | Self::HydrogensMissing { residue, atoms, .. }
            | Self::ZeroOccupancyHydrogens { residue, atoms }
            | Self::HydrogenReplacedByCoordination { residue, atoms, .. }
            | Self::TemplateChargeUnknown { residue, atoms, .. }
            | Self::DictionaryAtomsUnmatched { residue, atoms, .. }
            | Self::DictionaryHydrogensUnmatched { residue, atoms, .. }
            | Self::AtomsMissing { residue, atoms, .. } => {
                subjects.residues.push(residue);
                subjects.atoms(residue, atoms);
            }
        }
        subjects
    }
}

/// What a finding names in the source.
#[derive(Default)]
struct Subjects<'a> {
    residues: Vec<&'a SourceResidueId>,
    atoms: Vec<(&'a SourceResidueId, &'a str)>,
    /// The source lines of the atom records it concerns.
    lines: Vec<usize>,
    /// The structural instance (`label_asym_id`, or the PDB chain) whose
    /// residues it concerns.
    chain: Option<&'a str>,
    /// The line it concerns, when that is no atom record.
    location_line: Option<usize>,
}

impl<'a> Subjects<'a> {
    fn atoms(&mut self, residue: &'a SourceResidueId, names: &'a [String]) {
        (self.atoms).extend(names.iter().map(|name| (residue, name.as_str())));
    }

    fn charged(&mut self, residue: &'a SourceResidueId, atoms: &'a [(String, i8)]) {
        (self.atoms).extend(atoms.iter().map(|(name, _)| (residue, name.as_str())));
    }
}

/// The structure's residues and atoms by their source identity.
struct Lookup {
    residues: BTreeMap<SourceResidueId, ResidueIndex>,
    atoms: BTreeMap<(SourceResidueId, String), AtomIndex>,
    lines: BTreeMap<usize, AtomIndex>,
    chains: BTreeMap<String, Vec<ResidueIndex>>,
}

impl Lookup {
    fn new(structure: &Structure, provenance: &StructureProvenance) -> Self {
        let topology = structure.topology();
        let mut lookup = Self {
            residues: BTreeMap::new(),
            atoms: BTreeMap::new(),
            lines: BTreeMap::new(),
            chains: BTreeMap::new(),
        };
        let model_id = provenance.selected_model().unwrap_or_default();
        for (index, atom) in provenance.atoms.iter().enumerate() {
            let Some(atom) = atom else {
                continue;
            };
            let index = AtomIndex::from_index(index);
            lookup.lines.insert(atom.source_line, index);
            let residue = SourceResidueId::new(
                model_id,
                &atom.asym_id,
                SourceResidueId::naming_chain(
                    atom.label_asym_id.as_deref(),
                    atom.label_sequence_id,
                    atom.auth_asym_id.as_deref(),
                ),
                atom.label_sequence_id,
                atom.author_sequence_id.as_deref(),
                atom.insertion_code.as_deref(),
                atom.occurrence,
                &atom.component_id,
            );
            if let Some(id) = topology.residue_of(index).map(|view| view.index()) {
                let chain = lookup.chains.entry(atom.asym_id.clone()).or_default();
                if chain.last() != Some(&id) {
                    chain.push(id);
                }
                lookup.residues.entry(residue.clone()).or_insert(id);
            }
            (lookup.atoms)
                .entry((residue, atom.atom_name.clone()))
                .or_insert(index);
        }
        lookup
    }

    fn residue(&self, residue: &SourceResidueId) -> Option<ResidueIndex> {
        self.residues.get(residue).copied()
    }

    fn issue(&self, finding: &Finding) -> Issue {
        let subjects = finding.subjects();
        let mut residues = (subjects.residues.iter())
            .filter_map(|residue| self.residue(residue))
            .collect::<Vec<_>>();
        if let Some(chain) = subjects.chain {
            residues.extend(self.chains.get(chain).into_iter().flatten());
        }
        let atoms = (subjects.atoms.into_iter())
            .filter_map(|(residue, name)| {
                // Atom names are keyed by owned names; a borrowed key
                // tuple is not possible with a tuple of owned values.
                self.atoms.get(&(residue.clone(), name.to_owned())).copied()
            })
            .chain((subjects.lines.iter()).filter_map(|line| self.lines.get(line).copied()));
        let line = subjects
            .location_line
            .or(subjects.lines.iter().min().copied());
        Issue::new(finding.severity(), finding.to_string())
            .at(line.map(SourceLocation::at_line))
            .with_residues(residues)
            .with_atoms(atoms)
    }
}
