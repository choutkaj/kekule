//! Alternate-location selection and inventory over typed atom rows.
use super::super::types::{poll, poll_every};
use crate::cif::structure_error;
use crate::diagnostics::{Cancellation, Capitalized, DiagnosticKind, FormatError};
use crate::io::macromolecular::EntityKind;
use crate::math::DisjointSets;
use std::collections::{BTreeMap, BTreeSet};

use super::super::atom_site::AtomRow;
use super::super::connectivity::{share_hydrogen_site, HydrogenSite};
use super::super::{StructureInterpretIssue, StructureInterpretationReport};
use super::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, ResidueAlternativeReason, SourceResidueId,
};

struct Residue<'a> {
    id: SourceResidueId,
    rows: Vec<&'a AtomRow>,
    labels: BTreeSet<String>,
    /// The rows that repeat an earlier row's component and atom name, in a
    /// residue without alternate locations.
    repeated: Vec<&'a AtomRow>,
}

fn residues<'a>(
    rows: &'a [AtomRow],
    cancellation: Option<&Cancellation>,
) -> Result<Vec<Residue<'a>>, FormatError> {
    // A residue's rows usually follow each other, so its identity is built
    // once per run of rows rather than once per row.
    let mut grouped = BTreeMap::<SourceResidueId, Vec<&AtomRow>>::new();
    let mut run: Option<(SourceResidueId, Vec<&AtomRow>)> = None;
    for (step, row) in rows.iter().enumerate() {
        poll_every(cancellation, step)?;
        match &mut run {
            Some((id, rows)) if id.matches(row) => rows.push(row),
            _ => {
                if let Some((id, rows)) = run.take() {
                    grouped.entry(id).or_default().extend(rows);
                }
                run = Some((SourceResidueId::of(row), vec![row]));
            }
        }
    }
    if let Some((id, rows)) = run {
        grouped.entry(id).or_default().extend(rows);
    }
    grouped
        .into_iter()
        .enumerate()
        .map(|(step, (id, rows))| {
            poll_every(cancellation, step)?;
            let labels = rows
                .iter()
                .filter_map(|row| row.alt_id.clone())
                .collect::<BTreeSet<_>>();
            // A residue without alternate locations may name atoms alike, as
            // converters that name atoms by element write ligands: each record
            // is an atom. With alternate locations a repeated name leaves
            // unclear which records alternate with which.
            let mut identities = BTreeSet::new();
            let mut repeated = Vec::new();
            for &row in &rows {
                if identities.insert((&row.comp_id, &row.atom_name, &row.alt_id)) {
                    continue;
                }
                if !labels.is_empty() {
                    return Err(structure_error(
                        DiagnosticKind::Inconsistent,
                        Some(row.line),
                        format!(
                            "{} has two records of atom {:?} for one alternate location.",
                            Capitalized(&id),
                            row.atom_name
                        ),
                    ));
                }
                repeated.push(row);
            }
            Ok(Residue {
                id,
                rows,
                labels,
                repeated,
            })
        })
        .collect()
}

/// The residues of a source that have alternate locations.
pub(in crate::io::macromolecular) fn inventory(
    rows: &[AtomRow],
) -> Result<Vec<AltLocResidue>, FormatError> {
    Ok(residues(rows, None)?
        .into_iter()
        .filter(|residue| !residue.labels.is_empty())
        .map(|residue| AltLocResidue {
            residue: residue.id,
            labels: residue.labels.into_iter().collect(),
        })
        .collect())
}

fn configuration(policy: &AltLocPolicy) -> AltLocSelection {
    let default = match policy {
        AltLocPolicy::HighestOccupancy => AltLocPreference::HighestOccupancy,
        AltLocPolicy::SelectLabel(label) => AltLocPreference::SelectLabel(label.clone()),
        AltLocPolicy::PreferLabel(label) => AltLocPreference::PreferLabel(label.clone()),
        AltLocPolicy::ErrorOnAlternateLocations => AltLocPreference::ErrorOnAlternateLocations,
        AltLocPolicy::Configured(selection) => return selection.clone(),
    };
    AltLocSelection::default().with_default_preference(default)
}

fn selection_error(
    residue: &Residue<'_>,
    kind: DiagnosticKind,
    message: impl std::fmt::Display,
) -> FormatError {
    structure_error(
        kind,
        Some(residue.rows[0].line),
        format!("{} {message}", Capitalized(&residue.id)),
    )
}

/// A source label can cover part of a residue. Unlabelled rows are shared, but
/// atoms belonging to a different chemical component are never borrowed.
fn candidate_rows<'a>(
    residue: &Residue<'a>,
    labels: &BTreeSet<String>,
) -> Result<Vec<&'a AtomRow>, FormatError> {
    let labelled = residue
        .rows
        .iter()
        .copied()
        .filter(|row| {
            row.alt_id
                .as_ref()
                .is_some_and(|label| labels.contains(label))
        })
        .collect::<Vec<_>>();
    if labelled.is_empty() && !residue.labels.is_empty() {
        return Ok(Vec::new());
    }
    let components = if labelled.is_empty() {
        &residue.rows
    } else {
        &labelled
    }
    .iter()
    .map(|row| row.comp_id.as_str())
    .collect::<BTreeSet<_>>();
    if components.len() != 1 {
        return Err(selection_error(
            residue,
            DiagnosticKind::Inconsistent,
            "has different components in its selected alternate locations.",
        ));
    }
    let mut selected = labelled;
    selected.extend(
        residue
            .rows
            .iter()
            .copied()
            .filter(|row| row.alt_id.is_none() && components.contains(row.comp_id.as_str())),
    );
    if residue.labels.is_empty() {
        // Every row is selected; repeated names are reported as such.
        return Ok(selected);
    }
    let mut atoms = BTreeSet::new();
    for row in &selected {
        if !atoms.insert(row.atom_name.as_str()) {
            return Err(selection_error(
                residue,
                DiagnosticKind::Inconsistent,
                format!("has two selected sites for atom {:?}.", row.atom_name),
            ));
        }
    }
    Ok(selected)
}

/// The atoms of the residue that the selected rows leave out. A hydrogen
/// whose site a selected deuterium holds, or the reverse, is not missing
/// (see [`share_hydrogen_site`]).
fn missing_atoms(residue: &Residue<'_>, selected: &[&AtomRow]) -> Missing {
    let Some(first) = selected.first() else {
        return Missing::default();
    };
    let present = selected
        .iter()
        .map(|row| row.atom_name.as_str())
        .collect::<BTreeSet<_>>();
    let held = |row: &AtomRow| {
        let deuterium = row.isotope == Some(2);
        row.element.atomic_number() == 1
            && selected.iter().any(|other| {
                other.element.atomic_number() == 1
                    && (other.isotope == Some(2)) != deuterium
                    && if deuterium {
                        share_hydrogen_site(hydrogen_site(row), hydrogen_site(other))
                    } else {
                        share_hydrogen_site(hydrogen_site(other), hydrogen_site(row))
                    }
            })
    };
    let missing = residue
        .rows
        .iter()
        .filter(|row| {
            row.comp_id == first.comp_id && !present.contains(row.atom_name.as_str()) && !held(row)
        })
        .map(|row| (row.atom_name.as_str(), row.element.atomic_number()))
        .collect::<BTreeMap<_, _>>();
    Missing {
        heavy: missing.values().filter(|&&number| number != 1).count(),
        names: missing.into_keys().map(str::to_owned).collect(),
    }
}

/// The atoms a residue lacks at one alternative.
#[derive(Debug, Clone, Default)]
struct Missing {
    names: Vec<String>,
    /// How many of them are not hydrogens.
    heavy: usize,
}

fn score(rows: &[&AtomRow]) -> f64 {
    let mut labelled = rows
        .iter()
        .filter(|row| row.alt_id.is_some())
        .collect::<Vec<_>>();
    if labelled.is_empty() {
        return 0.0;
    }
    labelled.sort_by(|a, b| a.atom_name.cmp(&b.atom_name));
    // Divide before summing to keep even large finite source values bounded.
    labelled
        .iter()
        .map(|row| row.occupancy.unwrap_or(0.0) / labelled.len() as f64)
        .sum()
}

fn labels_of(rows: &[&AtomRow]) -> BTreeSet<String> {
    rows.iter().filter_map(|row| row.alt_id.clone()).collect()
}

fn groups(
    residues: &[Residue<'_>],
    selection: &AltLocSelection,
    source_declared: bool,
) -> Result<Vec<Vec<usize>>, FormatError> {
    let indices = residues
        .iter()
        .enumerate()
        .map(|(index, residue)| (&residue.id, index))
        .collect::<BTreeMap<_, _>>();
    let mut joined = DisjointSets::new(residues.len());
    for id in selection
        .overrides
        .keys()
        .chain(selection.groups.iter().flatten())
    {
        if !indices.contains_key(id) || residues[indices[id]].labels.is_empty() {
            return Err(structure_error(
                DiagnosticKind::Inconsistent,
                None,
                format!(
                    "The alternate-location selection names {id}, which has no alternate locations."
                ),
            ));
        }
    }
    for group in &selection.groups {
        if group.len() < 2 || group.iter().collect::<BTreeSet<_>>().len() != group.len() {
            return Err(structure_error(
                DiagnosticKind::Inconsistent,
                None,
                "An alternate-location group names fewer than two distinct residues.",
            ));
        }
        if group.iter().any(|id| id.model_id != group[0].model_id) {
            return Err(structure_error(
                DiagnosticKind::Inconsistent,
                None,
                "An alternate-location group spans more than one coordinate model.",
            ));
        }
        let first = indices[&group[0]];
        for id in &group[1..] {
            joined.union_into(first, indices[id]);
        }
    }
    if source_declared {
        let mut models = BTreeMap::new();
        for (index, residue) in residues
            .iter()
            .enumerate()
            .filter(|(_, residue)| !residue.labels.is_empty())
        {
            let first = *models.entry(&residue.id.model_id).or_insert(index);
            joined.union_into(first, index);
        }
    }
    let mut groups = BTreeMap::<usize, Vec<usize>>::new();
    for (index, residue) in residues.iter().enumerate() {
        if !residue.labels.is_empty() {
            groups.entry(joined.find(index)).or_default().push(index);
        }
    }
    Ok(groups.into_values().collect())
}

struct Candidate<'a> {
    id: String,
    rows: Vec<Vec<&'a AtomRow>>,
    /// The atoms each residue lacks.
    missing: Vec<Missing>,
    score: f64,
    preferred: usize,
}

impl Candidate<'_> {
    fn missing_heavy(&self) -> usize {
        self.missing.iter().map(|missing| missing.heavy).sum()
    }
}

/// The selected rows as their positions in `rows` (each row's `row_index`)
/// with their sites' dense order, sorted by that order.
pub(in crate::io::macromolecular) fn select_alt_locations(
    rows: &[AtomRow],
    conformations: &BTreeMap<String, BTreeSet<String>>,
    policy: &AltLocPolicy,
    report: &mut StructureInterpretationReport,
    cancellation: Option<&Cancellation>,
) -> Result<Vec<(usize, usize)>, FormatError> {
    debug_assert!(rows
        .iter()
        .enumerate()
        .all(|(position, row)| row.row_index == position));
    let residues = residues(rows, cancellation)?;
    let selection = configuration(policy);
    if let Some(id) = &selection.source_conformation {
        if !conformations.contains_key(id) {
            return Err(structure_error(
                DiagnosticKind::Inconsistent,
                None,
                format!("Source conformation {id:?} does not exist."),
            ));
        }
    }
    let grouped = groups(&residues, &selection, !conformations.is_empty())?;
    poll(cancellation)?;
    let whole = whole_residue_alternatives(&residues, &selection, !conformations.is_empty());
    let left_out = if whole.contains(&true) {
        // The choices of the other residues say which places are taken.
        let mut scratch = StructureInterpretationReport::empty();
        let mut kept = Vec::new();
        for group in grouped.iter().filter(|group| !whole[group[0]]) {
            poll(cancellation)?;
            let alternatives = (residues[group[0]].labels.iter())
                .map(|label| (label.clone(), BTreeSet::from([label.clone()])))
                .collect();
            let chosen = choose(
                &residues,
                group,
                &selection,
                &alternatives,
                false,
                &mut scratch,
            )?;
            kept.extend(chosen.rows.into_iter().flatten());
        }
        residue_alternatives_left_out(&residues, &whole, &kept, &selection, report)
    } else {
        BTreeMap::new()
    };
    let mut selected = Vec::new();
    for (step, residue) in residues.iter().enumerate() {
        poll_every(cancellation, step)?;
        if residue.labels.is_empty() {
            if !residue.repeated.is_empty() {
                let mut atom_names = Vec::new();
                for row in &residue.repeated {
                    if !atom_names.contains(&row.atom_name) {
                        atom_names.push(row.atom_name.clone());
                    }
                }
                report
                    .issues
                    .push(StructureInterpretIssue::AtomNamesRepeated {
                        residue: residue.id.clone(),
                        atom_names,
                        source_lines: residue.repeated.iter().map(|row| row.line).collect(),
                    });
            }
            selected.extend(candidate_rows(residue, &BTreeSet::new())?);
        } else {
            if matches!(
                selection.default,
                AltLocPreference::ErrorOnAlternateLocations
            ) && !selection.overrides.contains_key(&residue.id)
            {
                return Err(selection_error(
                    residue,
                    DiagnosticKind::Unsupported,
                    "has alternate locations.",
                ));
            }
            let missing = residue
                .rows
                .iter()
                .filter(|row| row.alt_id.is_some() && row.occupancy.is_none())
                .map(|row| row.line)
                .collect::<Vec<_>>();
            if !missing.is_empty() {
                report
                    .issues
                    .push(StructureInterpretIssue::AlternateLocationOccupancyMissing {
                        residue: residue.id.clone(),
                        source_lines: missing,
                    });
            }
        }
    }
    for group in grouped {
        poll(cancellation)?;
        if let Some(reason) = left_out.get(&group[0]) {
            let residue = &residues[group[0]];
            report
                .issues
                .push(StructureInterpretIssue::ResidueAlternativeOmitted {
                    residue: residue.id.clone(),
                    component_id: residue.rows[0].comp_id.clone(),
                    alternative: residue.labels.first().cloned().unwrap_or_default(),
                    reason: reason.clone(),
                });
            report.alternate_locations.push(AltLocDecision {
                residue: residue.id.clone(),
                available_labels: residue.labels.iter().cloned().collect(),
                selected_labels: Vec::new(),
                reason: AltLocSelectionReason::ResidueOmitted,
                missing_atoms: Vec::new(),
                selected_source_lines: Vec::new(),
                omitted_source_lines: residue.rows.iter().map(|row| row.line).collect(),
            });
            continue;
        }
        let alternatives = if conformations.is_empty() {
            residues[group[0]]
                .labels
                .iter()
                .map(|label| (label.clone(), BTreeSet::from([label.clone()])))
                .collect()
        } else {
            conformations.clone()
        };
        let chosen = choose(
            &residues,
            &group,
            &selection,
            &alternatives,
            !conformations.is_empty(),
            report,
        )?;
        for ((index, retained), missing) in group.iter().zip(chosen.rows).zip(chosen.missing) {
            let residue = &residues[*index];
            let labels = labels_of(&retained);
            if !missing.names.is_empty() {
                report
                    .issues
                    .push(StructureInterpretIssue::AlternateLocationAtomsMissing {
                        residue: residue.id.clone(),
                        alternative: chosen.id.clone(),
                        missing_atoms: missing.names.clone(),
                    });
            }
            let kept = retained
                .iter()
                .map(|row| row.row_index)
                .collect::<BTreeSet<_>>();
            let omitted = residue
                .rows
                .iter()
                .filter(|row| !kept.contains(&row.row_index))
                .collect::<Vec<_>>();
            for row in &omitted {
                report
                    .issues
                    .push(StructureInterpretIssue::AlternateLocationOmitted {
                        atom_name: row.atom_name.clone(),
                        alt_id: row.alt_id.clone(),
                        residue: residue.id.clone(),
                        source_line: row.line,
                    });
            }
            let reason = if !conformations.is_empty() {
                AltLocSelectionReason::SourceConformation {
                    id: chosen.id.clone(),
                }
            } else if selection.overrides.contains_key(&residue.id)
                || matches!(selection.default, AltLocPreference::SelectLabel(_))
            {
                AltLocSelectionReason::ExactSelection
            } else if let AltLocPreference::PreferLabel(label) = &selection.default {
                if labels.contains(label) {
                    AltLocSelectionReason::PreferredLabel
                } else {
                    AltLocSelectionReason::PreferredLabelUnavailable
                }
            } else {
                AltLocSelectionReason::HighestOccupancy
            };
            report.alternate_locations.push(AltLocDecision {
                residue: residue.id.clone(),
                available_labels: residue.labels.iter().cloned().collect(),
                selected_labels: labels.into_iter().collect(),
                reason,
                missing_atoms: missing.names,
                selected_source_lines: retained.iter().map(|row| row.line).collect(),
                omitted_source_lines: omitted.iter().map(|row| row.line).collect(),
            });
            selected.extend(retained);
        }
    }
    let dropped = shared_hydrogen_sites(&residues, &selected, report);
    selected.retain(|row| !dropped.contains(&row.row_index));
    // Dense atom order follows each site's first source occurrence, independently
    // of which alternative's row supplied its coordinates. Rows without
    // alternatives are their sites' only rows.
    let mut site_orders = BTreeMap::new();
    for residue in residues.iter().filter(|residue| !residue.labels.is_empty()) {
        poll(cancellation)?;
        let mut first = BTreeMap::<(&str, &str), usize>::new();
        for row in &residue.rows {
            let order = *first
                .entry((row.comp_id.as_str(), row.atom_name.as_str()))
                .or_insert(row.row_index);
            site_orders.insert(row.row_index, order);
        }
    }
    let mut selected = selected
        .into_iter()
        .enumerate()
        .map(|(step, row)| {
            poll_every(cancellation, step)?;
            let order = site_orders
                .get(&row.row_index)
                .copied()
                .unwrap_or(row.row_index);
            Ok((row.row_index, order))
        })
        .collect::<Result<Vec<_>, FormatError>>()?;
    poll(cancellation)?;
    selected.sort_by_key(|&(_, order)| order);
    Ok(selected)
}

/// Atoms of two alternate locations nearer than this, in ångström, are at
/// one place: no two atoms that are not bonded come this close, a hydrogen
/// bond's oxygens stay 2.4 Å apart.
const SAME_PLACE: f64 = 2.2;

/// Which residues are alternatives as a whole: every atom carries the one
/// label the residue has, as an inhibitor modelled at the place of a sulfate
/// or a water at the place of a side chain's other conformation. Residues of
/// polymers and oligosaccharides are not: their neighbours' alternatives lie
/// at bonding distance. Neither are residues the selection names, and none
/// is where the source declares its combinations.
fn whole_residue_alternatives(
    residues: &[Residue<'_>],
    selection: &AltLocSelection,
    source_declared: bool,
) -> Vec<bool> {
    residues
        .iter()
        .map(|residue| {
            !source_declared
                && !selection.overlapping_residues_kept
                && residue.labels.len() == 1
                && residue.rows.iter().all(|row| {
                    row.alt_id.is_some()
                        && matches!(row.kind, EntityKind::NonPolymer | EntityKind::Water)
                })
                && !selection.overrides.contains_key(&residue.id)
                && !selection
                    .groups
                    .iter()
                    .flatten()
                    .any(|id| *id == residue.id)
        })
        .collect()
}

/// The atoms that say where a residue is: all but hydrogens, or all of a
/// residue of hydrogens only.
fn place<'a, 'r>(rows: &'r [&'a AtomRow]) -> impl Iterator<Item = &'a AtomRow> + 'r {
    let heavy = rows.iter().any(|row| row.element.atomic_number() != 1);
    rows.iter()
        .copied()
        .filter(move |row| !heavy || row.element.atomic_number() != 1)
}

/// The cell of a grid of [`SAME_PLACE`] that holds a point.
fn cell(point: crate::math::Point3) -> [i64; 3] {
    [point.x, point.y, point.z].map(|value| (value / SAME_PLACE).floor() as i64)
}

/// The residues that are alternatives as a whole (`whole`) and are left out,
/// with the reason: each lies at the place of atoms of another label that
/// are kept. `kept` holds the rows the other residues keep. Among residues
/// that are alternatives of each other, the label the selection prefers
/// stays, then the most occupied, then the first by label; an equal
/// occupancy is reported.
fn residue_alternatives_left_out(
    residues: &[Residue<'_>],
    whole: &[bool],
    kept: &[&AtomRow],
    selection: &AltLocSelection,
    report: &mut StructureInterpretationReport,
) -> BTreeMap<usize, ResidueAlternativeReason> {
    let label = |index: usize| residues[index].labels.first().expect("a labelled residue");
    let near = |a: &AtomRow, b: &AtomRow| {
        a.model_id == b.model_id
            && matches!((a.point, b.point), (Some(a), Some(b))
                if (a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)
                    < SAME_PLACE.powi(2))
    };
    // Every labelled atom that may take a place, by grid cell: those kept
    // already, without a residue, and those of the residues in question.
    // Hydrogens take no place: the hydrogen of a kept hydroxyl lies 1.7 Å
    // from the water it binds.
    let mut grid = BTreeMap::<[i64; 3], Vec<(Option<usize>, &AtomRow)>>::new();
    for row in kept
        .iter()
        .filter(|row| row.alt_id.is_some() && row.element.atomic_number() != 1)
    {
        if let Some(point) = row.point {
            grid.entry(cell(point)).or_default().push((None, row));
        }
    }
    let members = (0..residues.len())
        .filter(|&index| whole[index])
        .collect::<Vec<_>>();
    for &index in &members {
        for row in place(&residues[index].rows) {
            if let Some(point) = row.point {
                grid.entry(cell(point))
                    .or_default()
                    .push((Some(index), row));
            }
        }
    }
    let mut left_out = BTreeMap::new();
    // Pairs of residues in question at one place, with different labels.
    let mut pairs = BTreeSet::new();
    for &index in &members {
        for row in place(&residues[index].rows) {
            let Some(point) = row.point else {
                continue;
            };
            let [x, y, z] = cell(point);
            for (dx, dy, dz) in (-1..=1)
                .flat_map(|dx| (-1..=1).flat_map(move |dy| (-1..=1).map(move |dz| (dx, dy, dz))))
            {
                let Some(others) = grid.get(&[x + dx, y + dy, z + dz]) else {
                    continue;
                };
                for &(other_index, other) in others {
                    if other.alt_id.as_ref() == Some(label(index)) || !near(row, other) {
                        continue;
                    }
                    match other_index {
                        Some(other_index) => {
                            pairs.insert((index.min(other_index), index.max(other_index)));
                        }
                        None => {
                            left_out.entry(index).or_insert_with(|| {
                                ResidueAlternativeReason::PlaceTaken {
                                    residue: SourceResidueId::of(other),
                                    component_id: other.comp_id.clone(),
                                    alternative: other.alt_id.clone().unwrap_or_default(),
                                }
                            });
                        }
                    }
                }
            }
        }
    }
    // Residues that are alternatives of each other keep one label.
    let mut joined = DisjointSets::new(residues.len());
    for &(a, b) in &pairs {
        if !left_out.contains_key(&a) && !left_out.contains_key(&b) {
            joined.union_into(a, b);
        }
    }
    let mut sites = BTreeMap::<usize, Vec<usize>>::new();
    for &index in &members {
        if !left_out.contains_key(&index) {
            sites.entry(joined.find(index)).or_default().push(index);
        }
    }
    let preferred = match &selection.default {
        AltLocPreference::SelectLabel(label) | AltLocPreference::PreferLabel(label) => Some(label),
        _ => None,
    };
    for site in sites.into_values().filter(|site| site.len() > 1) {
        // The mean occupancy of the residues of each label.
        let mut labels = BTreeMap::<&String, (f64, usize)>::new();
        for &index in &site {
            let entry = labels.entry(label(index)).or_default();
            entry.0 += score(&residues[index].rows);
            entry.1 += 1;
        }
        let mut ranked = labels
            .into_iter()
            .map(|(label, (sum, count))| (Some(label) == preferred, sum / count as f64, label))
            .collect::<Vec<_>>();
        ranked.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.total_cmp(&a.1))
                .then_with(|| a.2.cmp(b.2))
        });
        let (first, occupancy, chosen) = ranked[0];
        let tied = ranked
            .iter()
            .filter(|other| other.0 == first && other.1.total_cmp(&occupancy).is_eq())
            .map(|other| other.2.clone())
            .collect::<Vec<_>>();
        if tied.len() > 1 {
            report
                .issues
                .push(StructureInterpretIssue::AlternateLocationOccupancyTie {
                    residues: site
                        .iter()
                        .map(|&index| residues[index].id.clone())
                        .collect(),
                    alternatives: tied,
                });
        }
        let keeper = site
            .iter()
            .copied()
            .find(|&index| label(index) == chosen)
            .expect("the chosen label is a residue's");
        for &index in site.iter().filter(|&&index| label(index) != chosen) {
            // The residue of the kept label it shares a place with, or the
            // first kept one of the site.
            let partner = pairs
                .iter()
                .filter_map(|&(a, b)| match (a == index, b == index) {
                    (true, _) => Some(b),
                    (_, true) => Some(a),
                    _ => None,
                })
                .find(|&other| label(other) == chosen && !left_out.contains_key(&other))
                .unwrap_or(keeper);
            left_out.insert(
                index,
                ResidueAlternativeReason::PlaceTaken {
                    residue: residues[partner].id.clone(),
                    component_id: residues[partner].rows[0].comp_id.clone(),
                    alternative: chosen.clone(),
                },
            );
        }
    }
    left_out
}

/// The hydrogen site of a row of a hydrogen or deuterium.
fn hydrogen_site(row: &AtomRow) -> HydrogenSite<'_> {
    (
        row.isotope == Some(2),
        row.occupancy,
        row.alt_id.as_deref(),
        row.point,
    )
}

/// The selected rows that alternate with another selected row at one
/// hydrogen site: of a deuterium and a hydrogen of one residue that share a
/// site (see [`share_hydrogen_site`]), the one with the smaller occupancy,
/// the hydrogen on a tie. Each is reported as an omitted alternate.
fn shared_hydrogen_sites(
    residues: &[Residue<'_>],
    selected: &[&AtomRow],
    report: &mut StructureInterpretationReport,
) -> BTreeSet<usize> {
    let selected = selected
        .iter()
        .map(|row| row.row_index)
        .collect::<BTreeSet<_>>();
    let mut dropped = BTreeSet::new();
    for residue in residues {
        let hydrogens =
            residue.rows.iter().copied().filter(|row| {
                row.element.atomic_number() == 1 && selected.contains(&row.row_index)
            });
        let (deuterium, protium): (Vec<_>, Vec<_>) =
            hydrogens.partition(|row| row.isotope == Some(2));
        let mut paired = vec![false; protium.len()];
        for deuterium in deuterium {
            let Some(index) = protium.iter().enumerate().position(|(index, other)| {
                !paired[index]
                    && share_hydrogen_site(hydrogen_site(deuterium), hydrogen_site(other))
            }) else {
                continue;
            };
            paired[index] = true;
            let protium = protium[index];
            let omitted = if protium.occupancy.unwrap_or(1.0) > deuterium.occupancy.unwrap_or(1.0) {
                deuterium
            } else {
                protium
            };
            dropped.insert(omitted.row_index);
            report
                .issues
                .push(StructureInterpretIssue::AlternateLocationOmitted {
                    atom_name: omitted.atom_name.clone(),
                    alt_id: omitted.alt_id.clone(),
                    residue: residue.id.clone(),
                    source_line: omitted.line,
                });
        }
    }
    dropped
}

/// The best alternative of the residues of `group`: a complete one that meets
/// the selection, or where there is none, the incomplete one that lacks the
/// fewest heavy atoms.
fn choose<'a>(
    residues: &[Residue<'a>],
    group: &[usize],
    selection: &AltLocSelection,
    alternatives: &BTreeMap<String, BTreeSet<String>>,
    source_declared: bool,
    report: &mut StructureInterpretationReport,
) -> Result<Candidate<'a>, FormatError> {
    let reported = report.issues.len();
    let mut candidates = Vec::new();
    let mut last_error = None;
    for accept_incomplete in [false, true] {
        // The second pass reports the alternatives anew.
        report.issues.truncate(reported);
        (candidates, last_error) = candidates_of(
            residues,
            group,
            selection,
            alternatives,
            source_declared,
            accept_incomplete,
            report,
        )?;
        if !candidates.is_empty() {
            break;
        }
    }
    if candidates.is_empty() {
        return Err(last_error.unwrap_or_else(|| {
            selection_error(
                &residues[group[0]],
                DiagnosticKind::Inconsistent,
                format!(
                    "has no alternate location that meets the selection. It has {}.",
                    alternatives
                        .keys()
                        .map(|id| format!("{id:?}"))
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
            )
        }));
    }
    let rank = |a: &Candidate<'_>, b: &Candidate<'_>| {
        a.missing_heavy()
            .cmp(&b.missing_heavy())
            .then_with(|| b.preferred.cmp(&a.preferred))
            .then_with(|| b.score.total_cmp(&a.score))
    };
    candidates.sort_by(|a, b| rank(a, b).then_with(|| a.id.cmp(&b.id)));
    let best = candidates.remove(0);
    let tied = std::iter::once(&best)
        .chain(&candidates)
        .filter(|candidate| rank(candidate, &best).is_eq())
        .map(|candidate| candidate.id.clone())
        .collect::<Vec<_>>();
    // The other incomplete alternatives are not read.
    for candidate in &candidates {
        for (index, missing) in group.iter().zip(&candidate.missing) {
            if !missing.names.is_empty() {
                report
                    .issues
                    .push(StructureInterpretIssue::AlternateLocationIncomplete {
                        residue: residues[*index].id.clone(),
                        alternative: candidate.id.clone(),
                        missing_atoms: missing.names.clone(),
                    });
            }
        }
    }
    if tied.len() > 1 {
        report
            .issues
            .push(StructureInterpretIssue::AlternateLocationOccupancyTie {
                residues: group
                    .iter()
                    .map(|index| residues[*index].id.clone())
                    .collect(),
                alternatives: tied,
            });
    }
    Ok(best)
}

/// The alternatives of the residues of `group` that meet the selection, and
/// the error of the last one whose sites clash. Reports each excluded one, an
/// incomplete one only when `accept_incomplete` is off.
#[allow(clippy::type_complexity)]
fn candidates_of<'a>(
    residues: &[Residue<'a>],
    group: &[usize],
    selection: &AltLocSelection,
    alternatives: &BTreeMap<String, BTreeSet<String>>,
    source_declared: bool,
    accept_incomplete: bool,
    report: &mut StructureInterpretationReport,
) -> Result<(Vec<Candidate<'a>>, Option<FormatError>), FormatError> {
    let mut candidates = Vec::new();
    let mut last_error = None;
    for (id, labels) in alternatives {
        if selection
            .source_conformation
            .as_ref()
            .is_some_and(|wanted| wanted != id)
        {
            continue;
        }
        let mut candidate = Candidate {
            id: id.clone(),
            rows: Vec::new(),
            missing: Vec::new(),
            score: 0.0,
            preferred: 0,
        };
        let mut valid = true;
        for index in group {
            let residue = &residues[*index];
            let retained = match candidate_rows(residue, labels) {
                Ok(rows) => rows,
                Err(error) => {
                    if source_declared {
                        report.issues.push(
                            StructureInterpretIssue::AlternateLocationCombinationRejected {
                                residue: residue.id.clone(),
                                alternative: id.clone(),
                                reason: error.message().to_owned(),
                            },
                        );
                    }
                    last_error = Some(error);
                    valid = false;
                    break;
                }
            };
            let missing = missing_atoms(residue, &retained);
            let incomplete = !accept_incomplete && !missing.names.is_empty();
            if incomplete {
                report
                    .issues
                    .push(StructureInterpretIssue::AlternateLocationIncomplete {
                        residue: residue.id.clone(),
                        alternative: id.clone(),
                        missing_atoms: missing.names.clone(),
                    });
            }
            if retained.is_empty() || incomplete {
                if source_declared && retained.is_empty() {
                    report.issues.push(
                        StructureInterpretIssue::AlternateLocationCombinationRejected {
                            residue: residue.id.clone(),
                            alternative: id.clone(),
                            reason: "The combination has no alternate location of this residue."
                                .into(),
                        },
                    );
                }
                valid = false;
                break;
            }
            let selected_labels = labels_of(&retained);
            let exact = selection
                .overrides
                .get(&residue.id)
                .or(match &selection.default {
                    AltLocPreference::SelectLabel(label) => Some(label),
                    _ => None,
                });
            if let Some(label) = exact {
                if selected_labels.len() != 1 || !selected_labels.contains(label) {
                    valid = false;
                    break;
                }
            } else {
                match &selection.default {
                    AltLocPreference::ErrorOnAlternateLocations => {
                        return Err(selection_error(
                            residue,
                            DiagnosticKind::Unsupported,
                            "has alternate locations.",
                        ))
                    }
                    AltLocPreference::PreferLabel(label) if selected_labels.contains(label) => {
                        candidate.preferred += 1
                    }
                    _ => {}
                }
            }
            candidate.score += score(&retained) / group.len() as f64;
            candidate.rows.push(retained);
            candidate.missing.push(missing);
        }
        // Source combinations must also satisfy user-declared same-label groups.
        if valid && source_declared {
            for linked in &selection.groups {
                if linked[0].model_id != residues[group[0]].id.model_id {
                    continue;
                }
                let mut common = None;
                for residue_id in linked {
                    let offset = group
                        .iter()
                        .position(|index| &residues[*index].id == residue_id)
                        .expect("validated source group");
                    let labels = labels_of(&candidate.rows[offset]);
                    if labels.len() != 1 || common.as_ref().is_some_and(|value| value != &labels) {
                        valid = false;
                        break;
                    }
                    common = Some(labels);
                }
            }
        }
        if valid {
            candidates.push(candidate);
        }
    }
    Ok((candidates, last_error))
}
