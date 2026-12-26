//! Interpretation of macromolecular structure sources, mmCIF data blocks and
//! PDB entries, through one pipeline: atom sites, alternate locations,
//! coordinate models, connection records, and connectivity resolution.
mod altloc;
mod assemblies;
mod atom_site;
mod build;
mod connections;
pub(super) mod connectivity;
mod crystal;
pub(super) mod disulfides;
mod entity;
mod follow_edit;
use crate::algorithms::is_metal;
mod mmcif;
pub(super) mod pdb;
mod sequences;
mod structure_set;
mod types;

use crate::cif::structure_error;
use crate::crystal::Crystal;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::diagnostics::{Cancellation, DiagnosticKind, FormatError};
use crate::math::{CellParameters, PeriodicCell, PeriodicCellError};
use crate::structure::StructureBuilder;
use crate::units::{Quantity, ANGSTROM, DEGREE, SQUARE_ANGSTROM, SQUARE_NANOMETER};

use super::definition_reuse::DefinitionReuse;
use altloc::select_alt_locations;
use atom_site::AtomRow;
use build::{build_molecule, build_topology_hierarchy, graph_error, group_rows};
use connections::{
    resolve_connections, ConnectionRecord, DeclaredConnection, InstanceUnion, ResolvedConnections,
};
use connectivity::{inference::unobserved_hydrogens, ConnectivityCatalog};

pub use altloc::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, ResidueAlternativeReason, SourceResidueId, SourceResiduePosition,
};
pub use assemblies::{
    Assembly, AssemblyBond, AssemblyCopy, AssemblyCorrespondence, AssemblyCut, AssemblyError,
    AssemblyGenerator, AssemblyOperation, AssemblyReport, AssemblyStereoLoss, AssemblyStructure,
};
pub use crystal::{CrystalIssue, SymmetryLink};
pub use entity::EntityKind;
pub(crate) use mmcif::{
    alternate_location_inventory, interpret_mmcif, interpret_mmcif_block,
    interpret_mmcif_conformations, interpret_mmcif_conformations_block,
    interpret_mmcif_structure_set, interpret_mmcif_structure_set_block,
};
pub(crate) use pdb::{
    interpret_pdb, interpret_pdb_conformations, interpret_pdb_structure_set,
    pdb_alternate_locations,
};
pub use sequences::{
    EntityMonomer, EntityPolymerType, PolymerEntity, PolymerEntityInstance, SequencePosition,
    SequenceSource,
};
pub(in crate::io) use types::{poll, poll_every};
pub use types::{
    AssemblyOmissionReason, AtomProvenance, BondEvidence, BondProvenance, CellOmissionReason,
    ConflictingSelector, ConnectionResolutionReason, ConnectivityOptions, CoordinationProvenance,
    EntityMetadataPolicy, InstanceProvenance, ModelSelection, NumberField, SourcedStructure,
    SourcedStructureError, SourcedStructureSet, StructureInterpretIssue, StructureInterpretOptions,
    StructureInterpretation, StructureInterpretationReport, StructureProvenance,
    StructureSetInterpretOptions, StructureSetInterpretation, UnknownElementPolicy,
};

/// The cell PDB records for structures without a crystal lattice, such as
/// NMR and EM models.
const PLACEHOLDER_CELL: [f64; 6] = [1.0, 1.0, 1.0, 90.0, 90.0, 90.0];

/// The structure's periodic cell from stated lengths in angstroms, angles in
/// degrees, and the space groups the source names, or why they are not one.
///
/// The coordinates are a whole unit cell only in space group P 1 or when no
/// space group is declared. Under another space group they are an asymmetric
/// unit, whose translates alone are not the crystal. PDB's 1 Å placeholder
/// cube is no cell, and neither are incomplete parameters. mmCIF `_cell` and
/// PDB `CRYST1` follow this one rule.
fn stated_cell(
    parameters: [Option<f64>; 6],
    space_groups: &[&str],
) -> Result<Result<PeriodicCell, CellOmissionReason>, PeriodicCellError> {
    let [Some(a), Some(b), Some(c), Some(alpha), Some(beta), Some(gamma)] = parameters else {
        return Ok(Err(CellOmissionReason::Incomplete));
    };
    if let Some(name) = space_groups.iter().find(|name| {
        !name
            .split_whitespace()
            .collect::<String>()
            .eq_ignore_ascii_case("P1")
    }) {
        return Ok(Err(CellOmissionReason::SpaceGroup {
            name: (*name).to_owned(),
        }));
    }
    if [a, b, c, alpha, beta, gamma] == PLACEHOLDER_CELL {
        return Ok(Err(CellOmissionReason::Placeholder));
    }
    PeriodicCell::from_parameters(CellParameters {
        lengths: Quantity::new([a, b, c], ANGSTROM),
        angles: Quantity::new([alpha, beta, gamma], DEGREE),
    })
    .map(Ok)
}

/// Everything interpretation reads from one source, an mmCIF data block or a
/// PDB entry, typed once before any coordinate model or alternative is chosen.
struct SourceContent {
    /// The data block name or PDB entry code.
    name: String,
    entity_definitions: usize,
    rows: Vec<AtomRow>,
    /// Source-declared alternate-location combinations.
    conformations: BTreeMap<String, BTreeSet<String>>,
    /// Polymer chains in declared order.
    polymer_order: BTreeMap<String, usize>,
    connections: Vec<ConnectionRecord>,
    catalog: ConnectivityCatalog,
    /// The periodic cell of every coordinate model, if the source has one.
    cell: Option<PeriodicCell>,
    /// The space group whose asymmetric unit the coordinates are.
    space_group: Option<String>,
    /// The crystal the source states, P 1 included.
    crystal: Option<Crystal>,
    /// Issues found while reading the source.
    issues: Vec<StructureInterpretIssue>,
    /// The polymer entities the source states, not yet placed in a structure.
    polymer_entities: Vec<PolymerEntity>,
    /// The biological assemblies the source states.
    assemblies: Vec<Assembly>,
}

fn interpret_source(
    source: SourceContent,
    options: &StructureInterpretOptions,
) -> Result<StructureInterpretation, FormatError> {
    let mut prepared = PreparedSource::new(
        source,
        options.altloc_policy(),
        options.cancellation().cloned(),
    )?;
    let model_id = match &options.model_selection() {
        ModelSelection::RequireSingle if prepared.model_sizes.len() == 1 => {
            prepared.model_sizes[0].0.clone()
        }
        ModelSelection::RequireSingle => {
            return Err(structure_error(
                DiagnosticKind::Inconsistent,
                None,
                format!(
                    "The input has {} coordinate models. Select one.",
                    prepared.model_sizes.len(),
                ),
            ))
        }
        ModelSelection::First => prepared.model_sizes[0].0.clone(),
        ModelSelection::Select(id) => id.clone(),
    };
    prepared.interpret_model(&model_id)
}

#[derive(Default)]
struct ModelRows {
    all: Vec<AtomRow>,
    /// Selected rows as positions in `all` with their sites' dense order, in
    /// that order.
    selected: Vec<(usize, usize)>,
}

/// Shared interpretation of one source; each model's rows are consumed once.
struct PreparedSource {
    models: BTreeMap<String, ModelRows>,
    model_sizes: Vec<(String, usize)>,
    provenance: StructureProvenance,
    report: StructureInterpretationReport,
    polymer_order: BTreeMap<String, usize>,
    connections: Vec<ConnectionRecord>,
    catalog: ConnectivityCatalog,
    cell: Option<PeriodicCell>,
    polymer_entities: Vec<PolymerEntity>,
    cancellation: Option<Cancellation>,
}

impl PreparedSource {
    fn new(
        source: SourceContent,
        altloc_policy: &AltLocPolicy,
        cancellation: Option<Cancellation>,
    ) -> Result<Self, FormatError> {
        let SourceContent {
            name,
            entity_definitions,
            rows,
            conformations,
            polymer_order,
            connections,
            catalog,
            cell,
            space_group,
            crystal,
            issues,
            polymer_entities,
            assemblies,
        } = source;
        let mut report = StructureInterpretationReport {
            issues,
            ..StructureInterpretationReport::empty()
        };
        // Alternate-location validation still covers the complete source,
        // including models omitted from the eventual projection.
        let selected = select_alt_locations(
            &rows,
            &conformations,
            altloc_policy,
            &mut report,
            cancellation.as_ref(),
        )?;
        // Models in source order, each source row's model, and each model's
        // row count.
        let mut model_ids = Vec::<String>::new();
        let mut model_sizes = Vec::<usize>::new();
        let mut indices = BTreeMap::<&str, usize>::new();
        let mut row_models = Vec::with_capacity(rows.len());
        for (step, row) in rows.iter().enumerate() {
            poll_every(cancellation.as_ref(), step)?;
            let index = match row_models.last() {
                Some(&index) if model_ids[index] == row.model_id => index,
                _ => *indices.entry(&row.model_id).or_insert_with(|| {
                    model_ids.push(row.model_id.clone());
                    model_sizes.push(0);
                    model_ids.len() - 1
                }),
            };
            model_sizes[index] += 1;
            row_models.push(index);
        }
        drop(indices);
        let mut model_rows = model_sizes
            .iter()
            .map(|&size| ModelRows {
                all: Vec::with_capacity(size),
                selected: Vec::new(),
            })
            .collect::<Vec<_>>();
        // Each source row's position in its model's rows.
        let mut positions = Vec::with_capacity(rows.len());
        for (step, (row, &model)) in rows.into_iter().zip(&row_models).enumerate() {
            poll_every(cancellation.as_ref(), step)?;
            let rows = &mut model_rows[model].all;
            positions.push(rows.len());
            rows.push(row);
        }
        for (step, (row, order)) in selected.into_iter().enumerate() {
            poll_every(cancellation.as_ref(), step)?;
            model_rows[row_models[row]]
                .selected
                .push((positions[row], order));
        }
        let model_sizes = model_ids
            .iter()
            .cloned()
            .zip(model_sizes)
            .collect::<Vec<_>>();
        let models = model_ids
            .into_iter()
            .zip(model_rows)
            .collect::<BTreeMap<_, _>>();
        let provenance = StructureProvenance {
            block_name: name,
            entity_definitions,
            coordinate_models: model_sizes.len(),
            space_group,
            crystal,
            assemblies,
            ..StructureProvenance::default()
        };
        Ok(Self {
            models,
            model_sizes,
            provenance,
            report,
            polymer_order,
            connections,
            catalog,
            cell,
            polymer_entities,
            cancellation,
        })
    }

    fn interpret_model(&mut self, model_id: &str) -> Result<StructureInterpretation, FormatError> {
        poll(self.cancellation.as_ref())?;
        let rows = self.models.remove(model_id).ok_or_else(|| {
            structure_error(
                DiagnosticKind::Inconsistent,
                None,
                format!("Coordinate model {model_id:?} does not exist."),
            )
        })?;
        if let Some(row) = rows
            .selected
            .iter()
            .map(|&(position, _)| &rows.all[position])
            .find(|row| row.point.is_none())
        {
            return Err(structure_error(
                DiagnosticKind::InvalidValue,
                Some(row.line),
                format!(
                    "Atom {:?} has no complete position in coordinate model {model_id:?}.",
                    row.atom_name,
                ),
            ));
        }
        let mut provenance = self.provenance.clone();
        provenance.selected_model = Some(model_id.to_owned());
        let mut report = self.report.clone();
        report
            .alternate_locations
            .retain(|choice| choice.residue.model_id == model_id);
        report.issues.retain(|issue| match issue {
            StructureInterpretIssue::AlternateLocationOmitted { residue, .. }
            | StructureInterpretIssue::AlternateLocationIncomplete { residue, .. }
            | StructureInterpretIssue::AlternateLocationAtomsMissing { residue, .. }
            | StructureInterpretIssue::ResidueAlternativeOmitted { residue, .. }
            | StructureInterpretIssue::UnknownElementOmitted { residue, .. }
            | StructureInterpretIssue::AlternateLocationCombinationRejected { residue, .. }
            | StructureInterpretIssue::AlternateLocationOccupancyMissing { residue, .. }
            | StructureInterpretIssue::AtomNamesRepeated { residue, .. } => {
                residue.model_id == model_id
            }
            StructureInterpretIssue::AlternateLocationOccupancyTie { residues, .. } => {
                residues.iter().any(|residue| residue.model_id == model_id)
            }
            _ => true,
        });
        for (ignored, count) in &self.model_sizes {
            if ignored != model_id {
                provenance.ignored_coordinate_models.push(ignored.clone());
                report
                    .issues
                    .push(StructureInterpretIssue::CoordinateModelIgnored {
                        model_id: ignored.clone(),
                        atom_site_rows: *count,
                    });
            }
        }
        publish_structure(self, rows, provenance, report).map(|mut interpretation| {
            interpretation.provenance.polymer_entities = sequences::place_polymer_entities(
                &self.polymer_entities,
                interpretation.structure.topology(),
            );
            interpretation
        })
    }
}

/// Drops the hydrogens nobody observed ([`unobserved_hydrogens`]), which
/// decide no protonation. A source whose occupancies are all zero states
/// none, and keeps its hydrogens.
fn omit_unobserved_hydrogens(
    rows: &[AtomRow],
    mut selected: Vec<(usize, usize)>,
    model_id: &str,
    report: &mut StructureInterpretationReport,
) -> Vec<(usize, usize)> {
    let residue = |row: &AtomRow| {
        (
            row.asym_id.clone(),
            row.residue_key.clone(),
            row.comp_id.clone(),
        )
    };
    let unobserved = unobserved_hydrogens(selected.iter().map(|&(position, _)| {
        let row = &rows[position];
        let residue = (&row.asym_id, &row.residue_key, &row.comp_id);
        (residue, row.element, row.occupancy)
    }));
    let mut unobserved = unobserved.into_iter();
    let mut omitted = BTreeMap::<_, (SourceResidueId, Vec<String>)>::new();
    selected.retain(|&(position, _)| {
        let row = &rows[position];
        let unobserved = unobserved.next() == Some(true);
        if unobserved {
            omitted
                .entry(residue(row))
                .or_insert_with(|| {
                    (
                        SourceResidueId::new(
                            model_id,
                            &row.asym_id,
                            SourceResidueId::naming_chain(
                                row.label_asym_id.as_deref(),
                                row.label_seq_id,
                                row.auth_asym_id.as_deref(),
                            ),
                            row.label_seq_id,
                            row.auth_seq_id.as_deref(),
                            row.insertion_code.as_deref(),
                            row.occurrence,
                            &row.comp_id,
                        ),
                        Vec::new(),
                    )
                })
                .1
                .push(row.atom_name.clone());
        }
        !unobserved
    });
    for (residue, atoms) in omitted.into_values() {
        report
            .issues
            .push(StructureInterpretIssue::ZeroOccupancyHydrogens { residue, atoms });
    }
    selected
}

/// Builds the structure of one coordinate model's `rows`, which are taken
/// out of `source`, and completes its provenance and report.
fn publish_structure(
    source: &PreparedSource,
    rows: ModelRows,
    mut provenance: StructureProvenance,
    mut report: StructureInterpretationReport,
) -> Result<StructureInterpretation, FormatError> {
    let PreparedSource {
        polymer_order: polymer_asym_order,
        connections,
        catalog,
        cell,
        ..
    } = source;
    let cancellation = source.cancellation.as_ref();
    let ModelRows {
        all: rows,
        selected,
    } = rows;
    let selected_model = provenance
        .selected_model
        .as_deref()
        .expect("selected model is recorded")
        .to_owned();
    let selected = omit_unobserved_hydrogens(&rows, selected, &selected_model, &mut report);
    let selected_rows = selected
        .iter()
        .map(|&(position, _)| &rows[position])
        .collect::<Vec<_>>();
    let mut union = InstanceUnion::new(selected_rows.iter().map(|row| row.instance_key.as_str()));
    let ResolvedConnections {
        bonds: mut connections,
        coordination,
        symmetry_links,
    } = resolve_connections(
        connections,
        &selected_rows,
        &rows,
        &selected_model,
        provenance.crystal.as_ref(),
        &mut union,
        &mut report,
        cancellation,
    )?;
    if catalog.infers_bonds_from_distance() {
        disulfides::infer_disulfides(
            &selected_rows,
            &mut connections,
            &coordination,
            &mut union,
            &mut report,
            cancellation,
        )?;
    }
    drop(selected_rows);
    // Selected rows move out of the model's rows, which are not needed again.
    let mut rows = rows.into_iter().map(Some).collect::<Vec<_>>();
    let mut selected = selected
        .into_iter()
        .map(|(position, order)| {
            let mut row = rows[position].take().expect("a row is selected once");
            row.site_order = order;
            row
        })
        .collect::<Vec<_>>();
    drop(rows);
    let groups = group_rows(&selected, &mut union, polymer_asym_order, cancellation)?;
    let mut group_connections = BTreeMap::<String, Vec<&DeclaredConnection>>::new();
    for (step, connection) in connections.iter().enumerate() {
        poll_every(cancellation, step)?;
        group_connections
            .entry(union.find(&connection.instance_key).to_owned())
            .or_default()
            .push(connection);
    }
    // Coordination partners by their sites' dense order, which the built
    // atoms' provenance carries as their source order.
    let site_orders = if coordination.is_empty() {
        HashMap::new()
    } else {
        let partners = coordination
            .iter()
            .flat_map(|record| record.rows)
            .collect::<HashSet<_>>();
        selected
            .iter()
            .filter(|row| partners.contains(&row.row_index))
            .map(|row| (row.row_index, row.site_order))
            .collect::<HashMap<_, _>>()
    };
    let link_sites = crystal::link_site_orders(&symmetry_links, &selected);
    let mut coordinated = HashMap::<usize, usize>::new();
    for record in &coordination {
        for row in record.rows {
            *coordinated.entry(site_orders[&row]).or_default() += 1;
        }
    }
    let mut builder = StructureBuilder::new();
    let mut definitions = DefinitionReuse::new();
    let mut qualified_atom_data = Vec::new();
    for group in groups {
        poll(cancellation)?;
        let declared = group_connections.remove(group.root()).unwrap_or_default();
        let mut built = build_molecule(group, &mut selected, &declared, cancellation)?;
        built.complete_connectivity(catalog, &coordinated, &mut report, cancellation)?;
        for built in built.publish_components(cancellation)? {
            let labels = built.provenance.atom_labels(built.molecule.atom_count());
            let definition = definitions
                .definition(&mut builder, built.molecule, labels)
                .map_err(graph_error)?;
            let id = builder
                .add_instance(definition, &built.positions)
                .map_err(graph_error)?;
            poll(cancellation)?;
            let (instance, bonds, atom_data) = built.provenance.qualify(id);
            provenance.instances.push(instance);
            report.bonds.extend(bonds);
            qualified_atom_data.extend(atom_data);
        }
    }
    poll(cancellation)?;
    if !coordination.is_empty() {
        let atoms = provenance
            .instances
            .iter()
            .flat_map(|instance| instance.atoms.iter())
            .filter(|atom| coordinated.contains_key(&atom.source_order))
            .map(|atom| (atom.source_order, atom.atom))
            .collect::<HashMap<_, _>>();
        provenance.coordination = coordination
            .into_iter()
            .map(|record| CoordinationProvenance {
                atoms: record.rows.map(|row| {
                    *atoms
                        .get(&site_orders[&row])
                        .expect("every selected row is an interpreted atom")
                }),
                connection_id: record.connection_id,
                connection_type: record.connection_type,
                source_line: record.line,
            })
            .collect();
    }
    provenance.symmetry_links =
        crystal::bind_symmetry_links(symmetry_links, &link_sites, &provenance.instances);
    poll(cancellation)?;
    // Dense atom order follows the selected atom-site rows, so coordinate
    // files in this row order address the same atoms.
    let mut rows = provenance
        .instances
        .iter()
        .flat_map(|instance| instance.atoms.iter())
        .map(|atom| (atom.source_order, atom.atom))
        .collect::<Vec<_>>();
    rows.sort_unstable_by_key(|&(row, _)| row);
    builder
        .set_atom_order(rows.into_iter().map(|(_, atom)| atom))
        .map_err(graph_error)?;
    poll(cancellation)?;
    *builder.topology_mut().hierarchy_mut() =
        build_topology_hierarchy(&provenance.instances, polymer_asym_order, cancellation)?;
    poll(cancellation)?;
    let mut structure = builder.build().map_err(graph_error)?;
    poll(cancellation)?;
    structure.geometry_mut().set_cell(*cell);
    let mut occupancies = vec![None; structure.atom_count()];
    let mut b_factors = vec![None; structure.atom_count()];
    let b_factor_scale = SQUARE_ANGSTROM
        .conversion_factor_to(SQUARE_NANOMETER)
        .map_err(graph_error)?;
    for (atom, occupancy, b_factor) in qualified_atom_data {
        let index = structure.topology().atom_index(atom).ok_or_else(|| {
            structure_error(
                DiagnosticKind::Chemistry,
                None,
                format!("The topology has no {atom}."),
            )
        })?;
        occupancies[index.index()] = occupancy;
        b_factors[index.index()] = b_factor.map(|value| value * b_factor_scale);
    }
    structure
        .geometry_mut()
        .set_occupancies(Some(occupancies))
        .map_err(graph_error)?;
    structure
        .geometry_mut()
        .set_b_factors(Some(crate::units::Quantity::new(
            b_factors,
            SQUARE_NANOMETER,
        )))
        .map_err(graph_error)?;
    Ok(StructureInterpretation {
        structure,
        provenance,
        report,
    })
}

#[cfg(test)]
mod tests;
