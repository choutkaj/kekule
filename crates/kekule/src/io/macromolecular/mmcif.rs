//! Reads an mmCIF data block into the source-neutral interpretation input.
use crate::cif::{structure_error, MmcifBlock, MmcifCategory, MmcifDocument};
use std::collections::{BTreeMap, BTreeSet};

use super::types::poll;
use crate::crystal::Crystal;
use crate::diagnostics::{Cancellation, DiagnosticKind, FormatError, FormatErrorDetail};
use crate::math::PeriodicCell;
use crate::molecule::BondOrder;

use super::altloc::{inventory, source::conformations};
use super::assemblies::read_mmcif_assemblies;
use super::atom_site::{
    coordinate_model_ids, optional, optional_i32, read_asym_entities, read_atom_rows,
    read_entity_types, require_atoms, required, row_error, AtomRow,
};
use super::connections::{
    AuthorConnectionSelector, ConnectionPartnerSelector, ConnectionRecord, DeclaredBond,
    DeclaredOrder, LabelConnectionSelector, PartnerSpec,
};
use super::connectivity::{load_templates, ConnectivityCatalog};
use super::crystal::{asymmetric_unit_operations, block_crystal, stated_copy, CopyNames};
use super::sequences::read_polymer_entities;
use super::structure_set::{interpret_conformations, interpret_models, no_coordinate_models};
use super::types::{
    structure_set_error, CellOmissionReason, ConflictingSelector, ConnectionResolutionReason,
    ConnectivityOptions, StructureInterpretIssue, StructureInterpretOptions,
    StructureInterpretation, StructureInterpretationReport, StructureSetInterpretOptions,
    StructureSetInterpretation,
};
use super::{interpret_source, stated_cell, AltLocResidue, SourceContent, UnknownElementPolicy};

pub(crate) fn interpret_mmcif(
    document: &MmcifDocument,
    options: StructureInterpretOptions,
) -> Result<StructureInterpretation, FormatError> {
    let blocks = document
        .blocks()
        .iter()
        .filter(|block| block.has_category("_atom_site"))
        .collect::<Vec<_>>();
    if blocks.is_empty() {
        return Err(structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "The document has no _atom_site category.",
        ));
    }
    if blocks.len() > 1 {
        return Err(structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "More than one data block has _atom_site data.",
        ));
    }
    interpret_mmcif_block(blocks[0], options)
}

pub(crate) fn interpret_mmcif_block(
    block: &MmcifBlock,
    options: StructureInterpretOptions,
) -> Result<StructureInterpretation, FormatError> {
    let source = mmcif_source(
        block,
        options.requires_entity_metadata(),
        options.unknown_elements(),
        options.connectivity(),
        options.cancellation(),
    )?;
    interpret_source(source, &options)
}

/// Interprets explicitly selected or all coordinate models as one
/// shared-topology unordered structure set.
pub(crate) fn interpret_mmcif_structure_set(
    document: &MmcifDocument,
    options: StructureSetInterpretOptions,
) -> Result<StructureSetInterpretation, FormatError> {
    interpret_mmcif_structure_set_block(atom_site_block(document)?, options)
}

/// Interprets explicitly selected or all coordinate models in one block as
/// one shared-topology unordered structure set.
pub(crate) fn interpret_mmcif_structure_set_block(
    block: &MmcifBlock,
    options: StructureSetInterpretOptions,
) -> Result<StructureSetInterpretation, FormatError> {
    if !block.has_category("_atom_site") {
        return Err(no_coordinate_models());
    }
    let available = coordinate_model_ids(block)?;
    interpret_models(available, options, |options| {
        mmcif_source(
            block,
            options.requires_entity_metadata(),
            options.unknown_elements(),
            options.connectivity(),
            options.cancellation(),
        )
    })
}

/// Explicit caller-selected alternate conformations, never automatic altloc
/// enumeration.
pub(crate) fn interpret_mmcif_conformations(
    document: &MmcifDocument,
    selections: &[StructureInterpretOptions],
) -> Result<StructureSetInterpretation, FormatError> {
    interpret_mmcif_conformations_block(atom_site_block(document)?, selections)
}

pub(crate) fn interpret_mmcif_conformations_block(
    block: &MmcifBlock,
    selections: &[StructureInterpretOptions],
) -> Result<StructureSetInterpretation, FormatError> {
    interpret_conformations(selections, |options| {
        interpret_mmcif_block(block, options.clone())
    })
}

pub(crate) fn alternate_location_inventory(
    block: &MmcifBlock,
) -> Result<Vec<AltLocResidue>, FormatError> {
    let entities = read_entity_types(block)?;
    let asym = read_asym_entities(block)?;
    let table = block.category("_atom_site")?.ok_or_else(|| {
        structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "The data block has no _atom_site category.",
        )
    })?;
    let rows = read_atom_rows(
        &table,
        &entities,
        &asym,
        false,
        UnknownElementPolicy::Omit,
        &mut StructureInterpretationReport::empty(),
        None,
    )?;
    conformations(block, &rows)?;
    inventory(&rows)
}

fn atom_site_block(document: &MmcifDocument) -> Result<&MmcifBlock, FormatError> {
    let mut blocks = document
        .blocks()
        .iter()
        .filter(|block| block.has_category("_atom_site"));
    let block = blocks.next().ok_or_else(no_coordinate_models)?;
    if blocks.next().is_some() {
        return Err(structure_set_error(
            DiagnosticKind::Inconsistent,
            "More than one data block has _atom_site data.",
            FormatErrorDetail::MultipleAtomSiteBlocks,
        ));
    }
    Ok(block)
}

/// The components of the block's residues and polymer sequences.
fn component_ids(block: &MmcifBlock, rows: &[AtomRow]) -> Result<BTreeSet<String>, FormatError> {
    let mut ids = rows
        .iter()
        .map(|row| row.comp_id.clone())
        .collect::<BTreeSet<_>>();
    if let Some(table) = block.category("_entity_poly_seq")? {
        for row in 0..table.row_count() {
            ids.extend(optional(&table, row, "_entity_poly_seq.mon_id").map(str::to_owned));
        }
    }
    Ok(ids)
}

fn mmcif_source(
    block: &MmcifBlock,
    strict_entity_metadata: bool,
    unknown_elements: UnknownElementPolicy,
    connectivity: &ConnectivityOptions,
    cancellation: Option<&Cancellation>,
) -> Result<SourceContent, FormatError> {
    poll(cancellation)?;
    let entities = read_entity_types(block)?;
    let asym_entities = read_asym_entities(block)?;
    let atom_table = block.category("_atom_site")?.ok_or_else(|| {
        structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "The data block has no _atom_site category.",
        )
    })?;
    if atom_table.row_count() == 0 {
        return Err(structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "The _atom_site category has no rows.",
        ));
    }
    let mut report = StructureInterpretationReport::empty();
    let rows = read_atom_rows(
        &atom_table,
        &entities,
        &asym_entities,
        strict_entity_metadata,
        unknown_elements,
        &mut report,
        cancellation,
    )?;
    require_atoms(&rows)?;
    poll(cancellation)?;
    let conformations = conformations(block, &rows)?;
    let polymer_order = polymer_asym_order(block)?;
    poll(cancellation)?;
    // The crystal's issues follow the cell's, which its operations decide.
    let mut crystal_issues = Vec::new();
    let crystal = block_crystal(block, &mut crystal_issues)?;
    let connections = read_struct_conn(block, &crystal.copies)?;
    poll(cancellation)?;
    let ids = component_ids(block, &rows)?;
    let templates = load_templates(connectivity, ids.iter().map(String::as_str))?;
    let polymer_entities = read_polymer_entities(block, &rows, templates.sources())?;
    poll(cancellation)?;
    let catalog = ConnectivityCatalog::from_block(block, connectivity, templates)?;
    poll(cancellation)?;
    let (cell, space_group) = read_cell(block, crystal.crystal.as_ref(), &mut report.issues)?;
    report.issues.append(&mut crystal_issues);
    let crystal = crystal.crystal;
    Ok(SourceContent {
        name: block.name().to_owned(),
        entity_definitions: entities.len(),
        conformations,
        rows,
        polymer_order,
        connections,
        catalog,
        cell,
        space_group,
        crystal,
        assemblies: read_mmcif_assemblies(block, &mut report.issues)?,
        issues: report.issues,
        polymer_entities,
    })
}

/// The periodic cell of the block's coordinates: `_cell` when it is a whole
/// unit cell under [`stated_cell`]'s rule and `crystal`, the block's, has
/// no operation but the identity. Stated parameters that are not the cell
/// are reported, not dropped, with the space group that made them so.
fn read_cell(
    block: &MmcifBlock,
    crystal: Option<&Crystal>,
    issues: &mut Vec<StructureInterpretIssue>,
) -> Result<(Option<PeriodicCell>, Option<String>), FormatError> {
    let Some(table) = block.category("_cell")? else {
        return Ok((None, None));
    };
    let mut parameters = [None; 6];
    let mut stated = None;
    for (parameter, tag) in parameters.iter_mut().zip([
        "_cell.length_a",
        "_cell.length_b",
        "_cell.length_c",
        "_cell.angle_alpha",
        "_cell.angle_beta",
        "_cell.angle_gamma",
    ]) {
        let Some(text) = optional(&table, 0, tag) else {
            continue;
        };
        stated.get_or_insert_with(|| table.value(0, tag).expect("stated value").location());
        // A standard uncertainty may follow in parentheses, as in `54.21(3)`.
        let number = text.split_once('(').map_or(text, |(number, _)| number);
        *parameter = Some(
            number
                .parse::<f64>()
                .ok()
                .filter(|value| value.is_finite())
                .ok_or_else(|| {
                    row_error(
                        &table,
                        0,
                        DiagnosticKind::InvalidValue,
                        format!("The {tag} value {text:?} is not a number."),
                    )
                })?,
        );
    }
    // A `_cell` that states no lengths or angles omits nothing.
    let Some(mut location) = stated else {
        return Ok((None, None));
    };
    let mut space_groups = Vec::new();
    for tag in [
        "_symmetry.space_group_name_H-M",
        "_space_group.name_H-M_alt",
    ] {
        let category = tag.split_once('.').expect("qualified tag").0;
        if let Some(table) = block.category(category)? {
            if let Some(name) = optional(&table, 0, tag) {
                let location = table.value(0, tag).expect("stated value").location();
                space_groups.push((name.to_owned(), location));
            }
        }
    }
    let names = space_groups
        .iter()
        .map(|(name, _)| name.as_str())
        .collect::<Vec<_>>();
    match stated_cell(parameters, &names) {
        Ok(Ok(cell)) => match asymmetric_unit_operations(crystal) {
            None => Ok((Some(cell), None)),
            Some(operations) => {
                issues.push(StructureInterpretIssue::CellOmitted {
                    reason: CellOmissionReason::SymmetryOperations { operations },
                    location,
                });
                Ok((None, None))
            }
        },
        Ok(Err(reason)) => {
            let mut space_group = None;
            if let CellOmissionReason::SpaceGroup { name } = &reason {
                space_group = Some(name.clone());
                location = space_groups
                    .iter()
                    .find(|(candidate, _)| candidate == name)
                    .expect("the omitting space group is stated")
                    .1;
            }
            issues.push(StructureInterpretIssue::CellOmitted { reason, location });
            Ok((None, space_group))
        }
        Err(error) => Err(row_error(
            &table,
            0,
            DiagnosticKind::InvalidValue,
            "The _cell is not a valid periodic cell.",
        )
        .with_source(error)),
    }
}

pub(super) fn polymer_asym_order(
    block: &MmcifBlock,
) -> Result<BTreeMap<String, usize>, FormatError> {
    let mut order = BTreeMap::new();
    let Some(table) = block.category("_pdbx_poly_seq_scheme")? else {
        return Ok(order);
    };
    for row in 0..table.row_count() {
        let asym_id = required(&table, row, "_pdbx_poly_seq_scheme.asym_id")?;
        let next = order.len();
        order.entry(asym_id.to_owned()).or_insert(next);
    }
    Ok(order)
}

fn read_struct_conn(
    block: &MmcifBlock,
    copies: &CopyNames,
) -> Result<Vec<ConnectionRecord>, FormatError> {
    let Some(table) = block.category("_struct_conn")? else {
        return Ok(Vec::new());
    };
    let table = &table;
    let mut records = Vec::new();
    // Non-covalent rows, such as listed hydrogen bonds, counted per type in
    // order of first appearance.
    let mut ignored: Vec<(String, usize)> = Vec::new();
    for row in 0..table.row_count() {
        let kind = required(table, row, "_struct_conn.conn_type_id")?.to_owned();
        if !is_covalent_connection(&kind) {
            match ignored.iter_mut().find(|(known, _)| *known == kind) {
                Some((_, count)) => *count += 1,
                None => ignored.push((kind, 1)),
            }
            continue;
        }
        // Metal coordination: between residues it is recorded rather than
        // bonded, and within one residue the dative order keeps it from
        // counting toward the valence of the ligand atom.
        let order = if is_metal_coordination(&kind) {
            DeclaredOrder::Stated(BondOrder::Dative)
        } else {
            connection_bond_order(table, row)?
                .map_or(DeclaredOrder::Unstated, DeclaredOrder::Stated)
        };
        let partners = [
            connection_partner(table, row, 1, copies)?,
            connection_partner(table, row, 2, copies)?,
        ];
        records.push(ConnectionRecord::Bond(Box::new(DeclaredBond {
            connection_id: optional(table, row, "_struct_conn.id").map(str::to_owned),
            connection_type: kind,
            line: table.row_line(row),
            order,
            partners,
            connectivity_only: false,
            model: None,
        })));
    }
    records.extend(
        ignored
            .into_iter()
            .map(|(connection_type, count)| ConnectionRecord::Ignored {
                connection_type,
                count,
            }),
    );
    Ok(records)
}

/// The order a row states, or `None` when it states none.
fn connection_bond_order(
    table: &MmcifCategory<'_>,
    row: usize,
) -> Result<Option<BondOrder>, FormatError> {
    let Some(order) = optional(table, row, "_struct_conn.pdbx_value_order") else {
        return Ok(None);
    };
    match order.to_ascii_lowercase().as_str() {
        "sing" => Ok(Some(BondOrder::Single)),
        "doub" => Ok(Some(BondOrder::Double)),
        "trip" => Ok(Some(BondOrder::Triple)),
        "quad" => Ok(Some(BondOrder::Quadruple)),
        _ => Err(row_error(
            table,
            row,
            DiagnosticKind::Unsupported,
            format!("The _struct_conn bond order {order:?} is not supported."),
        )),
    }
}

fn is_covalent_connection(kind: &str) -> bool {
    let kind = kind.to_ascii_lowercase();
    kind.starts_with("covale") || kind == "disulf" || kind == "modres" || kind == "metalc"
}

fn is_metal_coordination(kind: &str) -> bool {
    kind.eq_ignore_ascii_case("metalc")
}

fn connection_partner(
    table: &MmcifCategory<'_>,
    row: usize,
    partner: u8,
    copies: &CopyNames,
) -> Result<PartnerSpec, FormatError> {
    let symmetry_tag = format!("_struct_conn.ptnr{partner}_symmetry");
    let symmetry = optional(table, row, &symmetry_tag);
    let copy = match stated_copy(symmetry, copies) {
        None => None,
        Some(Ok(copy)) => Some(copy),
        Some(Err(())) => {
            return Ok(Err(ConnectionResolutionReason::UnsupportedSymmetry {
                symmetry: symmetry.unwrap_or_default().to_owned(),
            }));
        }
    };

    let label_alt_tag = format!("_struct_conn.ptnr{partner}_label_alt_id");
    let pdbx_label_alt_tag = format!("_struct_conn.pdbx_ptnr{partner}_label_alt_id");
    let label_alt = optional(table, row, &label_alt_tag);
    let pdbx_label_alt = optional(table, row, &pdbx_label_alt_tag);
    let (alternate_location, mut conflict) = match (label_alt, pdbx_label_alt) {
        (Some(left), Some(right)) if left != right => (
            Some(left.to_owned()),
            Some(ConnectionResolutionReason::ConflictingSelectorValues {
                selector: ConflictingSelector::LabelAlternateLocationAliases,
            }),
        ),
        (Some(value), _) | (_, Some(value)) => (Some(value.to_owned()), None),
        (None, None) => (None, None),
    };
    let text =
        |field: &str| optional(table, row, &format!("_struct_conn.{field}")).map(str::to_owned);

    let selector = ConnectionPartnerSelector {
        label: LabelConnectionSelector {
            asym_id: text(&format!("ptnr{partner}_label_asym_id")),
            component_id: text(&format!("ptnr{partner}_label_comp_id")),
            sequence_id: optional_i32(
                table,
                row,
                &format!("_struct_conn.ptnr{partner}_label_seq_id"),
            )?,
            atom_id: text(&format!("ptnr{partner}_label_atom_id")),
            alternate_location,
        },
        author: AuthorConnectionSelector {
            asym_id: text(&format!("ptnr{partner}_auth_asym_id")),
            component_id: text(&format!("ptnr{partner}_auth_comp_id")),
            sequence_id: text(&format!("ptnr{partner}_auth_seq_id")),
            atom_id: text(&format!("ptnr{partner}_auth_atom_id")),
            insertion_code: text(&format!("pdbx_ptnr{partner}_PDB_ins_code")),
            alternate_location: text(&format!("pdbx_ptnr{partner}_auth_alt_id")),
        },
        site_id: None,
        copy,
    };
    if let (Some(label), Some(author)) = (
        selector.label.alternate_location.as_deref(),
        selector.author.alternate_location.as_deref(),
    ) {
        if label != author {
            conflict = Some(ConnectionResolutionReason::ConflictingSelectorValues {
                selector: ConflictingSelector::LabelAndAuthorAlternateLocations,
            });
        }
    }
    if let Some(reason) = conflict {
        return Ok(Err(reason));
    }
    if selector.is_empty() {
        return Ok(Err(ConnectionResolutionReason::MissingSelector));
    }
    Ok(Ok(selector))
}

#[cfg(test)]
mod tests;
