//! Reads mmCIF `_atom_site`, `_entity`, and `_struct_asym` rows into typed
//! atom rows, the source-neutral input of interpretation.
use super::types::poll_every;
use kekule_core::diagnostics::{Cancellation, DiagnosticKind, FormatError};
use crate::mmcif::cif::{structure_error, MmcifBlock, MmcifCategory, MmcifValue};
use crate::provenance::EntityKind;
use kekule_core::topology::{is_ion, is_water};
use std::collections::{BTreeMap, BTreeSet};

use kekule_core::math::Point3;
use kekule_core::molecule::Element;

use super::types::{Finding, StructureInterpretationReport, UnknownElementPolicy};
use super::SourceResidueId;
use crate::components::parse_structure_element_symbol;

/// A tag whose column is resolved once per table, for reads in row loops.
#[derive(Debug, Clone, Copy)]
pub(super) struct Field {
    tag: &'static str,
    column: Option<usize>,
}

impl Field {
    pub(super) fn resolve(table: &MmcifCategory<'_>, tag: &'static str) -> Self {
        Self {
            tag,
            column: table.column(tag),
        }
    }
}

/// How a helper finds one cell: by tag, or by a pre-resolved [`Field`].
pub(super) trait FieldKey: Copy {
    fn tag(&self) -> &str;
    fn lookup<'a>(&self, table: &MmcifCategory<'a>, row: usize) -> Option<MmcifValue<'a>>;
}

impl FieldKey for &str {
    fn tag(&self) -> &str {
        self
    }

    fn lookup<'a>(&self, table: &MmcifCategory<'a>, row: usize) -> Option<MmcifValue<'a>> {
        table.value(row, self)
    }
}

impl FieldKey for &String {
    fn tag(&self) -> &str {
        self
    }

    fn lookup<'a>(&self, table: &MmcifCategory<'a>, row: usize) -> Option<MmcifValue<'a>> {
        table.value(row, self)
    }
}

impl FieldKey for Field {
    fn tag(&self) -> &str {
        self.tag
    }

    fn lookup<'a>(&self, table: &MmcifCategory<'a>, row: usize) -> Option<MmcifValue<'a>> {
        table.value_at(row, self.column?)
    }
}

/// Every `_atom_site` column read per row, resolved once.
struct AtomSiteFields {
    type_symbol: Field,
    label_asym_id: Field,
    auth_asym_id: Field,
    label_comp_id: Field,
    auth_comp_id: Field,
    label_atom_id: Field,
    auth_atom_id: Field,
    model_num: Field,
    label_entity_id: Field,
    group_pdb: Field,
    label_seq_id: Field,
    auth_seq_id: Field,
    insertion_code: Field,
    label_alt_id: Field,
    formal_charge: Field,
    id: Field,
    occupancy: Field,
    b_factor: Field,
    cartn: [Field; 3],
}

impl AtomSiteFields {
    fn resolve(table: &MmcifCategory<'_>) -> Self {
        let field = |tag| Field::resolve(table, tag);
        Self {
            type_symbol: field("_atom_site.type_symbol"),
            label_asym_id: field("_atom_site.label_asym_id"),
            auth_asym_id: field("_atom_site.auth_asym_id"),
            label_comp_id: field("_atom_site.label_comp_id"),
            auth_comp_id: field("_atom_site.auth_comp_id"),
            label_atom_id: field("_atom_site.label_atom_id"),
            auth_atom_id: field("_atom_site.auth_atom_id"),
            model_num: field("_atom_site.pdbx_PDB_model_num"),
            label_entity_id: field("_atom_site.label_entity_id"),
            group_pdb: field("_atom_site.group_PDB"),
            label_seq_id: field("_atom_site.label_seq_id"),
            auth_seq_id: field("_atom_site.auth_seq_id"),
            insertion_code: field("_atom_site.pdbx_PDB_ins_code"),
            label_alt_id: field("_atom_site.label_alt_id"),
            formal_charge: field("_atom_site.pdbx_formal_charge"),
            id: field("_atom_site.id"),
            occupancy: field("_atom_site.occupancy"),
            b_factor: field("_atom_site.B_iso_or_equiv"),
            cartn: [
                field("_atom_site.Cartn_x"),
                field("_atom_site.Cartn_y"),
                field("_atom_site.Cartn_z"),
            ],
        }
    }
}

/// The block's `_atom_site` category, which it must have.
pub(super) fn atom_site_table<'a>(block: &'a MmcifBlock) -> Result<MmcifCategory<'a>, FormatError> {
    block.category("_atom_site")?.ok_or_else(|| {
        structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "The data block has no _atom_site category.",
        )
    })
}

pub(super) fn coordinate_model_ids(block: &MmcifBlock) -> Result<Vec<String>, FormatError> {
    let table = &atom_site_table(block)?;
    let model_num = Field::resolve(table, "_atom_site.pdbx_PDB_model_num");
    let mut seen = BTreeSet::new();
    let mut models = Vec::new();
    for row in 0..table.row_count() {
        let model = optional(table, row, model_num).unwrap_or("1").to_owned();
        if seen.insert(model.clone()) {
            models.push(model);
        }
    }
    Ok(models)
}

pub(super) fn read_entity_types(
    block: &MmcifBlock,
) -> Result<BTreeMap<String, EntityKind>, FormatError> {
    let mut entities = BTreeMap::new();
    if let Some(table) = block.category("_entity")? {
        let table = &table;
        for row in 0..table.row_count() {
            let id = required(table, row, "_entity.id")?;
            let kind = required(table, row, "_entity.type")?;
            if entities
                .insert(id.to_owned(), EntityKind::from_mmcif(kind))
                .is_some()
            {
                return Err(row_error(
                    table,
                    row,
                    DiagnosticKind::Inconsistent,
                    format!("Entity {id:?} appears twice."),
                ));
            }
        }
    }
    Ok(entities)
}

pub(super) fn read_asym_entities(
    block: &MmcifBlock,
) -> Result<BTreeMap<String, String>, FormatError> {
    let mut instances = BTreeMap::new();
    if let Some(table) = block.category("_struct_asym")? {
        let table = &table;
        for row in 0..table.row_count() {
            let id = required(table, row, "_struct_asym.id")?;
            let entity = required(table, row, "_struct_asym.entity_id")?;
            if instances.insert(id.to_owned(), entity.to_owned()).is_some() {
                return Err(row_error(
                    table,
                    row,
                    DiagnosticKind::Inconsistent,
                    format!("Structural instance {id:?} appears twice."),
                ));
            }
        }
    }
    Ok(instances)
}

#[derive(Debug, Clone)]
pub(super) struct AtomRow {
    pub(super) line: usize,
    pub(super) row_index: usize,
    pub(super) site_order: usize,
    pub(super) model_id: String,
    pub(super) entity_id: Option<String>,
    pub(super) kind: EntityKind,
    pub(super) instance_key: String,
    pub(super) label_asym_id: Option<String>,
    pub(super) asym_id: String,
    pub(super) auth_asym_id: Option<String>,
    pub(super) residue_key: String,
    pub(super) label_seq_id: Option<i32>,
    /// The residue's position along its polymer chain: `label_seq_id` for
    /// mmCIF, the residue's order within its chain for PDB.
    pub(super) polymer_position: Option<i32>,
    pub(super) auth_seq_id: Option<String>,
    pub(super) insertion_code: Option<String>,
    pub(super) occurrence: Option<usize>,
    pub(super) label_comp_id: Option<String>,
    pub(super) comp_id: String,
    pub(super) auth_comp_id: Option<String>,
    pub(super) label_atom_name: Option<String>,
    pub(super) atom_name: String,
    pub(super) auth_atom_name: Option<String>,
    pub(super) atom_site_id: Option<String>,
    pub(super) alt_id: Option<String>,
    pub(super) occupancy: Option<f64>,
    pub(super) b_factor: Option<f64>,
    pub(super) point: Option<Point3>,
    pub(super) element: Element,
    /// The mass number a `D` or `T` symbol states.
    pub(super) isotope: Option<u16>,
    /// The stated `pdbx_formal_charge`, if any.
    pub(super) formal_charge: Option<i8>,
}

#[derive(Debug, Default)]
struct OccurrenceState {
    occurrence: usize,
    seen: BTreeMap<String, BTreeSet<Option<String>>>,
}

pub(super) fn read_atom_rows(
    table: &MmcifCategory<'_>,
    entities: &BTreeMap<String, EntityKind>,
    asym_entities: &BTreeMap<String, String>,
    strict_entity_metadata: bool,
    unknown_elements: UnknownElementPolicy,
    report: &mut StructureInterpretationReport,
    cancellation: Option<&Cancellation>,
) -> Result<Vec<AtomRow>, FormatError> {
    let mut rows = Vec::with_capacity(table.row_count());
    let mut occurrences = BTreeMap::<(String, String, String), OccurrenceState>::new();
    let mut inferred = BTreeSet::new();
    let mut chainless = Vec::new();
    let fields = AtomSiteFields::resolve(table);
    for row in 0..table.row_count() {
        poll_every(cancellation, row)?;
        let type_symbol = required(table, row, fields.type_symbol)?;
        let type_value = fields.type_symbol.lookup(table, row).expect("required");
        let element = read_element(type_symbol, type_value.line(), unknown_elements)?;
        let label_asym_id = optional(table, row, fields.label_asym_id).map(str::to_owned);
        // A site without a chain reads in a blank one, as a PDB record does.
        let asym_id = match label_asym_id
            .as_deref()
            .or_else(|| optional(table, row, fields.auth_asym_id))
        {
            Some(asym_id) => asym_id.to_owned(),
            None => {
                chainless.push(type_value.line());
                String::new()
            }
        };
        let auth_asym_id = optional(table, row, fields.auth_asym_id).map(str::to_owned);
        let label_comp_id = optional(table, row, fields.label_comp_id).map(str::to_owned);
        let comp_id = label_comp_id
            .as_deref()
            .or_else(|| optional(table, row, fields.auth_comp_id))
            .ok_or_else(|| {
                row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    "The atom site has no component identifier.",
                )
            })?
            .to_owned();
        let label_atom_name = optional(table, row, fields.label_atom_id).map(str::to_owned);
        let atom_name = label_atom_name
            .as_deref()
            .or_else(|| optional(table, row, fields.auth_atom_id))
            .ok_or_else(|| {
                row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    "The atom site has no atom name.",
                )
            })?
            .to_owned();
        let model_id = optional(table, row, fields.model_num)
            .unwrap_or("1")
            .to_owned();
        let entity_id = optional(table, row, fields.label_entity_id)
            .map(str::to_owned)
            .or_else(|| asym_entities.get(&asym_id).cloned());
        let group_pdb = optional(table, row, fields.group_pdb);
        let kind = entity_id
            .as_ref()
            .and_then(|entity| entities.get(entity))
            .cloned()
            .unwrap_or_else(|| infer_entity_kind(group_pdb, &comp_id));
        if entity_id
            .as_ref()
            .and_then(|entity| entities.get(entity))
            .is_none()
        {
            if strict_entity_metadata {
                return Err(row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    format!("Structural instance {asym_id:?} has no entity type."),
                ));
            }
            if inferred.insert(asym_id.clone()) {
                report.findings.push(Finding::EntityTypeInferred {
                    asym_id: asym_id.clone(),
                    kind: kind.clone(),
                });
            }
        }
        let label_seq_id = optional_i32(table, row, fields.label_seq_id)?;
        let auth_seq_id = optional(table, row, fields.auth_seq_id).map(str::to_owned);
        let insertion_code = optional(table, row, fields.insertion_code).map(str::to_owned);
        let alt_id = optional(table, row, fields.label_alt_id).map(str::to_owned);
        let (residue_key, occurrence) = if let Some(sequence) = label_seq_id {
            (
                format!(
                    "label:{sequence}:{}",
                    insertion_code.as_deref().unwrap_or("")
                ),
                None,
            )
        } else if let Some(sequence) = &auth_seq_id {
            (
                format!(
                    "auth:{sequence}:{}",
                    insertion_code.as_deref().unwrap_or("")
                ),
                None,
            )
        } else {
            let state = occurrences
                .entry((model_id.clone(), asym_id.clone(), comp_id.clone()))
                .or_default();
            let prior = state.seen.get(&atom_name);
            let repeats = prior.is_some_and(|labels| {
                alt_id.is_none() || labels.contains(&None) || labels.contains(&alt_id)
            });
            if repeats {
                state.occurrence += 1;
                state.seen.clear();
            }
            state
                .seen
                .entry(atom_name.clone())
                .or_default()
                .insert(alt_id.clone());
            (
                format!("occurrence:{comp_id}:{}", state.occurrence),
                Some(state.occurrence),
            )
        };
        let instance_key = if kind.is_macro() {
            format!("macro:{asym_id}")
        } else {
            format!("small:{asym_id}:{residue_key}")
        };
        let formal_charge = optional_charge(table, row, fields.formal_charge)?;
        let point = optional_point(table, row, fields.cartn)?;
        let Some((element, isotope)) = element else {
            report.findings.push(Finding::UnknownElementOmitted {
                residue: SourceResidueId::new(
                    &model_id,
                    &asym_id,
                    SourceResidueId::naming_chain(
                        label_asym_id.as_deref(),
                        label_seq_id,
                        auth_asym_id.as_deref(),
                    ),
                    label_seq_id,
                    auth_seq_id.as_deref(),
                    insertion_code.as_deref(),
                    occurrence,
                    &comp_id,
                ),
                atom_name,
                source_line: type_value.line(),
            });
            continue;
        };
        rows.push(AtomRow {
            line: type_value.line(),
            row_index: rows.len(),
            site_order: rows.len(),
            model_id,
            entity_id,
            kind,
            instance_key,
            label_asym_id,
            asym_id,
            auth_asym_id,
            residue_key,
            label_seq_id,
            polymer_position: label_seq_id,
            auth_seq_id,
            insertion_code,
            occurrence,
            label_comp_id,
            comp_id,
            auth_comp_id: optional(table, row, fields.auth_comp_id).map(str::to_owned),
            label_atom_name,
            atom_name,
            auth_atom_name: optional(table, row, fields.auth_atom_id).map(str::to_owned),
            atom_site_id: optional(table, row, fields.id).map(str::to_owned),
            alt_id,
            occupancy: optional_f64(table, row, fields.occupancy)?,
            b_factor: optional_f64(table, row, fields.b_factor)?,
            point,
            element,
            isotope,
            formal_charge,
        });
    }
    if !chainless.is_empty() {
        report.findings.push(Finding::ChainIdentifierMissing {
            source_lines: chainless,
        });
    }
    Ok(rows)
}

/// The element and mass number an element symbol states; `None` for the symbol
/// `X` of an unknown element when `policy` leaves such atoms out.
pub(super) fn read_element(
    symbol: &str,
    line: usize,
    policy: UnknownElementPolicy,
) -> Result<Option<(Element, Option<u16>)>, FormatError> {
    match parse_structure_element_symbol(symbol) {
        None if policy == UnknownElementPolicy::Omit && symbol.eq_ignore_ascii_case("X") => {
            Ok(None)
        }
        None => Err(structure_error(
            DiagnosticKind::InvalidValue,
            Some(line),
            format!("The element symbol {symbol:?} is unknown."),
        )),
        element => Ok(element),
    }
}

/// Fails when no atom is left to read, as when all had unknown elements.
pub(super) fn require_atoms(rows: &[AtomRow]) -> Result<(), FormatError> {
    if rows.is_empty() {
        return Err(structure_error(
            DiagnosticKind::Inconsistent,
            None,
            "No atom has a known element.",
        ));
    }
    Ok(())
}

fn infer_entity_kind(group_pdb: Option<&str>, comp_id: &str) -> EntityKind {
    if is_water(comp_id) {
        EntityKind::Water
    } else if is_ion(comp_id) {
        EntityKind::NonPolymer
    } else if group_pdb.is_some_and(|group| group.eq_ignore_ascii_case("ATOM")) {
        EntityKind::Polymer
    } else {
        EntityKind::NonPolymer
    }
}

pub(super) fn required<'a>(
    table: &'a MmcifCategory<'_>,
    row: usize,
    key: impl FieldKey,
) -> Result<&'a str, FormatError> {
    let tag = key.tag();
    let value = key.lookup(table, row).ok_or_else(|| {
        row_error(
            table,
            row,
            DiagnosticKind::InvalidValue,
            format!("The required {tag} is missing."),
        )
    })?;
    value.optional_text().ok_or_else(|| {
        structure_error(
            DiagnosticKind::InvalidValue,
            Some(value.line()),
            format!("The required {tag} is missing."),
        )
    })
}

pub(super) fn required_i32(
    table: &MmcifCategory<'_>,
    row: usize,
    key: impl FieldKey,
) -> Result<i32, FormatError> {
    let text = required(table, row, key)?;
    text.parse().map_err(|_| {
        row_error(
            table,
            row,
            DiagnosticKind::InvalidValue,
            format!("The {} value {text:?} is not a whole number.", key.tag()),
        )
    })
}

pub(super) fn optional<'a>(
    table: &'a MmcifCategory<'_>,
    row: usize,
    key: impl FieldKey,
) -> Option<&'a str> {
    key.lookup(table, row)
        .and_then(|value| value.optional_text())
}

fn optional_f64(
    table: &MmcifCategory<'_>,
    row: usize,
    key: impl FieldKey,
) -> Result<Option<f64>, FormatError> {
    let tag = key.tag();
    optional(table, row, key)
        .map(|value| {
            // A standard uncertainty may follow in parentheses, as in
            // `12.345(3)`.
            let number = value
                .strip_suffix(')')
                .and_then(|rest| rest.split_once('('))
                .filter(|(_, uncertainty)| {
                    !uncertainty.is_empty() && uncertainty.bytes().all(|byte| byte.is_ascii_digit())
                })
                .map_or(value, |(number, _)| number);
            let parsed = number.parse::<f64>().map_err(|_| {
                row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    format!("The {tag} value {value:?} is not a number."),
                )
            })?;
            if !parsed.is_finite() {
                return Err(row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    format!("The {tag} value {value:?} is not finite."),
                ));
            }
            Ok(parsed)
        })
        .transpose()
}

pub(super) fn optional_i32(
    table: &MmcifCategory<'_>,
    row: usize,
    key: impl FieldKey,
) -> Result<Option<i32>, FormatError> {
    let tag = key.tag();
    optional(table, row, key)
        .map(|value| {
            value.parse::<i32>().map_err(|_| {
                row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    format!("The {tag} value {value:?} is not a whole number."),
                )
            })
        })
        .transpose()
}

/// A formal charge, signed before or after its digits, as in `-1` or `1-`.
fn optional_charge(
    table: &MmcifCategory<'_>,
    row: usize,
    key: impl FieldKey,
) -> Result<Option<i8>, FormatError> {
    let tag = key.tag();
    optional(table, row, key)
        .map(|value| {
            let signed = match value.as_bytes().last() {
                Some(b'+') if value.len() > 1 => format!("+{}", &value[..value.len() - 1]),
                Some(b'-') if value.len() > 1 => format!("-{}", &value[..value.len() - 1]),
                _ => value.to_owned(),
            };
            signed.parse::<i8>().map_err(|_| {
                row_error(
                    table,
                    row,
                    DiagnosticKind::InvalidValue,
                    format!("The {tag} value {value:?} is not a whole number from -128 to 127."),
                )
            })
        })
        .transpose()
}

fn optional_point(
    table: &MmcifCategory<'_>,
    row: usize,
    [x, y, z]: [Field; 3],
) -> Result<Option<Point3>, FormatError> {
    let x = optional_f64(table, row, x)?;
    let y = optional_f64(table, row, y)?;
    let z = optional_f64(table, row, z)?;
    match (x, y, z) {
        (Some(x), Some(y), Some(z)) => Ok(Some(Point3::new(x, y, z))),
        (None, None, None) => Ok(None),
        _ => Err(row_error(
            table,
            row,
            DiagnosticKind::InvalidValue,
            "The atom site has only some of its three coordinates.",
        )),
    }
}

pub(super) fn row_error(
    table: &MmcifCategory<'_>,
    row: usize,
    kind: DiagnosticKind,
    message: impl Into<String>,
) -> FormatError {
    structure_error(kind, table.row_line(row), message)
}
