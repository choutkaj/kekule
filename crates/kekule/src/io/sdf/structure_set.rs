//! Explicit assembly of interpreted SDF records into one structure set.
use crate::diagnostics::{DiagnosticKind, Format, FormatError, TopologyMismatch};
use std::collections::BTreeMap;

use crate::properties::{PropertyColumn, PropertyKey, PropertyUnit};
use crate::structure::{Geometry, StructureSet, StructureSetError};

use super::document::SdfRecordInterpretation;

fn set_error(error: StructureSetError) -> FormatError {
    FormatError::interpret(
        Format::Sdf,
        DiagnosticKind::Inconsistent,
        "The records do not form a structure set.",
    )
    .with_source(error)
}

/// Assembles interpreted SDF records, in order, into one structure set on the
/// first record's topology, record `i` becoming geometry `i`. Every record must
/// have the same topology layout
/// ([`Topology::same_layout`](crate::topology::Topology::same_layout)).
///
/// The data fields become each geometry's own properties
/// ([`record_columns`]).
pub(crate) fn sdf_structure_set<'a>(
    records: impl IntoIterator<Item = &'a SdfRecordInterpretation>,
) -> Result<StructureSet, FormatError> {
    let records = records.into_iter().collect::<Vec<_>>();
    let topology = records
        .first()
        .ok_or_else(|| set_error(StructureSetError::EmptySource))?
        .structure()
        .shared_topology();
    let mut geometries = Vec::with_capacity(records.len());
    for (index, record) in records.iter().enumerate() {
        if !record.structure().topology().same_layout(&topology) {
            return Err(set_error(StructureSetError::TopologyMismatch(
                TopologyMismatch::Structure,
            ))
            .in_record(index + 1));
        }
        geometries.push(Geometry::new(record.structure().positions().clone()));
    }
    for (key, column) in record_columns(&records) {
        for (index, geometry) in geometries.iter_mut().enumerate() {
            if let Some(value) = column.value(index).expect("a cell per record") {
                geometry
                    .properties_mut()
                    .owner_mut()
                    .insert(key.clone(), value)
                    .expect("stored cells are valid");
            }
        }
    }
    StructureSet::from_geometries(topology, geometries).map_err(set_error)
}

/// The columns the records' data fields state, one cell per record.
///
/// A data field becomes a column when its name is a property key and no
/// record has it twice; the records keep every field.
/// A record without the field, or with an empty value, has a missing cell.
/// The column holds integers when every value is one, reals when every
/// value is a finite number, booleans when every value is `true` or
/// `false`, and the trimmed text otherwise, so a field whose type differs
/// between records reads as text. A real field `<name>` whose records, and
/// only those, carry `<name>.unit` with one symbol of a [`PropertyUnit`] holds
/// reals in that unit, and that unit field is no column of its own.
fn record_columns(records: &[&SdfRecordInterpretation]) -> Vec<(PropertyKey, PropertyColumn)> {
    // A unit field names its real field's unit even when the unit field's
    // own name is too long to be a key.
    let candidate = |name: &str| {
        PropertyKey::new(name).is_ok()
            || name
                .strip_suffix(".unit")
                .is_some_and(|base| PropertyKey::new(base).is_ok())
    };
    // Each candidate name's trimmed value per record; `None` marks a name
    // that some record repeats.
    let mut fields = BTreeMap::<&str, Option<Vec<Option<&str>>>>::new();
    for (index, record) in records.iter().enumerate() {
        for field in record.data_fields() {
            let name = field.name();
            if !candidate(name) {
                continue;
            }
            let entry = fields
                .entry(name)
                .or_insert_with(|| Some(vec![None; records.len()]));
            if let Some(values) = entry {
                if values[index].is_some() {
                    *entry = None;
                } else {
                    values[index] = Some(field.value().trim());
                }
            }
        }
    }
    let fields = fields
        .into_iter()
        .filter_map(|(name, values)| Some((name, values?)))
        .map(|(name, values)| {
            // A missing token is a missing cell in a numeric field, so a
            // field of only missing tokens gives no column. Text keeps it.
            let numeric = values
                .iter()
                .flatten()
                .all(|value| missing(value) || real(value).is_some());
            let values = values
                .into_iter()
                .map(|value| {
                    value.filter(|value| !value.is_empty() && !(numeric && missing(value)))
                })
                .collect::<Vec<_>>();
            (name, values)
        })
        .filter(|(_, values)| values.iter().any(Option::is_some))
        .collect::<BTreeMap<_, _>>();
    let mut units = BTreeMap::<&str, PropertyUnit>::new();
    for (name, values) in &fields {
        if let Some(unit) = record_unit(&fields, name, values) {
            units.insert(name, unit);
        }
    }
    fields
        .iter()
        .filter(|(name, _)| {
            !name
                .strip_suffix(".unit")
                .is_some_and(|base| units.contains_key(base))
        })
        .filter_map(|(name, values)| {
            // A unit field of no real field is a column only under a key.
            let key = PropertyKey::new(*name).ok()?;
            let column = units.get(name).map_or_else(
                || text_column(values),
                |&unit| PropertyColumn::Real {
                    unit,
                    values: values
                        .iter()
                        .map(|value| value.and_then(|value| value.parse().ok()))
                        .collect(),
                },
            );
            Some((key, column))
        })
        .collect()
}

/// The unit of the real field `name`: the one symbol its unit field holds on
/// exactly the records that have a value of `name`.
fn record_unit(
    fields: &BTreeMap<&str, Vec<Option<&str>>>,
    name: &str,
    values: &[Option<&str>],
) -> Option<PropertyUnit> {
    if !values.iter().flatten().all(|value| real(value).is_some()) {
        return None;
    }
    let symbols = fields.get(format!("{name}.unit").as_str())?;
    if symbols
        .iter()
        .zip(values)
        .any(|(symbol, value)| symbol.is_some() != value.is_some())
    {
        return None;
    }
    let mut present = symbols.iter().flatten();
    let symbol = *present.next()?;
    if present.any(|other| *other != symbol) {
        return None;
    }
    PropertyUnit::from_symbol(symbol)
}

/// Whether a value marks a missing number: empty, `NaN`, `N/A`, or `NA`, in
/// any case.
fn missing(value: &str) -> bool {
    value.is_empty()
        || ["nan", "n/a", "na"]
            .iter()
            .any(|token| value.eq_ignore_ascii_case(token))
}

/// A finite number.
fn real(value: &str) -> Option<f64> {
    value.parse::<f64>().ok().filter(|value| value.is_finite())
}

/// The column of a field's values, of the first type every value has:
/// integer, real, boolean, then text.
fn text_column(values: &[Option<&str>]) -> PropertyColumn {
    fn all<T>(
        values: &[Option<&str>],
        parse: impl Fn(&str) -> Option<T>,
    ) -> Option<Vec<Option<T>>> {
        values
            .iter()
            .map(|value| {
                value
                    .map(&parse)
                    .map_or(Some(None), |parsed| parsed.map(Some))
            })
            .collect()
    }
    if let Some(values) = all(values, |value| value.parse::<i64>().ok()) {
        return PropertyColumn::Int(values);
    }
    if let Some(values) = all(values, real) {
        return PropertyColumn::Real {
            unit: PropertyUnit::Dimensionless,
            values,
        };
    }
    let boolean = |value: &str| match value {
        "true" => Some(true),
        "false" => Some(false),
        _ => None,
    };
    if let Some(values) = all(values, boolean) {
        return PropertyColumn::Bool(values);
    }
    PropertyColumn::String(
        values
            .iter()
            .map(|value| value.map(str::to_owned))
            .collect(),
    )
}
