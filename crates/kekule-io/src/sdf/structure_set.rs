//! Explicit assembly of read SDF records into one structure set.
use kekule_core::diagnostics::{DiagnosticKind, EditError, Format, FormatError, TopologyMismatch};
use std::collections::BTreeMap;

use kekule_core::properties::PropertyColumn;
use kekule_core::structure::{Geometry, StructureSet};

use super::document::SdfRead;

fn set_error(error: EditError) -> FormatError {
    FormatError::interpret(
        Format::Sdf,
        DiagnosticKind::Inconsistent,
        "The records do not form a structure set.",
    )
    .with_source(error)
}

/// See [`crate::sdf::structure_set`]. Every record must have an equal
/// topology: the same atoms, bonds, stereo, and hierarchy in the same order.
pub(crate) fn sdf_structure_set<'a>(
    records: impl IntoIterator<Item = &'a SdfRead>,
) -> Result<StructureSet, FormatError> {
    let records = records.into_iter().collect::<Vec<_>>();
    let topology = records
        .first()
        .ok_or_else(|| set_error(EditError::empty_source()))?
        .molfile
        .structure
        .shared_topology();
    let mut geometries = Vec::with_capacity(records.len());
    for (index, record) in records.iter().enumerate() {
        if *record.molfile.structure.topology() != *topology {
            return Err(
                set_error(EditError::topology_mismatch(TopologyMismatch::Structure))
                    .in_record(index + 1),
            );
        }
        geometries.push(Geometry::new(record.molfile.structure.positions().clone()));
    }
    for (key, column) in record_columns(&records) {
        for (index, geometry) in geometries.iter_mut().enumerate() {
            if let Some(value) = column.value(index).expect("a cell per record") {
                geometry
                    .properties_mut()
                    .owner_mut()
                    .insert(key, value)
                    .expect("stored cells are valid");
            }
        }
    }
    StructureSet::from_geometries(topology, geometries).map_err(set_error)
}

/// The columns the records' data fields state, one cell per record, as
/// [`crate::sdf::structure_set`] describes.
fn record_columns<'a>(records: &[&'a SdfRead]) -> Vec<(&'a str, PropertyColumn)> {
    // Each name's trimmed value per record; `None` marks a name that some
    // record repeats.
    let mut fields = BTreeMap::<&str, Option<Vec<Option<&str>>>>::new();
    for (index, record) in records.iter().enumerate() {
        for field in &record.data_fields {
            let entry = fields
                .entry(field.name())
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
    fields
        .into_iter()
        .filter_map(|(name, values)| Some((name, values?)))
        .filter_map(|(name, values)| {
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
            values
                .iter()
                .any(Option::is_some)
                .then(|| (name, text_column(&values)))
        })
        .collect()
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
        return PropertyColumn::Real(values);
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
