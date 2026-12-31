use super::*;
use crate::diagnostics::{EditError, EditErrorKind};
use crate::topology::AtomIndex;

type Table = PropertyTable<AtomIndex>;

fn key(value: &str) -> String {
    value.to_owned()
}

#[test]
fn every_column_type_supports_missing_values_and_deterministic_iteration() {
    let mut table = Table::new(3);
    table
        .insert(
            key("z_string"),
            PropertyColumn::String(vec![None, Some("x".into()), None]),
        )
        .unwrap();
    table
        .insert(
            key("a_bool"),
            PropertyColumn::Bool(vec![Some(true), None, Some(false)]),
        )
        .unwrap();
    table
        .insert(key("m_int"), PropertyColumn::Int(vec![None, Some(3), None]))
        .unwrap();
    table
        .insert(
            key("r_real"),
            PropertyColumn::Real(vec![Some(1.0), None, Some(2.0)]),
        )
        .unwrap();
    assert_eq!(
        table.iter().map(|(key, _)| key).collect::<Vec<_>>(),
        ["a_bool", "m_int", "r_real", "z_string"]
    );
    assert_eq!(table.value("m_int", AtomIndex::new(0)).unwrap(), None);
    assert_eq!(
        table.value("m_int", AtomIndex::new(1)).unwrap(),
        Some(PropertyValue::Int(3))
    );
}

#[test]
fn table_updates_are_transactional_and_normalize_all_missing() {
    let mut table = Table::new(2);
    let length_error = table.insert(key("bad_len"), PropertyColumn::Bool(vec![Some(true)]));
    assert!(matches!(
        length_error.as_ref().map_err(EditError::kind),
        Err(EditErrorKind::LengthMismatch(_))
    ));
    assert!(!table.has_data());

    table
        .insert(key("distance"), PropertyColumn::Real(vec![Some(1.0), None]))
        .unwrap();
    table
        .insert(
            key("distance"),
            PropertyColumn::Real(vec![Some(5.0), Some(10.0)]),
        )
        .unwrap();
    assert_eq!(
        table.value("distance", AtomIndex::new(0)).unwrap(),
        Some(PropertyValue::Real(5.0))
    );

    let before = table.clone();
    assert!(matches!(
        table
            .insert(key("distance"), PropertyColumn::Int(vec![Some(1), Some(2)]))
            .as_ref()
            .map_err(EditError::kind),
        Err(EditErrorKind::PropertyTypeMismatch { key }) if key == "distance"
    ));
    assert_eq!(table, before);
    assert!(matches!(
        table
            .insert(
                key("finite"),
                PropertyColumn::Real(vec![Some(f64::INFINITY), None]),
            )
            .as_ref()
            .map_err(EditError::kind),
        Err(EditErrorKind::NonFinite { index: Some(0) })
    ));

    table.set_cell(key("distance"), 0, None).unwrap();
    table.set_cell(key("distance"), 1, None).unwrap();
    assert!(table.get("distance").is_none());
    table
        .insert(key("missing"), PropertyColumn::Int(vec![None, None]))
        .unwrap();
    assert!(table.get("missing").is_none());
}

#[test]
fn failed_single_cell_updates_leave_the_existing_column_unchanged() {
    let mut table = Table::new(3);
    table
        .insert(
            key("distance"),
            PropertyColumn::Real(vec![Some(1.0), Some(2.0), None]),
        )
        .unwrap();

    for invalid in [
        PropertyValue::Int(4),
        PropertyValue::Bool(true),
        PropertyValue::Real(f64::INFINITY),
    ] {
        let before = table.clone();
        assert!(table.set_cell(key("distance"), 1, Some(invalid)).is_err());
        assert_eq!(table, before);
    }
}

#[test]
fn failed_row_copies_leave_the_destination_unchanged() {
    let mut table = Table::new(3);
    table
        .insert(
            key("distance"),
            PropertyColumn::Real(vec![Some(1.0), None, None]),
        )
        .unwrap();
    table.remove_row(2);
    let mut source = Table::new(1);
    source
        .insert(key("a_label"), PropertyColumn::Int(vec![Some(7)]))
        .unwrap();

    let mut conflicting = source.clone();
    conflicting
        .insert(key("distance"), PropertyColumn::Int(vec![Some(4)]))
        .unwrap();
    let before = table.clone();
    assert!(table.copy_rows_from(&conflicting, &[1]).is_err());
    assert_eq!(table, before);
    assert_eq!(
        table.copy_rows_from(&source, &[2]),
        Err(EditError::removed_row(2))
    );
    assert_eq!(table, before);
    assert!(table.copy_rows_from(&source, &[3]).is_err());
    assert_eq!(table, before);

    table.copy_rows_from(&source, &[1]).unwrap();
    assert_eq!(
        table.value("a_label", AtomIndex::new(1)).unwrap(),
        Some(PropertyValue::Int(7))
    );
}

#[test]
fn single_cell_real_updates_store_the_value_as_given() {
    let mut table = Table::new(2);
    table
        .insert(key("distance"), PropertyColumn::Real(vec![Some(1.0), None]))
        .unwrap();
    table
        .set_cell(key("distance"), 1, Some(PropertyValue::Real(5.0)))
        .unwrap();

    assert_eq!(
        table.get("distance"),
        Some(&PropertyColumn::Real(vec![Some(1.0), Some(5.0)]))
    );
}

#[test]
fn successful_single_cell_update_keeps_the_column_allocation() {
    let mut table = Table::new(4);
    table
        .insert(
            key("labels"),
            PropertyColumn::String(vec![Some("a".into()), None, None, None]),
        )
        .unwrap();
    let before = match table.get("labels").unwrap() {
        PropertyColumn::String(values) => values.as_ptr(),
        _ => unreachable!(),
    };

    table
        .set_cell(key("labels"), 3, Some(PropertyValue::String("d".into())))
        .unwrap();

    let after = match table.get("labels").unwrap() {
        PropertyColumn::String(values) => values.as_ptr(),
        _ => unreachable!(),
    };
    assert_eq!(after, before);
}

#[test]
fn clearing_the_final_populated_cell_removes_the_column() {
    let mut table = Table::new(4);
    table
        .set_cell(key("flag"), 2, Some(PropertyValue::Bool(true)))
        .unwrap();
    table.set_cell(key("flag"), 2, None).unwrap();
    assert_eq!(table.get("flag"), None);
    assert!(!table.has_data());
}

#[test]
fn checked_projection_preserves_columns_and_missing_cells() {
    let mut table = Table::new(3);
    table
        .insert(
            key("flag"),
            PropertyColumn::Bool(vec![Some(true), None, Some(false)]),
        )
        .unwrap();
    let selected = table.select_indices(&[2, 1]).unwrap();
    assert_eq!(selected.len(), 2);
    assert_eq!(
        selected.value("flag", AtomIndex::new(0)).unwrap(),
        Some(PropertyValue::Bool(false))
    );
    assert_eq!(selected.value("flag", AtomIndex::new(1)).unwrap(), None);
    assert!(matches!(
        table.select_indices(&[3]).as_ref().map_err(EditError::kind),
        Err(EditErrorKind::IndexOutOfRange(_))
    ));
}

#[test]
fn optional_projection_is_column_wise_and_preserves_real_values() {
    let mut table = Table::new(3);
    table
        .insert(
            key("distance"),
            PropertyColumn::Real(vec![Some(1.0), None, Some(3.0)]),
        )
        .unwrap();
    table
        .insert(
            key("label"),
            PropertyColumn::String(vec![Some("a".into()), None, Some("c".into())]),
        )
        .unwrap();

    let selected = table
        .select_optional_indices(&[Some(2), None, Some(0), Some(1)])
        .unwrap();
    assert_eq!(
        selected.get("distance"),
        Some(&PropertyColumn::Real(vec![
            Some(3.0),
            None,
            Some(1.0),
            None
        ]))
    );
    assert_eq!(
        selected.get("label"),
        Some(&PropertyColumn::String(vec![
            Some("c".into()),
            None,
            Some("a".into()),
            None,
        ]))
    );
    assert!(matches!(
        table
            .select_optional_indices(&[Some(3)])
            .as_ref()
            .map_err(EditError::kind),
        Err(EditErrorKind::IndexOutOfRange(_))
    ));
}

#[test]
fn generic_tables_do_not_reserve_structure_semantic_names() {
    let mut table = Table::new(1);
    table
        .set_cell(key("occupancy"), 0, Some(PropertyValue::Int(7)))
        .unwrap();
    table
        .insert(
            key("b_factor"),
            PropertyColumn::String(vec![Some("generic".into())]),
        )
        .unwrap();
    assert_eq!(
        table.value("occupancy", AtomIndex::new(0)).unwrap(),
        Some(PropertyValue::Int(7))
    );
    assert_eq!(
        table.value("b_factor", AtomIndex::new(0)).unwrap(),
        Some(PropertyValue::String("generic".into()))
    );
}
