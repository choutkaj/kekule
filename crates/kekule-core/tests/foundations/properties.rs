//! Owner properties and property tables of the public property API.

use kekule_core::diagnostics::EditErrorKind;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::{OwnerProperties, PropertyColumn, PropertyTable, PropertyValue};
use kekule_core::structure::{Geometry, Positions};
use kekule_core::topology::AtomIndex;

type Table = PropertyTable<AtomIndex>;

fn key(value: &str) -> String {
    value.to_owned()
}

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
}

#[test]
fn scalar_values_cover_the_complete_domain_and_reject_non_finite_reals() {
    let mut properties = OwnerProperties::new();
    properties
        .insert("bool", PropertyValue::Bool(true))
        .unwrap();
    properties.insert("int", PropertyValue::Int(-7)).unwrap();
    properties.insert("real", PropertyValue::Real(2.5)).unwrap();
    properties
        .insert("string", PropertyValue::String("value".into()))
        .unwrap();
    assert_eq!(properties.iter().count(), 4);
    assert_eq!(
        properties.iter().map(|(key, _)| key).collect::<Vec<_>>(),
        ["bool", "int", "real", "string"]
    );
    let error = properties
        .insert("nan", PropertyValue::Real(f64::NAN))
        .unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::NonFinite { index: None });
    assert_eq!(error.to_string(), "The property value is not finite.");
}

#[test]
fn any_string_is_a_key_in_byte_order() {
    let long = "k".repeat(300);
    let keys = [
        "zeta",
        "",
        "a b",
        " padded ",
        "unicode_µ",
        "Zeta",
        "line\nbreak",
        "<angled>",
        long.as_str(),
    ];
    let mut sorted = keys.to_vec();
    sorted.sort_unstable();

    let mut properties = OwnerProperties::new();
    for (index, key) in keys.iter().enumerate() {
        let value = PropertyValue::Int(i64::try_from(index).unwrap());
        assert_eq!(properties.insert(*key, value), Ok(None), "{key:?}");
    }
    assert_eq!(properties.keys().collect::<Vec<_>>(), sorted);
    for (index, key) in keys.iter().enumerate() {
        let value = PropertyValue::Int(i64::try_from(index).unwrap());
        assert_eq!(properties.get(key), Some(&value), "{key:?}");
    }
    assert_eq!(properties.remove(""), Some(PropertyValue::Int(1)));
    assert_eq!(properties.get(""), None);
    assert_eq!(properties.len(), keys.len() - 1);

    // A table takes the same keys, in the same order.
    let mut geometry = Geometry::new(Positions::zeros(1));
    let mut geometry_properties = geometry.properties_mut();
    let mut atoms = geometry_properties.atoms_mut();
    for key in keys {
        atoms
            .set_value(key, AtomIndex::new(0), Some(PropertyValue::Bool(true)))
            .unwrap();
    }
    assert_eq!(atoms.keys().collect::<Vec<_>>(), sorted);
    for key in keys {
        assert_eq!(
            atoms.value(key, AtomIndex::new(0)),
            Ok(Some(PropertyValue::Bool(true))),
            "{key:?}"
        );
    }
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
fn properties_can_be_mutated_without_topology_changes() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");
    let name = String::from("name");
    let role = String::from("role");
    let source = String::from("source");
    mol.properties_mut()
        .owner_mut()
        .insert(
            name.clone(),
            PropertyValue::String("carbon monoxide".to_owned()),
        )
        .unwrap();
    mol.properties_mut()
        .atoms_mut()
        .set_value(
            role.clone(),
            a,
            Some(PropertyValue::String("donor".to_owned())),
        )
        .unwrap();
    mol.properties_mut()
        .bonds_mut()
        .set_value(source.clone(), bond, Some(PropertyValue::Bool(true)))
        .unwrap();

    assert_eq!(mol.atom_count(), 2);
    assert_eq!(mol.bond_count(), 1);
    assert_eq!(
        mol.properties().owner().get(&name),
        Some(&PropertyValue::String("carbon monoxide".to_owned()))
    );
    assert_eq!(
        mol.properties().atoms().value(&role, a).unwrap(),
        Some(PropertyValue::String("donor".to_owned()))
    );
    assert_eq!(
        mol.properties().bonds().value(&source, bond).unwrap(),
        Some(PropertyValue::Bool(true))
    );
}
