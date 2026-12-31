use crate::support::{dense_array_failure, edit_failure};
use kekule::diagnostics::Countable;
use kekule::diagnostics::{EditError, EditErrorKind, IndexOutOfRange, LengthMismatch};
use std::error::Error;

use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::properties::{
    PropertyColumn, PropertyKey, PropertyUnit, PropertyValue, PropertyValueRef,
};
use kekule::smiles;
use kekule::structure::{Geometry, Positions, Structure, StructureSet};
use kekule::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule::units::Length;

fn two_atom_small(distance: f64) -> (Topology, Positions, AtomIndex, AtomIndex, BondIndex) {
    let mut graph = TopologyEditor::new();
    let carbon = Element::from_symbol("C").unwrap();
    let a = graph
        .add_atom(Atom::new(carbon))
        .expect("atom identifier capacity");
    let tombstone = graph
        .add_atom(Atom::new(carbon))
        .expect("atom identifier capacity");
    graph.delete_atom(tombstone).unwrap();
    let b = graph
        .add_atom(Atom::new(carbon))
        .expect("atom identifier capacity");
    let bond = graph.add_bond(a, b, BondOrder::Single).unwrap();
    let positions =
        Positions::from_angstrom([Point3::origin(), Point3::new(distance, 0.0, 0.0)]).unwrap();
    let (molecule, ids) = graph.finish().expect("valid test molecule");
    // Publication drops the deleted slot and renumbers later atoms densely.
    assert_eq!(ids.atom(tombstone), None);
    (
        molecule,
        positions,
        ids.atom(a).unwrap(),
        ids.atom(b).unwrap(),
        ids.bond(bond).unwrap(),
    )
}

#[test]
fn bulk_positions_copy_the_exact_slice_that_was_validated() {
    let finite = [Point3::new(1.0, 2.0, 3.0)];
    let invalid = [Point3::new(f64::NAN, 0.0, 0.0)];
    let mut structure = Structure::new(
        kekule::smiles::to_topology("C").unwrap(),
        Positions::zeros(1),
    )
    .unwrap();
    structure.geometry_mut().set_positions(&finite).unwrap();
    assert_eq!(structure.positions().values(), &finite);

    let before = structure.positions().clone();
    let error = structure
        .geometry_mut()
        .set_positions(&invalid)
        .unwrap_err();
    assert_eq!(
        edit_failure(&error),
        dense_array_failure(EditErrorKind::NonFinite { index: Some(0) })
    );
    assert_eq!(structure.positions(), &before);
}

#[test]
fn position_vectors_transfer_their_allocation_and_convert_units() {
    let mut values = Vec::with_capacity(8);
    values.extend([Point3::new(10.0, 20.0, -30.0), Point3::origin()]);
    let pointer = values.as_ptr();
    let capacity = values.capacity();
    let positions = Positions::from_angstrom(values).unwrap();
    assert_eq!(positions.values().as_ptr(), pointer);
    let values = positions.into_values();
    assert_eq!(values.as_ptr(), pointer);
    assert_eq!(values.capacity(), capacity);
    assert!((values[0].x - 1.0).abs() < 1.0e-14);
    assert!((values[0].y - 2.0).abs() < 1.0e-14);
    assert!((values[0].z + 3.0).abs() < 1.0e-14);
    assert_eq!(values[1], Point3::origin());
}

#[test]
fn owned_positions_reject_nonfinite_values() {
    let error = Positions::from_angstrom(vec![Point3::new(f64::INFINITY, 0.0, 0.0)]).unwrap_err();
    assert_eq!(
        edit_failure(&error),
        dense_array_failure(EditErrorKind::NonFinite { index: Some(0) })
    );
    let error =
        Positions::from_nm(vec![Point3::origin(), Point3::new(0.0, f64::NAN, 0.0)]).unwrap_err();
    assert_eq!(
        edit_failure(&error),
        dense_array_failure(EditErrorKind::NonFinite { index: Some(1) })
    );
}

#[test]
fn borrowed_property_reads_retain_string_storage_and_missing_cells() {
    let key = PropertyKey::new("label").unwrap();
    let text = String::from("a property that should be borrowed");
    let pointer = text.as_ptr();
    let row = AtomIndex::new;
    let mut geometry = Geometry::new(Positions::zeros(2));
    geometry
        .properties_mut()
        .atoms_mut()
        .insert(key.clone(), PropertyColumn::String(vec![Some(text), None]))
        .unwrap();
    let table = geometry.properties().atoms();
    let value = table.value_ref(&key, row(0)).unwrap().unwrap();
    let PropertyValueRef::String(text) = value else {
        panic!("expected string")
    };
    assert_eq!(text.as_ptr(), pointer);
    assert_eq!(
        value.to_value(),
        table.value(&key, row(0)).unwrap().unwrap()
    );
    assert_eq!(table.value_ref(&key, row(1)).unwrap(), None);
    assert_eq!(
        table
            .value_ref(&PropertyKey::new("missing").unwrap(), row(0))
            .unwrap(),
        None
    );
    assert!(matches!(
        table.value_ref(&key, row(2)).unwrap_err().kind(),
        EditErrorKind::IndexOutOfRange(payload)
            if *payload == IndexOutOfRange::new(Countable::Row, 2, 2)
    ));
    assert!(matches!(
        table
            .value_ref(&PropertyKey::new("missing").unwrap(), row(2))
            .unwrap_err()
            .kind(),
        EditErrorKind::IndexOutOfRange(payload)
            if *payload == IndexOutOfRange::new(Countable::Row, 2, 2)
    ));
}

#[test]
fn scalar_and_column_views_preserve_each_property_kind() {
    let cases = [
        (
            PropertyValue::Bool(true),
            PropertyColumn::Bool(vec![Some(true)]),
        ),
        (PropertyValue::Int(-3), PropertyColumn::Int(vec![Some(-3)])),
        (
            PropertyValue::real(4.5, PropertyUnit::Angstrom).unwrap(),
            PropertyColumn::Real {
                unit: PropertyUnit::Angstrom,
                values: vec![Some(4.5)],
            },
        ),
        (
            PropertyValue::String("retained".to_owned()),
            PropertyColumn::String(vec![Some("retained".to_owned())]),
        ),
    ];
    for (value, column) in cases {
        assert_eq!(value.as_ref(), column.value_ref(0).unwrap().unwrap());
        assert_eq!(value.as_ref().to_value(), value);
    }
    let scalar = PropertyValue::String("owned".into());
    let PropertyValue::String(owned) = &scalar else {
        unreachable!()
    };
    let PropertyValueRef::String(borrowed) = scalar.as_ref() else {
        unreachable!()
    };
    assert_eq!(borrowed.as_ptr(), owned.as_ptr());
}

#[test]
fn structural_error_chains_wrap_the_array_error() {
    let structure = Structure::new(smiles::to_topology("C").unwrap(), Positions::zeros(1)).unwrap();
    let mut set = StructureSet::from_structures([structure]).unwrap();
    let error = set.replace_positions([Positions::zeros(2)]).unwrap_err();
    let geometry = error.source().unwrap();
    assert!(geometry.is::<EditError>());
    // A geometry's array failure is the geometry's failure: the set's cause
    // displays the array error and has no source of its own.
    assert_eq!(
        edit_failure(geometry.downcast_ref().unwrap()),
        dense_array_failure(EditErrorKind::LengthMismatch(LengthMismatch::new(
            Countable::Row,
            1,
            2
        )))
    );
    assert!(geometry.source().is_none());
}

#[test]
fn borrowed_document_conversion_keeps_source_and_consuming_interpretation_moves_storage() {
    let document = smiles::parse_str("CC", Default::default()).unwrap();
    let first = document
        .interpret(Default::default())
        .unwrap()
        .into_topology();
    let second = document
        .interpret(Default::default())
        .unwrap()
        .into_topology();
    assert_eq!(first, second);
    assert_eq!(document.source(), "CC");

    let interpretation = document.interpret(Default::default()).unwrap();
    let id = interpretation.topology().atom_ids().next().unwrap();
    let atom_storage = interpretation.topology().atom(id).unwrap() as *const _;
    let molecule = interpretation.into_topology();
    assert_eq!(molecule.atom(id).unwrap() as *const _, atom_storage);
    let editor = molecule.into_editor();
    assert_eq!(editor.atom(id).unwrap() as *const _, atom_storage);
}

#[test]
fn copy_view_materialization_retains_owner_and_creates_independent_geometry() {
    let molecule = smiles::to_topology("CC").unwrap();
    let source = Structure::new(
        molecule,
        Positions::from_angstrom(vec![Point3::origin(), Point3::new(1.5, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    let view = source.as_structure_view();
    let mut owned = view.to_structure();
    assert_eq!(view.atom_count(), source.atom_count());
    assert!(std::sync::Arc::ptr_eq(
        &owned.shared_topology(),
        &source.shared_topology()
    ));
    // Geometry is shared until written, then the copy owns its own.
    assert_eq!(
        owned.positions().values().as_ptr(),
        source.positions().values().as_ptr()
    );
    let atom = source.topology().atom_ids().next().unwrap();
    owned
        .set_position(
            atom,
            (Point3::new(9.0, 0.0, 0.0)).scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    assert_ne!(
        owned.positions().values().as_ptr(),
        source.positions().values().as_ptr()
    );
    assert_eq!(view.position(atom).unwrap(), source.position(atom).unwrap());
    assert_ne!(
        owned.position(atom).unwrap(),
        source.position(atom).unwrap()
    );
}

#[test]
fn failed_publication_returns_the_editor_by_ownership_transfer() {
    // A neutral chlorine with three oxo double bonds is not publishable.
    let mut editor = TopologyEditor::new();
    let chlorine = editor
        .add_atom(Atom::new(Element::from_symbol("Cl").unwrap()))
        .unwrap();
    for order in [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Double,
        BondOrder::Double,
    ] {
        let oxygen = editor
            .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
            .unwrap();
        editor.add_bond(chlorine, oxygen, order).unwrap();
    }
    let failed = editor.finish().unwrap_err();
    let mut editor = failed.into_draft();
    assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    editor.append(&smiles::to_topology("C").unwrap()).unwrap();
    assert_eq!(editor.finish().unwrap().0.atom_count(), 6);
}

#[test]
fn positions_convert_source_units_before_structure_construction() {
    let mut graph = TopologyEditor::new();
    let atom = graph
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .expect("atom identifier capacity");
    let source = [Point3::new(0.15, 0.0, 0.0)];
    let positions = Positions::from_nm(source).unwrap();
    let (small, map) = graph.finish().unwrap();

    let structure = Structure::new(small, positions).unwrap();
    let atom = map.atom(atom).unwrap();
    assert_eq!(structure.position(atom).unwrap().x, 0.15);
    assert_eq!(source[0].x, 0.15);
}

#[test]
fn topology_allocation_is_shared_only_by_structure_clones() {
    let (small, positions, _, b, _) = two_atom_small(1.5);
    let structure = Structure::new(small.clone(), positions.clone()).unwrap();
    let mut cloned = structure.clone();
    cloned
        .set_position(
            b,
            (Point3::new(2.0, 0.0, 0.0)).scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let rebuilt = Structure::new(small.clone(), positions).unwrap();

    assert!(std::sync::Arc::ptr_eq(
        &structure.shared_topology(),
        &cloned.shared_topology()
    ));
    assert!(!std::sync::Arc::ptr_eq(
        &structure.shared_topology(),
        &rebuilt.shared_topology()
    ));
    // A topology clone keeps its layout, so equal positions on a clone of
    // the topology make an equal structure; moved positions do not.
    assert!(structure.topology().shares_layout(rebuilt.topology()));
    assert_ne!(structure, cloned);
    assert_eq!(structure, rebuilt);
    let other_layout = Structure::new(two_atom_small(1.5).0, rebuilt.positions().clone()).unwrap();
    assert!(!structure.topology().shares_layout(other_layout.topology()));
    assert_ne!(structure, other_layout);
}

#[test]
fn construction_copies_positions_and_preserves_sources() {
    let (small, positions, _a, _, _) = two_atom_small(1.0);
    let source = small.clone();
    let mut structure = Structure::new(small.clone(), positions.clone()).unwrap();
    let atom = AtomIndex::new(0);
    structure
        .set_position(
            atom,
            (Point3::new(3.0, 0.0, 0.0)).scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    assert_eq!(small, source);
    assert_eq!(positions.get(0).unwrap(), Point3::new(0.0, 0.0, 0.0));
    assert_eq!(structure.topology().unique_molecules().len(), 1);
}
