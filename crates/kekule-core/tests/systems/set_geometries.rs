//! Geometries of a structure set: the editor a set lends, and the set's own
//! properties beside each geometry's.

use std::sync::Arc;

use crate::support::{dense_array_failure, edit_result};
use kekule_core::diagnostics::{Countable, EditErrorKind, LengthMismatch};
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule_core::structure::{Positions, Structure, StructureSet};
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, AtomSelection};

const ATOM0: AtomIndex = AtomIndex::new(0);

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// Carbon monoxide at the origin and 1 nm along x, and its carbon.
fn carbon_monoxide() -> (Structure, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let topology = Arc::new(editor.finish().unwrap().0);
    let positions = Positions::from_nm([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap();
    (Structure::new(topology, positions).unwrap(), carbon)
}

#[test]
fn geometry_editor_preserves_dimensions_and_validated_values() {
    let (structure, _) = carbon_monoxide();
    let mut set = StructureSet::from_structures([structure]).unwrap();
    {
        let mut member = set.get_mut(0).unwrap();
        let properties = member.properties().clone();
        assert!(member
            .properties_mut()
            .atoms_mut()
            .insert(key("short"), PropertyColumn::Int(vec![Some(1)]))
            .is_err());
        assert_eq!(member.properties(), &properties);
        assert_eq!(
            edit_result(member.set_positions(&[Point3::origin(); 3])),
            Err(dense_array_failure(EditErrorKind::LengthMismatch(
                LengthMismatch::new(Countable::Row, 2, 3)
            )))
        );
        assert_eq!(member.positions().len(), 2);
    }
    let member = set.get(0).unwrap();
    assert_eq!(member.positions().len(), 2);
}

#[test]
fn set_and_geometry_properties_are_separate() {
    let (mut structure, atom) = carbon_monoxide();
    let mut geometry = structure.geometry_mut();
    let mut properties = geometry.properties_mut();
    properties
        .atoms_mut()
        .set_value(key("member_atom"), ATOM0, Some(PropertyValue::Int(1)))
        .unwrap();
    let mut set = StructureSet::from_structures([structure]).unwrap();
    set.properties_mut()
        .insert(key("collection"), PropertyValue::Bool(true))
        .unwrap();
    set.get_mut(0)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(key("member"), PropertyValue::Int(1))
        .unwrap();
    assert!(!set.properties().is_empty());
    assert_eq!(set.properties().get(&key("member")), None);
    let member = set.get(0).unwrap();
    assert_eq!(member.properties().owner().get(&key("collection")), None);
    assert_eq!(
        member.properties().owner().get(&key("member")),
        Some(&PropertyValue::Int(1))
    );
    assert_eq!(
        member
            .properties()
            .atoms()
            .value(&key("member_atom"), ATOM0)
            .unwrap(),
        Some(PropertyValue::Int(1))
    );

    let cloned = set.clone();
    assert_eq!(cloned.properties(), set.properties());
    let selection = AtomSelection::from_atoms(set.shared_topology(), [atom]).unwrap();
    let subset = set.subset(&selection).unwrap();
    assert!(subset.properties().is_empty());
    assert_eq!(
        subset.get(0).unwrap().properties().owner(),
        set.get(0).unwrap().properties().owner()
    );
}
