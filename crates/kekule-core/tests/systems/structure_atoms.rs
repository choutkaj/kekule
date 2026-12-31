//! Per-atom reads of a structure: the topology's chemistry beside the
//! geometry's state, by one atom index.

use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, TopologyEditor};
use kekule_core::units::Area;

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
    let (topology, _) = editor.finish().unwrap();
    let positions = Positions::from_nm([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap();
    (Structure::new(topology, positions).unwrap(), carbon)
}

#[test]
fn structure_atom_reads_join_topology_chemistry_with_geometry_state() {
    let (mut structure, carbon) = carbon_monoxide();
    assert_eq!(carbon, ATOM0);
    structure
        .geometry_mut()
        .set_occupancy(ATOM0, Some(0.5))
        .unwrap();
    structure
        .geometry_mut()
        .set_b_factor(ATOM0, Some(Area::from_angstrom2(20.0)))
        .unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key("charge"), ATOM0, Some(PropertyValue::Int(-1)))
        .unwrap();

    let topology = structure.topology();
    assert_eq!(topology.atom(carbon).unwrap().element().symbol(), "C");
    assert_eq!(structure.position(carbon), Some(Point3::origin()));
    assert_eq!(structure.occupancy(carbon), Some(0.5));
    let b_factor = structure.b_factor(carbon).unwrap().as_angstrom2();
    assert!((b_factor - 20.0).abs() < 1.0e-12);
    assert_eq!(
        structure
            .properties()
            .atoms()
            .value(&key("charge"), carbon)
            .unwrap(),
        Some(PropertyValue::Int(-1))
    );
    // Static annotations stay on the topology.
    assert_eq!(
        topology
            .properties()
            .atoms()
            .value(&key("charge"), carbon)
            .unwrap(),
        None
    );

    let oxygen = AtomIndex::new(1);
    assert_eq!(topology.atom(oxygen).unwrap().element().symbol(), "O");
    assert_eq!(structure.occupancy(oxygen), None);
    assert_eq!(structure.b_factor(oxygen), None);
    assert_eq!(
        topology.neighbors(oxygen).unwrap().collect::<Vec<_>>(),
        [carbon]
    );
    assert_eq!(topology.atom_indices().collect::<Vec<_>>(), [ATOM0, oxygen]);
    let missing = AtomIndex::new(2);
    assert!(topology.atom(missing).is_none());
    assert!(structure.position(missing).is_none());
    assert!(structure.position(AtomIndex::new(9)).is_none());
    let view = structure.as_structure_view();
    assert_eq!(view.position(carbon), structure.position(carbon));
    assert_eq!(view.topology().atom(oxygen), topology.atom(oxygen));
}
