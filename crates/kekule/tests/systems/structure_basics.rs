//! Structure and structure-set construction, subsets, and the per-atom
//! state that follows structures into geometries.

use kekule::diagnostics::{Countable, LengthMismatch, TopologyMismatch};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::structure::{
    DenseArrayError, Geometry, Positions, Structure, StructureError, StructureSet,
    StructureSetError,
};
use kekule::topology::{AtomIndex, AtomSelection, BondIndex, Topology, TopologyEditor};
use kekule::units::{Area, Length};
use std::sync::Arc;

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

const ATOM0: AtomIndex = AtomIndex::new(0);
const BOND0: BondIndex = BondIndex::new(0);

fn structure_fixture() -> (Structure, AtomIndex, BondIndex) {
    let mut editor = TopologyEditor::new();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    let bond = editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let positions = Positions::from_nm([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap();
    (
        Structure::new(Arc::new(topology), positions).unwrap(),
        map.atom(carbon).unwrap(),
        map.bond(bond).unwrap(),
    )
}

fn single_atom_topology() -> Topology {
    let mut editor = TopologyEditor::new();
    editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    editor.finish().unwrap().0
}

fn single_position(x: f64) -> Positions {
    Positions::from_nm([Point3::new(x, 0.0, 0.0)]).unwrap()
}

fn cell() -> PeriodicCell {
    PeriodicCell::orthorhombic(
        (Vector3::new(10.0, 10.0, 10.0)) * Length::from_angstrom(1.0).as_nm(),
        [true; 3],
    )
    .unwrap()
}

#[test]
fn canonical_structure_constructors_accept_owned_and_shared_topology() {
    let owned = Structure::new(single_atom_topology(), single_position(1.0)).unwrap();
    let shared = owned.shared_topology();
    let shared_structure = Structure::new(Arc::clone(&shared), single_position(2.0)).unwrap();
    assert!(Arc::ptr_eq(&shared_structure.shared_topology(), &shared));

    let complete = Structure::new(Arc::clone(&shared), single_position(3.0))
        .unwrap()
        .with_cell(cell());
    assert!(Arc::ptr_eq(&complete.shared_topology(), &shared));
    assert_eq!(complete.cell(), Some(&cell()));
    assert_eq!(complete.positions(), &single_position(3.0));
    assert_eq!(complete.occupancies(), None);
    assert!(complete.properties().is_empty());
}

#[test]
fn structures_reject_excess_replacement_positions_unchanged() {
    let mut structure = Structure::new(single_atom_topology(), single_position(1.0)).unwrap();
    let before = structure.clone();
    assert_eq!(
        structure
            .geometry_mut()
            .set_positions(&[Point3::origin(); 2]),
        Err(StructureError::Positions(Box::new(
            DenseArrayError::CountMismatch(LengthMismatch::new(Countable::Row, 1, 2))
        )))
    );
    assert_eq!(structure, before);
    assert_eq!(structure.positions(), &single_position(1.0));
}

#[test]
fn canonical_structure_set_constructors_accept_owned_and_shared_topology() {
    let owned_new = StructureSet::new(single_atom_topology());
    let shared = owned_new.shared_topology();
    let shared_new = StructureSet::new(Arc::clone(&shared));
    assert!(Arc::ptr_eq(&shared_new.shared_topology(), &shared));

    let owned_members = StructureSet::from_geometries(
        single_atom_topology(),
        [Geometry::new(single_position(1.0))],
    )
    .unwrap();
    let shared_members = StructureSet::from_geometries(
        owned_members.shared_topology(),
        [Geometry::new(single_position(2.0))],
    )
    .unwrap();
    assert!(owned_members
        .topology()
        .shares_layout(shared_members.topology()));
}

#[test]
fn sets_from_structures_accept_equal_layouts_and_refuse_others() {
    let structure = |smiles: &str| {
        let topology = kekule::smiles::to_topology(smiles).unwrap();
        let atoms = topology.atom_count();
        Structure::new(topology, Positions::zeros(atoms)).unwrap()
    };
    // Published separately with equal contents: one layout.
    let set = StructureSet::from_structures([structure("CO"), structure("CO")]).unwrap();
    assert_eq!(set.len(), 2);
    // The same atoms and bonds in another dense order are another layout.
    for structures in [
        [structure("CO"), structure("OC")],
        [structure("CO"), structure("CC")],
    ] {
        assert_eq!(
            StructureSet::from_structures(structures).unwrap_err(),
            StructureSetError::TopologyMismatch(TopologyMismatch::Structure)
        );
    }
}

#[test]
fn structure_subset_projects_entity_state_and_drops_owner_properties() {
    let (mut structure, atom, bond) = structure_fixture();
    structure
        .geometry_mut()
        .set_occupancy(ATOM0, Some(0.5))
        .unwrap();
    let mut geometry = structure.geometry_mut();
    let mut properties = geometry.properties_mut();
    properties
        .owner_mut()
        .insert(key("energy"), PropertyValue::Int(3))
        .unwrap();
    properties
        .atoms_mut()
        .set_value(key("selected"), ATOM0, Some(PropertyValue::Bool(true)))
        .unwrap();
    properties
        .bonds_mut()
        .set_value(
            key("bond_selected"),
            BOND0,
            Some(PropertyValue::String("yes".into())),
        )
        .unwrap();
    let selection = AtomSelection::from_atoms(structure.shared_topology(), [atom]).unwrap();
    let subset = structure.subset(&selection).unwrap();
    assert!(subset.properties().owner().is_empty());
    assert_eq!(subset.occupancies(), Some([Some(0.5)].as_slice()));
    assert_eq!(
        subset
            .properties()
            .atoms()
            .value(&key("selected"), ATOM0)
            .unwrap(),
        Some(PropertyValue::Bool(true))
    );
    assert!(subset.properties().bonds().is_empty());
    let all_selection = AtomSelection::all(structure.shared_topology());
    let fully_retained = structure.subset(&all_selection).unwrap();
    let bond_index = fully_retained.topology().bond_ids().next().unwrap();
    assert_eq!(bond_index, bond);
    assert_eq!(
        fully_retained
            .properties()
            .bonds()
            .value(&key("bond_selected"), BOND0)
            .unwrap(),
        Some(PropertyValue::String("yes".into()))
    );
}

#[test]
fn occupancies_and_b_factors_follow_structures_into_geometries() {
    let (mut structure, _, _) = structure_fixture();
    structure
        .geometry_mut()
        .set_occupancy(ATOM0, Some(0.5))
        .unwrap();
    structure
        .geometry_mut()
        .set_b_factor(ATOM0, Some(Area::from_angstrom2(20.0)))
        .unwrap();
    structure.geometry_mut().set_cell(Some(cell()));

    // Structures become geometries with their occupancies, B-factors, cell, and rows.
    let set = StructureSet::from_structures([structure.clone()]).unwrap();
    let member = set.get(0).unwrap();
    assert_eq!(member.occupancies(), Some([Some(0.5), None].as_slice()));
    assert_eq!(member.b_factors().unwrap(), structure.b_factors().unwrap());
    assert_eq!(member.cell(), Some(&cell()));
    assert_eq!(member.as_structure_view().occupancy(ATOM0), Some(0.5));
    assert_eq!(
        member.as_structure_view().occupancy(AtomIndex::new(2)),
        None
    );
    assert_eq!(member.to_structure(), structure);
}
