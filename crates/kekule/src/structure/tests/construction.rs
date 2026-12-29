//! Structure construction, identity, and position-update regressions.

use crate::diagnostics::{Countable, LengthMismatch};
use crate::math::Point3;
use crate::molecule::{Atom, BondOrder, Element, Molecule};
use crate::topology::{AtomIndex, BondIndex};
use crate::structure::{Positions, StructureBuilder, StructureError};
use crate::topology::AtomSiteMetadata;
use crate::topology::{AtomIndex, TopologyBuildError};

fn two_atom_small(distance: f64) -> (Molecule, Positions, AtomIndex, AtomIndex, BondIndex) {
    let mut graph = crate::molecule::TopologyEditor::new();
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
    let (molecule, ids) = graph
        .finish_with_correspondence()
        .expect("connected test molecule");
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

fn one_atom_macro() -> (Molecule, Positions, AtomIndex) {
    let mut graph = crate::molecule::TopologyEditor::new();
    let atom = graph
        .add_atom(Atom::new(Element::from_symbol("N").unwrap()))
        .expect("atom identifier capacity");
    let positions = Positions::from_angstrom([Point3::new(2.0, 0.0, 0.0)]).unwrap();
    (graph.finish().unwrap(), positions, atom)
}

#[test]
fn structure_uses_compact_local_ids_and_dense_round_trips() {
    let (small, positions, a, b, _) = two_atom_small(1.5);
    let mut builder = StructureBuilder::new();
    let instance = builder.add_molecule(small.clone(), &positions).unwrap();
    let structure = builder.build().unwrap();
    let qa = AtomIndex::new(instance, a);
    let qb = AtomIndex::new(instance, b);
    assert_eq!(structure.topology().atom_ids(), &[qa, qb]);
    assert_eq!(
        structure
            .topology()
            .atom_id(structure.topology().atom_index(qb).unwrap()),
        Some(qb)
    );
    assert_eq!(structure.position(qb).unwrap(), Point3::new(0.15, 0.0, 0.0));
    assert_eq!((a, b), (AtomIndex::new(0), AtomIndex::new(1)));
    assert!(structure
        .topology()
        .atom(AtomIndex::new(instance, AtomIndex::new(2)))
        .is_none());
}

#[test]
fn mixed_instances_and_hierarchy_use_qualified_ids() {
    let (small, small_positions, _, _, _) = two_atom_small(1.0);
    let (macromolecule, macro_positions, atom) = one_atom_macro();
    let mut builder = StructureBuilder::new();
    let small_id = builder
        .add_molecule(small.clone(), &small_positions)
        .unwrap();
    let macro_id = builder
        .add_molecule(macromolecule.clone(), &macro_positions)
        .unwrap();
    let chain = builder
        .topology_mut()
        .hierarchy_mut()
        .add_chain("A", None)
        .unwrap();
    let residue = builder
        .topology_mut()
        .hierarchy_mut()
        .add_residue(chain, "GLY", Some(1), None, None)
        .unwrap();
    let site = builder
        .topology_mut()
        .hierarchy_mut()
        .add_atom_site(
            residue,
            AtomIndex::new(macro_id, atom),
            AtomSiteMetadata::default(),
        )
        .unwrap();
    let structure = builder.build().unwrap();
    assert_ne!(small_id, macro_id);
    assert!(std::ptr::eq(
        structure.topology().instance(small_id).unwrap().molecule(),
        structure
            .topology()
            .instance(small_id)
            .unwrap()
            .definition()
            .molecule()
    ));
    assert_eq!(
        structure.topology().atom_site(site).unwrap().atom().id(),
        AtomIndex::new(macro_id, atom)
    );
}

#[test]
fn repeated_molecules_get_distinct_instance_ids() {
    let (small, positions, atom, _, _) = two_atom_small(1.0);
    let mut builder = StructureBuilder::new();
    let first = builder.add_molecule(small.clone(), &positions).unwrap();
    let second = builder.add_molecule(small.clone(), &positions).unwrap();
    let structure = builder.build().unwrap();
    assert_ne!(first, second);
    assert_ne!(
        AtomIndex::new(first, atom),
        AtomIndex::new(second, atom)
    );
    assert_eq!(structure.topology().instance_count(), 2);
}

#[test]
fn construction_rejects_empty_and_mismatched_positions_transactionally() {
    assert!(matches!(
        StructureBuilder::new().build(),
        Err(StructureError::TopologyBuild(error))
            if *error == TopologyBuildError::NoMoleculeInstances
    ));
    let (small, _positions, _, _, _) = two_atom_small(1.0);
    let wrong_count = Positions::from_angstrom([Point3::origin()]).unwrap();
    let mut builder = StructureBuilder::new();
    assert!(matches!(
        builder.add_molecule(small.clone(), &wrong_count),
        Err(StructureError::InstancePositionCountMismatch(payload)) if payload == LengthMismatch::new(Countable::Position, 2, 1)
    ));
    assert!(matches!(
        builder.build(),
        Err(StructureError::TopologyBuild(error))
            if *error == TopologyBuildError::NoMoleculeInstances
    ));
}
