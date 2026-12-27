//! Structure construction, identity, and position-update regressions.

use crate::diagnostics::{Countable, LengthMismatch};
use crate::math::Point3;
use crate::molecule::{Atom, AtomId, BondId, BondOrder, Element, Molecule};
use crate::structure::{
    DenseArrayError, GeometryError, Positions, Structure, StructureBuildError, StructureBuilder,
};
use crate::topology::AtomSiteMetadata;
use crate::topology::{InstanceAtomId, MoleculeInstanceId, TopologyBuildError};
use crate::units::{Quantity, ANGSTROM, CANONICAL_LENGTH_UNIT, NANOMETER};

fn two_atom_small(distance: f64) -> (Molecule, Positions, AtomId, AtomId, BondId) {
    let mut graph = crate::molecule::MoleculeEditor::new();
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
    let positions = Positions::new(Quantity::new(
        [Point3::origin(), Point3::new(distance, 0.0, 0.0)],
        ANGSTROM,
    ))
    .unwrap();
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

fn one_atom_macro() -> (Molecule, Positions, AtomId) {
    let mut graph = crate::molecule::MoleculeEditor::new();
    let atom = graph
        .add_atom(Atom::new(Element::from_symbol("N").unwrap()))
        .expect("atom identifier capacity");
    let positions = Positions::new(Quantity::new([Point3::new(2.0, 0.0, 0.0)], ANGSTROM)).unwrap();
    (graph.finish().unwrap(), positions, atom)
}

#[test]
fn structure_uses_compact_local_ids_and_dense_round_trips() {
    let (small, positions, a, b, _) = two_atom_small(1.5);
    let mut builder = StructureBuilder::new();
    let instance = builder.add_molecule(small.clone(), &positions).unwrap();
    let structure = builder.build().unwrap();
    let qa = InstanceAtomId::new(instance, a);
    let qb = InstanceAtomId::new(instance, b);
    assert_eq!(structure.topology().atom_ids(), &[qa, qb]);
    assert_eq!(
        structure
            .topology()
            .atom_id(structure.topology().atom_index(qb).unwrap()),
        Some(qb)
    );
    assert_eq!(
        structure.position(qb).unwrap(),
        Quantity::new(Point3::new(0.15, 0.0, 0.0), CANONICAL_LENGTH_UNIT)
    );
    assert_eq!((a, b), (AtomId::new(0), AtomId::new(1)));
    assert!(structure
        .topology()
        .atom(InstanceAtomId::new(instance, AtomId::new(2)))
        .is_none());
}

#[test]
fn positions_convert_source_units_before_structure_construction() {
    let mut graph = crate::molecule::MoleculeEditor::new();
    let atom = graph
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .expect("atom identifier capacity");
    let source = [Point3::new(0.15, 0.0, 0.0)];
    let positions = Positions::new(Quantity::new(source, NANOMETER)).unwrap();
    let small = graph.finish().unwrap();

    let structure = Structure::from_molecule(small.clone(), &positions).unwrap();
    let qualified = InstanceAtomId::new(MoleculeInstanceId::new(0), atom);
    assert_eq!(
        structure.position(qualified).unwrap().unit(),
        CANONICAL_LENGTH_UNIT
    );
    assert_eq!(structure.position(qualified).unwrap().value().x, 0.15);
    assert_eq!(positions.values().unit(), CANONICAL_LENGTH_UNIT);
    assert_eq!(source[0].x, 0.15);
}

#[test]
fn topology_allocation_is_shared_only_by_structure_clones() {
    let (small, positions, _, b, _) = two_atom_small(1.5);
    let structure = Structure::from_molecule(small.clone(), &positions).unwrap();
    let mut cloned = structure.clone();
    cloned
        .set_position(
            InstanceAtomId::new(MoleculeInstanceId::new(0), b),
            Quantity::new(Point3::new(2.0, 0.0, 0.0), ANGSTROM),
        )
        .unwrap();
    let rebuilt = Structure::from_molecule(small.clone(), &positions).unwrap();

    assert!(std::sync::Arc::ptr_eq(
        &structure.shared_topology(),
        &cloned.shared_topology()
    ));
    assert!(!std::sync::Arc::ptr_eq(
        &structure.shared_topology(),
        &rebuilt.shared_topology()
    ));
    assert!(structure.topology().same_layout(rebuilt.topology()));
    assert_ne!(structure, cloned);
    assert_ne!(structure, rebuilt);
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
            InstanceAtomId::new(macro_id, atom),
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
        InstanceAtomId::new(macro_id, atom)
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
        InstanceAtomId::new(first, atom),
        InstanceAtomId::new(second, atom)
    );
    assert_eq!(structure.topology().instance_count(), 2);
}

#[test]
fn construction_copies_positions_and_preserves_sources() {
    let (small, positions, _a, _, _) = two_atom_small(1.0);
    let source = small.clone();
    let mut structure = Structure::from_molecule(small.clone(), &positions).unwrap();
    let atom = InstanceAtomId::new(MoleculeInstanceId::new(0), AtomId::new(0));
    structure
        .set_position(atom, Quantity::new(Point3::new(3.0, 0.0, 0.0), ANGSTROM))
        .unwrap();
    assert_eq!(small, source);
    assert_eq!(
        positions.get(0).unwrap(),
        Quantity::new(Point3::new(0.0, 0.0, 0.0), CANONICAL_LENGTH_UNIT)
    );
    assert_eq!(structure.topology().definition_count(), 1);
}

#[test]
fn construction_rejects_empty_and_mismatched_positions_transactionally() {
    assert!(matches!(
        StructureBuilder::new().build(),
        Err(StructureBuildError::Topology(
            TopologyBuildError::NoMoleculeInstances
        ))
    ));
    let (small, _positions, _, _, _) = two_atom_small(1.0);
    let wrong_count = Positions::new(Quantity::new([Point3::origin()], ANGSTROM)).unwrap();
    let mut builder = StructureBuilder::new();
    assert!(matches!(
        builder.add_molecule(small.clone(), &wrong_count),
        Err(StructureBuildError::InstancePositionCountMismatch(payload)) if payload == LengthMismatch::new(Countable::Position, 2, 1)
    ));
    assert!(matches!(
        builder.build(),
        Err(StructureBuildError::Topology(
            TopologyBuildError::NoMoleculeInstances
        ))
    ));
}

#[test]
fn position_updates_are_complete_finite_and_transactional() {
    let (small, positions, _a, _, _) = two_atom_small(1.0);
    let mut structure = Structure::from_molecule(small.clone(), &positions).unwrap();
    let original = structure.positions().values().value().to_vec();
    assert!(matches!(
        structure
            .geometry_mut()
            .set_positions(Quantity::new(&[Point3::default()], ANGSTROM)),
        Err(GeometryError::Array(error)) if matches!(*error, DenseArrayError::CountMismatch { .. })
    ));
    assert_eq!(
        structure.positions().values().into_value(),
        original.as_slice()
    );
    let mut invalid = original.clone();
    invalid[0] = Point3::new(f64::INFINITY, 0.0, 0.0);
    assert!(matches!(
        structure
            .geometry_mut()
            .set_positions(Quantity::new(&invalid, ANGSTROM)),
        Err(GeometryError::Array(error))
            if matches!(*error, DenseArrayError::NonFinite { index: 0 })
    ));
    assert_eq!(
        structure.positions().values().into_value(),
        original.as_slice()
    );
}
