//! Explicit dense atom order: interpretation, editing, subsets.

use std::sync::Arc;

use kekule::math::Point3;
use kekule::molecule::{Atom, AtomId, BondOrder, Element};
use kekule::smiles;
use kekule::structure::{Positions, Structure};
use kekule::topology::{
    AtomSelection, InstanceAtomId, MoleculeInstanceId, Topology, TopologyAtomIndex,
};
use kekule::units::{Quantity, ANGSTROM};

/// The topology of the complete `instances`, as a whole-instance subset.
fn instance_subset(
    source: &Arc<Topology>,
    instances: impl IntoIterator<Item = MoleculeInstanceId>,
) -> Result<Arc<Topology>, Box<dyn std::error::Error>> {
    let selection = AtomSelection::for_instances(Arc::clone(source), instances)?;
    Ok(kekule::topology::Topology::subset(source.clone(), &selection)?.shared_topology())
}

/// The topology of every instance except `instances`.
fn instance_complement(
    source: &Arc<Topology>,
    instances: impl IntoIterator<Item = MoleculeInstanceId>,
) -> Result<Arc<Topology>, Box<dyn std::error::Error>> {
    let selection = AtomSelection::for_instances(Arc::clone(source), instances)?.complement();
    Ok(kekule::topology::Topology::subset(source.clone(), &selection)?.shared_topology())
}

fn molecule(source: &str) -> kekule::molecule::Molecule {
    smiles::to_molecules(source).unwrap().remove(0)
}

fn positions(xs: &[f64]) -> Positions {
    Positions::new(Quantity::new(
        xs.iter()
            .map(|&x| Point3::new(x, 0.0, 0.0))
            .collect::<Vec<_>>(),
        ANGSTROM,
    ))
    .unwrap()
}

fn xs(structure: &Structure) -> Vec<f64> {
    structure
        .positions()
        .values()
        .value()
        .iter()
        .map(|point| (point.x * 10.0).round())
        .collect()
}

fn atom(instance: MoleculeInstanceId, raw: u32) -> InstanceAtomId {
    InstanceAtomId::new(instance, AtomId::new(raw))
}

/// Methanol C and O with a water oxygen between them, at x = 0, 1, 2 Å.
/// SMILES keeps the written atom order across its components.
fn interleaved() -> (Structure, [InstanceAtomId; 3]) {
    let topology = smiles::to_topology("C1.O.O1").unwrap();
    let [methanol, water] = [0, 1].map(MoleculeInstanceId::new);
    let order = [atom(methanol, 0), atom(water, 0), atom(methanol, 1)];
    assert_eq!(topology.atom_ids(), order);
    let structure = Structure::new(topology, positions(&[0.0, 1.0, 2.0])).unwrap();
    (structure, order)
}

#[test]
fn an_explicit_order_maps_ids_rows_and_positions_both_ways() {
    let (structure, order) = interleaved();
    let topology = structure.topology();
    for (dense, &id) in topology.atom_ids().iter().enumerate() {
        assert_eq!(
            topology.atom_index(id),
            Some(TopologyAtomIndex::new(dense as u32))
        );
    }
    // Bonds stay in instance order regardless of atom order.
    assert_eq!(topology.bond_ids().len(), 1);
    assert_eq!(topology.bond_ids()[0].instance(), order[0].instance());
    assert_eq!(xs(&structure), [0.0, 1.0, 2.0]);
    for (atom, x) in order.into_iter().zip([0.0, 1.0, 2.0]) {
        assert_eq!(
            (structure.position(atom).unwrap().value().x * 10.0).round(),
            x
        );
    }

    // Appending a molecule keeps the explicit order.
    let mut extended = topology.to_editor();
    let ammonia = extended.add_molecule(molecule("N")).unwrap();
    let (extended, ids) = extended.finish_with_correspondence().unwrap();
    let (appended, _) = ids.atom(ammonia.atoms()[&AtomId::new(0)]).unwrap();
    assert_eq!(
        extended.atom_ids(),
        &[order[0], order[1], order[2], appended]
    );
}

#[test]
fn smiles_topology_keeps_source_order_across_dot_separated_components() {
    // The ring closure joins the first and last atoms across the dots.
    let topology = smiles::to_topology("C1.O.C1").unwrap();
    assert_eq!(topology.instance_count(), 2);
    let [first, water] = [0, 1].map(MoleculeInstanceId::new);
    assert_eq!(
        topology.atom_ids(),
        &[atom(first, 0), atom(water, 0), atom(first, 1)]
    );
}

#[test]
fn editors_keep_surviving_atoms_in_source_order_and_append_new_atoms() {
    let (structure, [carbon, water_oxygen, oxygen]) = interleaved();
    // Editing handles follow dense order, so editor and structure positions agree.
    let editor = structure.to_editor();
    assert_eq!(editor.positions(), *structure.positions());
    let unchanged = editor.finish().unwrap();
    assert!(Arc::ptr_eq(
        &unchanged.shared_topology(),
        &structure.shared_topology()
    ));

    let mut editor = structure.to_editor();
    let [carbon, water_oxygen, oxygen] =
        [carbon, water_oxygen, oxygen].map(|atom| editor.topology().atom_handle(atom).unwrap());
    // Merging the water into methanol keeps every atom in place.
    editor
        .add_bond(oxygen, water_oxygen, BondOrder::Single)
        .unwrap();
    let added = editor
        .add_atom(
            Atom::new(Element::from_symbol("N").unwrap()),
            Quantity::new(Point3::new(3.0, 0.0, 0.0), ANGSTROM),
        )
        .unwrap();
    editor.add_bond(carbon, added, BondOrder::Single).unwrap();
    let (merged, ids) = editor.finish_with_correspondence().unwrap();
    assert_eq!(merged.topology().instance_count(), 1);
    assert_eq!(xs(&merged), [0.0, 1.0, 2.0, 3.0]);
    for (dense, handle) in [carbon, water_oxygen, oxygen, added]
        .into_iter()
        .enumerate()
    {
        assert_eq!(ids.atom(handle).unwrap().1.index(), dense);
    }

    let mut editor = structure.to_editor();
    let water_oxygen = editor
        .topology()
        .atom_handle(structure.topology().atom_ids()[1])
        .unwrap();
    editor.delete_atom(water_oxygen).unwrap();
    let removed = editor.finish().unwrap();
    assert_eq!(xs(&removed), [0.0, 2.0]);
    assert_eq!(
        removed
            .topology()
            .atoms()
            .map(|atom| atom.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "O"]
    );
}

#[test]
fn appending_a_structure_keeps_its_dense_order_and_positions() {
    let (source, _) = interleaved();
    let mut editor = kekule::structure::StructureEditor::new();
    let appended = editor.append_structure(&source).unwrap();
    for (dense, &atom) in source.topology().atom_ids().iter().enumerate() {
        assert_eq!(
            editor.position(appended.atom(atom).unwrap()).unwrap(),
            source.position(atom).unwrap(),
            "dense atom {dense}"
        );
    }
    let structure = editor.finish().unwrap();
    assert_eq!(xs(&structure), [0.0, 1.0, 2.0]);
    assert_eq!(
        structure
            .topology()
            .atoms()
            .map(|atom| atom.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "O", "O"]
    );
}

#[test]
fn subsets_and_instance_filters_keep_relative_source_order() {
    let (structure, [carbon, water_oxygen, oxygen]) = interleaved();
    let topology = structure.shared_topology();

    let selection =
        AtomSelection::from_atoms(Arc::clone(&topology), [oxygen, water_oxygen]).unwrap();
    let subset = kekule::topology::Topology::subset(topology.clone(), &selection).unwrap();
    assert_eq!(
        subset.correspondence().source_atom_indices(),
        &[TopologyAtomIndex::new(1), TopologyAtomIndex::new(2)]
    );
    let sliced = structure.subset(&selection).unwrap();
    assert_eq!(xs(&sliced), [1.0, 2.0]);

    let methanol = instance_subset(&topology, [carbon.instance()]).unwrap();
    assert_eq!(
        methanol
            .atoms()
            .map(|atom| atom.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "O"]
    );
    let water = instance_complement(&topology, [carbon.instance()]).unwrap();
    assert_eq!(water.atom_count(), 1);
}
