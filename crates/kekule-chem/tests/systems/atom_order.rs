//! Atom order is the order of construction: interpretation, editing,
//! subsets.

use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, AtomSelection, Topology, TopologyEditor};
use kekule_core::units::Length;

/// The topology of the complete `molecules`, as a whole-molecule subset.
fn molecule_subset(
    source: &Arc<Topology>,
    molecules: impl IntoIterator<Item = usize>,
) -> Result<Topology, Box<dyn std::error::Error>> {
    let molecules = molecules.into_iter().collect::<Vec<_>>();
    let selection = source.select_molecules(|molecule| molecules.contains(&molecule.index()));
    Ok(source.subset(&selection)?.0)
}

/// The topology of every molecule except `molecules`.
fn molecule_complement(
    source: &Arc<Topology>,
    molecules: impl IntoIterator<Item = usize>,
) -> Result<Topology, Box<dyn std::error::Error>> {
    let molecules = molecules.into_iter().collect::<Vec<_>>();
    let selection = source.select_molecules(|molecule| !molecules.contains(&molecule.index()));
    Ok(source.subset(&selection)?.0)
}

fn positions(xs: &[f64]) -> Positions {
    Positions::from_angstrom(
        xs.iter()
            .map(|&x| Point3::new(x, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .unwrap()
}

fn xs(structure: &Structure) -> Vec<f64> {
    structure
        .positions()
        .values()
        .iter()
        .map(|point| (point.x * 10.0).round())
        .collect()
}

fn symbols(topology: &Topology) -> Vec<&'static str> {
    topology
        .atoms()
        .map(|(_, atom)| atom.element().symbol())
        .collect()
}

fn atom(raw: u32) -> AtomIndex {
    AtomIndex::new(raw)
}

/// Methanol C and O with a water oxygen between them, at x = 0, 1, 2 Å.
/// SMILES keeps the written atom order across its components.
fn interleaved() -> (Structure, [AtomIndex; 3]) {
    let topology = smiles::read("C1.O.O1").unwrap();
    let order = [atom(0), atom(1), atom(2)];
    assert_eq!(symbols(&topology), ["C", "O", "O"]);
    assert_eq!(
        topology.molecule(0).unwrap().atom_indices(),
        [order[0], order[2]]
    );
    assert_eq!(topology.molecule(1).unwrap().atom_indices(), [order[1]]);
    let structure = Structure::new(topology, positions(&[0.0, 1.0, 2.0])).unwrap();
    (structure, order)
}

#[test]
fn atom_order_maps_rows_and_positions() {
    let (structure, order) = interleaved();
    let topology = structure.topology();
    assert_eq!(topology.atom_indices().collect::<Vec<_>>(), order);
    // The one bond joins the methanol atoms across the water.
    assert_eq!(topology.bond_count(), 1);
    let bond = topology.bonds().next().unwrap().1;
    assert_eq!((bond.a(), bond.b()), (order[0], order[2]));
    assert_eq!(xs(&structure), [0.0, 1.0, 2.0]);
    for (atom, x) in order.into_iter().zip([0.0, 1.0, 2.0]) {
        assert_eq!((structure.position(atom).unwrap().x * 10.0).round(), x);
    }

    // Appending a molecule keeps the order and adds its atoms after.
    let mut extended = topology.edit();
    let ammonia = extended.append(&smiles::read("N").unwrap()).unwrap();
    let (extended, map) = extended.finish().unwrap();
    let appended = map.atom(ammonia.atom(atom(0)).unwrap()).unwrap();
    assert_eq!(appended, atom(3));
    for old in order {
        assert_eq!(map.atom(old), Some(old));
    }
    assert_eq!(symbols(&extended), ["C", "O", "O", "N"]);
}

#[test]
fn smiles_topology_keeps_source_order_across_dot_separated_components() {
    // The ring closure joins the first and last atoms across the dots.
    let topology = smiles::read("C1.O.C1").unwrap();
    assert_eq!(topology.molecule_count(), 2);
    assert_eq!(symbols(&topology), ["C", "O", "C"]);
    assert_eq!(
        topology.molecule(0).unwrap().atom_indices(),
        [atom(0), atom(2)]
    );
    assert_eq!(topology.molecule(1).unwrap().atom_indices(), [atom(1)]);
}

#[test]
fn editors_keep_surviving_atoms_in_source_order_and_append_new_atoms() {
    let (structure, [carbon, water_oxygen, oxygen]) = interleaved();
    // An unchanged edit keeps the layout, so the positions still apply.
    let (unchanged, map) = structure.topology().edit().finish().unwrap();
    assert!(map.is_identity());
    assert!(unchanged.shares_layout(structure.topology()));
    let unchanged = structure.edited(unchanged, &map, &[]).unwrap();
    assert_eq!(xs(&unchanged), [0.0, 1.0, 2.0]);

    let mut editor = structure.topology().edit();
    // Merging the water into methanol keeps every atom in place.
    editor
        .add_bond(oxygen, water_oxygen, BondOrder::Single)
        .unwrap();
    let added = editor
        .add_atom(Atom::new(Element::from_symbol("N").unwrap()))
        .unwrap();
    editor.add_bond(carbon, added, BondOrder::Single).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let merged = structure
        .edited(
            topology,
            &map,
            &[(Point3::new(3.0, 0.0, 0.0)).scaled(Length::from_angstrom(1.0).as_nm())],
        )
        .unwrap();
    assert_eq!(merged.topology().molecule_count(), 1);
    assert_eq!(xs(&merged), [0.0, 1.0, 2.0, 3.0]);
    for (dense, handle) in [carbon, water_oxygen, oxygen, added]
        .into_iter()
        .enumerate()
    {
        assert_eq!(map.atom(handle).unwrap().index(), dense);
    }

    let mut editor = structure.topology().edit();
    editor.remove_atom(water_oxygen).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let removed = structure.edited(topology, &map, &[]).unwrap();
    assert_eq!(xs(&removed), [0.0, 2.0]);
    assert_eq!(symbols(removed.topology()), ["C", "O"]);
}

#[test]
fn appending_a_topology_keeps_its_atom_order_and_positions() {
    let (source, _) = interleaved();
    let mut editor = TopologyEditor::new();
    let appended = editor.append(source.topology()).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let mut points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
    for atom in source.topology().atom_indices() {
        let new = map.atom(appended.atom(atom).unwrap()).unwrap();
        assert_eq!(new, atom, "atom {atom}");
        points[new.index()] = source.position(atom).unwrap();
    }
    let structure = Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap();
    assert_eq!(xs(&structure), [0.0, 1.0, 2.0]);
    assert_eq!(symbols(structure.topology()), ["C", "O", "O"]);
}

#[test]
fn subsets_and_molecule_filters_keep_relative_source_order() {
    let (structure, [carbon, water_oxygen, oxygen]) = interleaved();
    let topology = structure.shared_topology();

    let selection =
        AtomSelection::from_atoms(Arc::clone(&topology), [oxygen, water_oxygen]).unwrap();
    let (_, map) = topology.subset(&selection).unwrap();
    assert_eq!(map.inverse_atoms(), [Some(atom(1)), Some(atom(2))]);
    let sliced = structure.subset(&selection).unwrap();
    assert_eq!(xs(&sliced), [1.0, 2.0]);

    let methanol_index = topology.molecule_of(carbon).unwrap().index();
    let methanol = molecule_subset(&topology, [methanol_index]).unwrap();
    assert_eq!(symbols(&methanol), ["C", "O"]);
    let water = molecule_complement(&topology, [methanol_index]).unwrap();
    assert_eq!(water.atom_count(), 1);
}
