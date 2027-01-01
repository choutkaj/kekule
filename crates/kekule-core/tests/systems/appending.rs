use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};

/// A chain of carbons ending in `last`.
fn chain(length: usize, last: Element) -> Topology {
    let mut editor = TopologyEditor::new();
    let mut previous = None;
    for position in 0..length {
        let element = if position + 1 == length {
            last
        } else {
            Element::C
        };
        let atom = editor.add_atom(Atom::new(element)).unwrap();
        if let Some(previous) = previous {
            editor.add_bond(previous, atom, BondOrder::Single).unwrap();
        }
        previous = Some(atom);
    }
    editor.finish().unwrap().0
}

#[test]
fn topologies_append_one_or_many_in_one_call() {
    let ethanol = chain(3, Element::O);
    let water = chain(1, Element::O);
    let (complex, maps) = ethanol.appended(&water).unwrap();
    assert_eq!(complex.atom_count(), 4);
    assert_eq!(complex.bond_count(), 2);
    assert_eq!(maps.len(), 1);
    assert_eq!(maps[0].atom(AtomIndex::new(0)), Some(AtomIndex::new(3)));
    // The same as an editor's append.
    let mut editor = ethanol.edit();
    editor.append(&water).unwrap();
    assert_eq!(complex, editor.finish().unwrap().0);
    // A list appends in order, and a list of references works too.
    let (solvated, maps) = ethanol.appended([&water, &ethanol]).unwrap();
    assert_eq!(solvated.atom_count(), 7);
    assert_eq!(maps[1].atom(AtomIndex::new(0)), Some(AtomIndex::new(4)));
    let parts = vec![water.clone(), water.clone()];
    let (wet, maps) = ethanol.appended(&parts).unwrap();
    assert_eq!((wet.atom_count(), maps.len()), (5, 2));
    assert_eq!(wet.molecules().count(), 3);
    // An empty list leaves the topology as it was.
    let (same, maps) = ethanol.appended(Vec::<&Topology>::new()).unwrap();
    assert_eq!((same, maps.len()), (ethanol, 0));
}

#[test]
fn structures_append_one_or_many_in_one_call() {
    let at = |x: f64| Positions::from_angstrom(vec![Point3::new(x, 0.0, 0.0)]).unwrap();
    let first = Structure::new(chain(1, Element::O), at(0.0)).unwrap();
    let second = Structure::new(chain(1, Element::O), at(3.0)).unwrap();
    let (pair, maps) = first.appended(&second).unwrap();
    assert_eq!(pair.atom_count(), 2);
    let atom = maps[0].atom(AtomIndex::new(0)).unwrap();
    assert_eq!(pair.position(atom), second.position(AtomIndex::new(0)));
    let (triple, maps) = first.appended([&second, &first]).unwrap();
    assert_eq!((triple.atom_count(), maps.len()), (3, 2));
    let views = [second.as_structure_view()];
    assert_eq!(first.appended(views.iter()).unwrap().0, pair);
    assert_eq!(first.appended(second.as_structure_view()).unwrap().0, pair);
}
