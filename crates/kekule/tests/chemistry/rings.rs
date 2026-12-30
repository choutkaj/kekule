//! Ring perception limits and transactional failure.
use kekule::diagnostics::{LimitExceeded, Resource};
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::perception::rings::{self as rings_api, perceive_rings, RingPerceptionOptions};
use kekule::perception::{Perception, PerceptionErrorKind};
use kekule::topology::Topology;
use kekule::topology::TopologyEditor;
use kekule::topology::{AtomIndex, BondIndex};

fn graph(size: usize, edges: &[(usize, usize)]) -> Topology {
    let mut editor = TopologyEditor::new();
    let atoms = (0..size)
        .map(|_| {
            editor
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for &(left, right) in edges {
        editor
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .unwrap();
    }
    editor.finish().unwrap().0
}

fn ring_molecule(
    symbols: &[&str],
    orders: &[BondOrder],
) -> (Topology, Vec<AtomIndex>, Vec<BondIndex>) {
    assert_eq!(symbols.len(), orders.len());
    let mut mol = TopologyEditor::new();
    let atoms = symbols
        .iter()
        .map(|symbol| {
            mol.add_atom(Atom::new(
                Element::from_symbol(symbol).expect("test element should be available"),
            ))
            .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    let mut bonds = Vec::new();
    for index in 0..atoms.len() {
        let next = (index + 1) % atoms.len();
        bonds.push(
            mol.add_bond(atoms[index], atoms[next], orders[index])
                .expect("ring bond should be valid"),
        );
    }
    (mol.finish().expect("ring molecule").0, atoms, bonds)
}

#[test]
fn fallback_work_limit_preserves_installed_perception() {
    let edges = (0..5)
        .flat_map(|left| (left + 1..5).map(move |right| (left, right)))
        .collect::<Vec<_>>();
    let molecule = graph(5, &edges);
    let mut perception = Perception::empty(&molecule);
    perceive_rings(
        &molecule,
        &mut perception,
        RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let before = perception.clone();
    let options = RingPerceptionOptions {
        max_total_work: 20,
        ..RingPerceptionOptions::default()
    };
    assert!(matches!(
        perceive_rings(&molecule, &mut perception, options).map_err(|error| error.kind()),
        Err(PerceptionErrorKind::LimitExceeded(limit)) if limit.resource() == Resource::Work
    ));
    assert_eq!(perception, before);
}

#[test]
fn cycle_size_limit_returns_structured_error() {
    let (mol, _, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
        &[BondOrder::Single; 10],
    );
    let error = rings_api::perceive_rings(
        &mol,
        &mut Perception::empty(&mol),
        RingPerceptionOptions {
            max_cycle_size: 5,
            ..RingPerceptionOptions::default()
        },
    )
    .expect_err("large cycle should hit cycle-size limit");
    assert!(matches!(
        error.kind(),
        PerceptionErrorKind::LimitExceeded(limit)
            if limit == LimitExceeded::new(Resource::RingSize, 5, 10)
    ));
}
