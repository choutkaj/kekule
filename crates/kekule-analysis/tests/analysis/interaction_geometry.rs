//! Interactions found from coordinates and their criteria.

use std::sync::Arc;

use kekule_analysis::interactions::{
    find_interactions_between, find_interactions_between_with, find_interactions_within_with,
    InteractionCriteria, InteractionFeatures, InteractionKind, InteractionSide, Interactions,
};
use kekule_core::math::Point3;
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, AtomSelection, Topology};

fn structure(smiles: &str, points: &[Point3]) -> (Arc<Topology>, Structure) {
    let topology = Arc::new(kekule_chem::smiles::read(smiles).expect("valid SMILES"));
    assert_eq!(
        topology.atom_count(),
        points.len(),
        "one point per atom of {smiles}"
    );
    let positions = Positions::from_angstrom(points.to_vec()).expect("finite");
    let structure = Structure::new(Arc::clone(&topology), positions).expect("bound");
    (topology, structure)
}

fn select(topology: &Arc<Topology>, atoms: impl IntoIterator<Item = usize>) -> AtomSelection {
    AtomSelection::from_atoms(
        Arc::clone(topology),
        atoms.into_iter().map(|atom| AtomIndex::new(atom as u32)),
    )
    .expect("valid atoms")
}

fn find_with(
    smiles: &str,
    points: &[Point3],
    first: impl IntoIterator<Item = usize>,
    second: impl IntoIterator<Item = usize>,
    criteria: &InteractionCriteria,
) -> Interactions {
    let (topology, structure) = structure(smiles, points);
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let first = select(&topology, first);
    let second = select(&topology, second);
    find_interactions_within_with(&features, &structure, &first, &second, criteria).expect("search")
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn bond_separation_within_one_molecule() {
    // Butane-1,4-diol folded so its hydroxyls are 2.8 Å apart, five bonds
    // apart through the chain. Atom order: O, C, C, C, C, O.
    let points = [
        p(0.0, 0.0, 0.0),
        p(-1.0, -1.0, 0.0),
        p(0.0, -2.4, 0.0),
        p(2.8, -2.4, 0.0),
        p(3.8, -1.0, 0.0),
        p(2.8, 0.0, 0.0),
    ];
    let bonds = |separation: usize| {
        let criteria = InteractionCriteria {
            min_bond_separation: separation,
            ..InteractionCriteria::default()
        };
        find_with("OCCCCO", &points, [0], [5], &criteria)
            .of_kind(InteractionKind::HydrogenBond)
            .count()
    };
    assert_eq!(bonds(InteractionCriteria::DEFAULT_MIN_BOND_SEPARATION), 1);
    assert_eq!(bonds(5), 1);
    assert_eq!(bonds(6), 0);
    // Across two structures, no bond joins the ends.
    let (topology, structure) = structure("OCCCCO", &points);
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let first = select(&topology, [0]);
    let second = select(&topology, [5]);
    let criteria = InteractionCriteria {
        min_bond_separation: 6,
        ..InteractionCriteria::default()
    };
    let found = find_interactions_between_with(
        &InteractionSide::new(&features, &structure, &first).unwrap(),
        &InteractionSide::new(&features, &structure, &second).unwrap(),
        &criteria,
    )
    .unwrap();
    assert_eq!(found.of_kind(InteractionKind::HydrogenBond).count(), 1);
}

#[test]
fn within_and_between_agree() {
    // Acetate and methylammonium 3.2 Å apart: one structure, or each in
    // its own.
    let acetate = [
        p(-1.5, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(0.6, 1.0, 0.0),
        p(0.6, -1.0, 0.0),
    ];
    let amine = [p(4.7, 0.0, 0.0), p(3.2, 0.5, 0.0)];
    let mut points = acetate.to_vec();
    points.extend(amine);
    let within = find_with(
        "CC(=O)[O-].C[NH3+]",
        &points,
        0..4,
        4..6,
        &InteractionCriteria::default(),
    );

    let (left, left_structure) = structure("CC(=O)[O-]", &acetate);
    let (right, right_structure) = structure("C[NH3+]", &amine);
    let (left_features, right_features) = (
        InteractionFeatures::new(Arc::clone(&left), None).unwrap(),
        InteractionFeatures::new(Arc::clone(&right), None).unwrap(),
    );
    let (left_atoms, right_atoms) = (AtomSelection::all(left), AtomSelection::all(right));
    let between = find_interactions_between(
        &InteractionSide::new(&left_features, &left_structure, &left_atoms).unwrap(),
        &InteractionSide::new(&right_features, &right_structure, &right_atoms).unwrap(),
    )
    .unwrap();
    assert!(!within.interactions().is_empty());
    assert_eq!(within.interactions().len(), between.interactions().len());
    for (a, b) in within.interactions().iter().zip(between.interactions()) {
        assert_eq!(a.kind, b.kind);
        assert_eq!(a.first.atoms, b.first.atoms);
        let shifted = b
            .second
            .atoms
            .iter()
            .map(|atom| AtomIndex::new(atom.raw() + 4))
            .collect::<Vec<_>>();
        assert_eq!(a.second.atoms, shifted);
        assert_eq!(a.distance, b.distance);
        assert_eq!(a.angles, b.angles);
    }
    assert!(!between.is_within());
}

/// The hydrophobic contacts found, as atom index pairs.
fn contacts(found: &Interactions) -> Vec<(usize, usize)> {
    found
        .of_kind(InteractionKind::HydrophobicContact)
        .map(|contact| {
            (
                contact.first.atoms[0].index(),
                contact.second.atoms[0].index(),
            )
        })
        .collect()
}

#[test]
fn hydrophobic_contacts_keep_the_closest_per_atom_and_residue() {
    // A methane carbon within 4 Å of all three propane carbons and of both
    // ethane carbons; a molecule without residues is its own residue. Atom
    // order: methane, propane, ethane.
    let points = [
        p(0.0, 0.0, 0.0),
        p(3.6, 0.0, 0.0),
        p(0.0, 3.7, 0.0),
        p(0.0, 0.0, 3.9),
        p(-3.8, 0.0, 0.0),
        p(0.0, -3.5, 0.0),
    ];
    let smiles = "C.CCC.CC";
    let criteria = InteractionCriteria::default();
    // From the methane: its closest contact with each molecule.
    let found = find_with(smiles, &points, [0], 1..6, &criteria);
    assert_eq!(contacts(&found), [(0, 1), (0, 5)]);
    // Towards the methane: each other carbon has one contact with it, and
    // the methane keeps only the closest of each molecule.
    let found = find_with(smiles, &points, 1..6, [0], &criteria);
    assert_eq!(contacts(&found), [(1, 0), (5, 0)]);
    // Across two structures, the same.
    let (topology, structure) = structure(smiles, &points);
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let (methane, rest) = (select(&topology, [0]), select(&topology, 1..6));
    let found = find_interactions_between_with(
        &InteractionSide::new(&features, &structure, &methane).unwrap(),
        &InteractionSide::new(&features, &structure, &rest).unwrap(),
        &criteria,
    )
    .unwrap();
    assert_eq!(contacts(&found), [(0, 1), (0, 5)]);
}
