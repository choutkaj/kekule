//! Inverting a stereocenter or a double bond by moving its smaller side.

use kekule::diagnostics::AnalysisErrorKind;
use kekule::molecule::BondOrder;
use kekule::perception::Perception;
use kekule::stereo::cip::assign_cip_descriptors;
use kekule::stereo::StereoDescriptor;
use kekule::structure::Structure;
use kekule::topology::{AtomIndex, Topology};

use crate::placement::coordinate_disagreements;
use crate::settling::Draft;

/// A molfile of `atoms` (symbol and x, y, z in Å) and single or double
/// `bonds` between 1-based atom numbers, read as a placement draft.
fn read(atoms: &[(&str, [f64; 3])], bonds: &[(usize, usize, u8)]) -> Draft {
    let mut text = format!(
        "test\n  kekule  01012600003D\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
        atoms.len(),
        bonds.len()
    );
    for (symbol, [x, y, z]) in atoms {
        text.push_str(&format!(
            "{x:10.4}{y:10.4}{z:10.4} {symbol:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n"
        ));
    }
    for (a, b, order) in bonds {
        text.push_str(&format!("{a:3}{b:3}{order:3}  0\n"));
    }
    text.push_str("M  END\n$$$$\n");
    let structure = kekule::sdf::parse_str(&text, Default::default())
        .unwrap()
        .records()[0]
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    Draft::of(&structure)
}

/// The one molecule of `structure` and its perception.
fn molecule(structure: &Structure) -> (Topology, Perception) {
    assert_eq!(structure.topology().molecule_count(), 1);
    let molecule = structure.topology().clone();
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

/// The CIP descriptor of the one stereo element of `structure`.
fn descriptor(structure: &Structure) -> StereoDescriptor {
    let (molecule, mut perception) = molecule(structure);
    let report = assign_cip_descriptors(&molecule, &mut perception, Default::default()).unwrap();
    assert_eq!(report.assigned.len(), 1);
    report.assigned[0].descriptor
}

fn atom(editor: &Draft, index: usize) -> AtomIndex {
    editor.topology().atom_ids().nth(index).unwrap()
}

/// Bromochloro(methoxy)methane with its hydrogen, a stereocenter in 3D, its
/// branches of different sizes.
fn center() -> Draft {
    read(
        &[
            ("C", [0.0, 0.0, 0.0]),
            ("H", [0.0, 0.0, 1.09]),
            ("O", [1.34, 0.0, -0.47]),
            ("Cl", [-0.84, 1.46, -0.6]),
            ("Br", [-0.92, -1.6, -0.65]),
            ("C", [2.1, 0.0, 0.7]),
        ],
        &[(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1), (3, 6, 1)],
    )
}

#[test]
fn inverting_a_center_swaps_its_two_smallest_branches() {
    let editor = center();
    let before = editor.clone().finish();
    let original = descriptor(&before);
    assert_eq!(molecule(&before).0.stereo_elements().count(), 1);

    let mut inverted = editor.clone();
    let center = atom(&inverted, 0);
    let moved = inverted.placement().invert_stereocenter(center).unwrap();
    // The hydrogen and the chlorine are the two one-atom branches, the
    // earlier first; the methoxy and the bromine stay.
    assert_eq!(moved, [atom(&inverted, 1), atom(&inverted, 3)]);
    let after = inverted.finish();
    assert_eq!(descriptor(&after), original.opposite());
    // The stored configuration follows the coordinates.
    assert_eq!(coordinate_disagreements(&after), 0);
    // Bond lengths stay.
    for index in [1, 3] {
        let length = |structure: &Structure| {
            let positions = structure.positions().values();
            (positions[index] - positions[0]).norm()
        };
        assert!((length(&after) - length(&before)).abs() < 1e-9);
    }

    // Inverting twice restores the configuration.
    let mut twice = editor.clone();
    twice.placement().invert_stereocenter(center).unwrap();
    twice.placement().invert_stereocenter(center).unwrap();
    assert_eq!(descriptor(&twice.finish()), original);
}

/// Pent-2-ene in the plane, trans, with an ethyl at one end.
fn alkene(ring: bool) -> Draft {
    let mut atoms = vec![
        ("C", [-0.75, 1.25, 0.0]),
        ("C", [0.0, 0.0, 0.0]),
        ("C", [1.34, 0.0, 0.0]),
        ("C", [2.09, -1.25, 0.0]),
        ("C", [3.6, -1.25, 0.0]),
    ];
    let mut bonds = vec![(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 1)];
    if ring {
        atoms.push(("C", [1.5, 2.0, 0.0]));
        bonds.extend([(1, 6, 1), (5, 6, 1)]);
    }
    read(&atoms, &bonds)
}

#[test]
fn flipping_a_double_bond_turns_its_smaller_side() {
    let editor = alkene(false);
    let before = editor.clone().finish();
    let original = descriptor(&before);
    assert_eq!(original, StereoDescriptor::E);

    let mut flipped = editor.clone();
    let bond = flipped
        .topology()
        .bond_between(atom(&flipped, 1), atom(&flipped, 2))
        .unwrap();
    // The methyl side is the smaller.
    assert_eq!(
        flipped.placement().flip_double_bond(bond).unwrap(),
        [atom(&flipped, 0)]
    );
    let after = flipped.finish();
    assert_eq!(descriptor(&after), StereoDescriptor::Z);
    assert_eq!(coordinate_disagreements(&after), 0);
}

#[test]
fn inversions_refuse_rings_and_other_bonds() {
    let mut editor = alkene(true);
    let unchanged = editor.positions.clone();
    let ring_bond = editor
        .topology()
        .bond_between(atom(&editor, 1), atom(&editor, 2))
        .unwrap();
    let ring_bond_error = editor.placement().flip_double_bond(ring_bond).unwrap_err();
    assert!(matches!(
        ring_bond_error.kind(),
        AnalysisErrorKind::RingBond { bond } if *bond == ring_bond
    ));
    let single = editor
        .topology()
        .bond_between(atom(&editor, 0), atom(&editor, 1))
        .unwrap();
    assert!(matches!(
        editor
            .placement()
            .flip_double_bond(single)
            .unwrap_err()
            .kind(),
        AnalysisErrorKind::NotDoubleBond {
            order: BondOrder::Single,
            ..
        }
    ));
    // A ring atom with one implicit hydrogen has no two branches outside
    // the ring.
    let ring_atom = atom(&editor, 0);
    assert!(matches!(
        editor.placement().invert_stereocenter(ring_atom).unwrap_err().kind(),
        AnalysisErrorKind::NoMovableBranches { atom } if *atom == ring_atom
    ));
    assert_eq!(editor.positions, unchanged);
    assert_eq!(
        ring_bond_error.to_string(),
        format!("Cannot flip {ring_bond}. It is in a ring.")
    );
}
