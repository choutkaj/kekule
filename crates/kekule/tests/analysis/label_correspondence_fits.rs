//! Superposition through atom correspondences paired by residue labels.

use kekule::alignment::{
    fit, AlignmentOptions, AtomCorrespondence, LabelCorrespondence, LabelScheme,
};
use kekule::math::Point3;
use kekule::pdb;
use kekule::structure::{Positions, Structure};
use kekule::topology::AtomSelection;
use kekule::units::{Quantity, CANONICAL_LENGTH_UNIT};

/// One PDB coordinate record.
fn atom(serial: usize, name: &str, residue: &str, chain: char, number: i32, code: char) -> String {
    let field = if name.len() < 4 {
        format!(" {name:<3}")
    } else {
        name.to_owned()
    };
    let x = serial as f64 * 1.3;
    let y = (serial * serial % 7) as f64 * 0.9;
    let z = (serial % 3) as f64 * 1.1;
    format!(
        "ATOM  {serial:>5} {field} {residue} {chain}{number:>4}{code}   {x:8.3}{y:8.3}{z:8.3}  1.00  0.00           {}\n",
        &name[..1],
    )
}

fn read_pdb(records: &[(&str, &str, char, i32, char)]) -> Structure {
    let mut text: String = records
        .iter()
        .enumerate()
        .map(|(serial, &(name, residue, chain, number, code))| {
            atom(serial + 1, name, residue, chain, number, code)
        })
        .collect();
    text.push_str("END\n");
    pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure()
}

fn all(structure: &Structure) -> AtomSelection {
    AtomSelection::all(structure.shared_topology())
}

fn paired_indices(paired: &LabelCorrespondence) -> Vec<(usize, usize)> {
    paired
        .correspondence()
        .index_pairs()
        .iter()
        .map(|(moving, reference)| (moving.index(), reference.index()))
        .collect()
}

#[test]
fn a_label_correspondence_feeds_the_fits() {
    let moving = read_pdb(&[
        ("N", "GLY", 'A', 1, ' '),
        ("CA", "GLY", 'A', 1, ' '),
        ("C", "GLY", 'A', 1, ' '),
        ("O", "GLY", 'A', 1, ' '),
    ]);
    // The reference holds the same atoms in reverse order, turned and moved.
    let records = [
        ("O", "GLY", 'A', 1, ' '),
        ("C", "GLY", 'A', 1, ' '),
        ("CA", "GLY", 'A', 1, ' '),
        ("N", "GLY", 'A', 1, ' '),
    ];
    let reference = read_pdb(&records);
    let source = moving.positions().values().into_value();
    let turned: Vec<_> = source
        .iter()
        .rev()
        .map(|p| Point3::new(-p.y + 2., p.x - 3., p.z + 1.))
        .collect();
    let reference = Structure::new(
        reference.shared_topology(),
        Positions::new(Quantity::new(turned, CANONICAL_LENGTH_UNIT)).unwrap(),
    )
    .unwrap();
    let paired =
        AtomCorrespondence::from_labels(&all(&moving), &all(&reference), LabelScheme::Author)
            .unwrap();
    assert_eq!(paired_indices(&paired), [(0, 3), (1, 2), (2, 1), (3, 0)]);
    let result = fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &paired,
        AlignmentOptions::default(),
    )
    .unwrap();
    assert!(result.rmsd().as_angstrom() < 1e-9);
    let correspondence: AtomCorrespondence = paired.into();
    assert_eq!(correspondence.len(), 4);
}
