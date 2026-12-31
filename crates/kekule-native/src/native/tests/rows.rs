//! A decoded hierarchy keeps each distinct row of residue labels once, and
//! every residue and atom reads the labels it was written with. No
//! truncation or corruption of a stored hierarchy panics.

use std::collections::HashSet;
use std::sync::Arc;

use super::provenance::{read, resealed};
use kekule_core::diagnostics::Format;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use crate::native::{self, NativeReadOptions, NativeWriteOptions};
use kekule_core::properties::{PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, ResidueIndex, Topology, TopologyEditor};

/// `count` waters in two chains whose residues and atoms repeat labels, with
/// absent, empty and non-ASCII strings side by side.
fn waters(count: usize) -> Topology {
    let mut editor = TopologyEditor::new();
    let chains = [
        editor.add_chain("A", Some("A".into())).unwrap(),
        editor.add_chain("B", None).unwrap(),
    ];
    for index in 0..count {
        let oxygen = editor.add_atom(Atom::new(Element::O)).unwrap();
        let hydrogens = [0, 1].map(|_| editor.add_atom(Atom::new(Element::H)).unwrap());
        for hydrogen in hydrogens {
            editor
                .add_bond(oxygen, hydrogen, BondOrder::Single)
                .unwrap();
        }
        let residue = editor
            .add_residue(
                chains[index % 2],
                "HOH",
                (index % 4 < 2).then_some(1),
                Some((index % 4).to_string()),
                (index % 3 == 0).then(|| "Å".to_owned()),
            )
            .unwrap();
        let labels = [Some("Oα"), Some(""), None];
        for (atom, label) in [oxygen, hydrogens[0], hydrogens[1]].into_iter().zip(labels) {
            editor.set_atom_residue(atom, Some(residue)).unwrap();
            editor.set_label_atom_name(atom, label).unwrap();
            editor
                .set_author_atom_name(atom, (index % 5 == 0).then_some("ö"))
                .unwrap();
        }
    }
    editor.finish().unwrap().0
}

#[test]
fn decoded_residues_share_rows_of_equal_labels() {
    let source = waters(12);
    let bytes = native::write(&source, NativeWriteOptions::default())
        .unwrap()
        .0;
    let decoded = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_topology()
        .unwrap();
    assert!(
        native::write(&decoded, NativeWriteOptions::default())
            .unwrap()
            .0
            == bytes,
        "re-encoding the decoded topology changed its bytes"
    );
    assert_eq!(decoded, source);
    assert_eq!(decoded.residue_count(), source.residue_count());
    for (decoded, written) in decoded.residues().zip(source.residues()) {
        assert_eq!(decoded.labels(), written.labels(), "{written:?}");
        assert_eq!(decoded.chain().index(), written.chain().index());
        assert_eq!(decoded.atoms(), written.atoms());
    }
    for atom in source.atom_ids() {
        assert_eq!(decoded.label_atom_name(atom), source.label_atom_name(atom));
        assert_eq!(
            decoded.author_atom_name(atom),
            source.author_atom_name(atom)
        );
    }
    let distinct = source
        .residues()
        .map(|residue| format!("{:?}", residue.labels()))
        .collect::<HashSet<_>>();
    let rows = decoded
        .residues()
        .map(|residue| Arc::as_ptr(&residue.labels().name).cast::<u8>() as usize)
        .collect::<HashSet<_>>();
    assert_eq!(rows.len(), distinct.len());
    assert!(distinct.len() < source.residue_count());
}

/// Four [`waters`] with integer and real values on some residues and atoms,
/// in a structure with occupancies on some atoms.
fn waters_structure() -> Structure {
    let mut topology = waters(4);
    let mut properties = topology.properties_mut();
    properties
        .residues_mut()
        .set_value(
            PropertyKey::new("count").unwrap(),
            ResidueIndex::new(1),
            Some(PropertyValue::Int(-3)),
        )
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            PropertyKey::new("charge").unwrap(),
            AtomIndex::new(4),
            Some(PropertyValue::Real {
                value: 0.5,
                unit: PropertyUnit::Dimensionless,
            }),
        )
        .unwrap();
    let atoms = topology.atom_count();
    let points = (0..atoms)
        .map(|index| Point3::new(index as f64 * 0.1, 0.0, 0.0))
        .collect::<Vec<_>>();
    let positions = Positions::from_nm(points).unwrap();
    let mut structure = Structure::new(topology, positions).unwrap();
    structure
        .geometry_mut()
        .set_occupancies(Some(
            (0..atoms)
                .map(|index| (index % 2 == 0).then_some(0.5))
                .collect(),
        ))
        .unwrap();
    structure
}

#[test]
fn every_truncation_and_resealed_corruption_of_a_hierarchy_fails_cleanly() {
    let bytes = native::write(&waters_structure(), NativeWriteOptions::default())
        .unwrap()
        .0;
    for len in 0..bytes.len() {
        let error = read(&bytes[..len]).unwrap_err();
        assert_eq!(error.format(), Format::Native);
    }
    // With the checksum resealed, corrupt lengths, keys, and labels reach the
    // column readers and the editor; any result but a panic is clean.
    for index in 0..bytes.len() {
        for flip in [0x01, 0x80, 0xFF] {
            let mut corrupted = bytes.clone();
            corrupted[index] ^= flip;
            assert!(
                read(&corrupted).is_err(),
                "corrupting byte {index} with {flip:#04x} went unnoticed"
            );
            let _ = read(&resealed(corrupted));
        }
    }
}
