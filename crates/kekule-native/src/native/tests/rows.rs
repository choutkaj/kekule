//! A decoded hierarchy keeps each distinct row of residue labels once, and
//! every residue and atom reads the labels it was written with.

use std::collections::HashSet;
use std::sync::Arc;

use crate::native::{self, NativeReadOptions, NativeWriteOptions};
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::topology::{Topology, TopologyEditor};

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
