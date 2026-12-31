//! SMILES record parsing: fields, byte spans, components and ring labels.

use kekule::diagnostics::FormatError;
use kekule::smiles;
use kekule::topology::AtomIndex;

fn byte_offset(error: &FormatError) -> usize {
    error
        .location()
        .and_then(|location| location.column())
        .expect("SMILES failures carry a byte column")
        - 1
}

#[test]
fn smiles_record_preserves_name_extension_and_original_byte_spans() {
    let source = " \t[Na+].[Cl-]\t|$ion&#124;label;$,unknown:0|  sůl | sample\t ";
    let extension = "|$ion&#124;label;$,unknown:0|";
    let extension_start = source.find(extension).unwrap();
    let error = smiles::read(source, &Default::default()).unwrap_err();
    assert_eq!(byte_offset(&error), extension_start + 1);
    assert!(error.message().contains("CXSMILES"));

    let lenient = smiles::SmilesReadOptions {
        lenient: true,
        ..Default::default()
    };
    let read = smiles::read(source, &lenient).unwrap();
    assert_eq!(read, smiles::read(source, &lenient).unwrap());
    assert_eq!(read.name.as_deref(), Some("sůl | sample"));
    assert_eq!(read.cx_extension.as_deref(), Some(extension));
    assert_eq!(
        read.omitted_cx_fields
            .iter()
            .map(|span| &source[span.clone()])
            .collect::<Vec<_>>(),
        ["$ion&#124;label;$", "unknown:0"]
    );
    let topology = &read.topology;
    assert_eq!(topology.molecule_count(), 2);
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
    // The base SMILES `[Na+].[Cl-]` spans bytes 2..13.
    assert_eq!(read.atom_spans, [2..7, 8..13]);
    for (index, span) in read.atom_spans.iter().enumerate() {
        assert_eq!(&source[span.clone()], ["[Na+]", "[Cl-]"][index]);
    }
}

#[test]
fn smiles_document_keeps_dot_separated_components_before_interpretation() {
    let input = "[Na+].[Cl-]";
    let interpretation = smiles::read(input, &Default::default()).expect("document reads");
    let topology = &interpretation.topology;
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.bond_count(), 0);
    assert_eq!(topology.molecule_count(), 2);
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
    assert_eq!(interpretation.atom_spans.len(), 2);
    assert!(interpretation.bond_offsets.is_empty());
}

#[test]
fn smiles_percent_ring_labels_consume_exactly_two_digits() {
    // `%123` is label 12 then label 3: atom 0 closes rings to atoms 5 and 8.
    let source = "C%123CCCCC%12CCC3";
    let molecule = smiles::read(source, &Default::default()).unwrap().topology;
    assert_eq!(molecule.atom_count(), 9);
    assert_eq!(molecule.bond_count(), 10);
    let atom = AtomIndex::new;
    assert!(molecule.bond_between(atom(0), atom(5)).is_some());
    assert!(molecule.bond_between(atom(0), atom(8)).is_some());
}

#[test]
fn dot_smiles_interprets_as_connected_molecules() {
    let interpretation = smiles::read("CC(=O)[O-].[Na+]", &Default::default()).expect("read salt");
    let topology = &interpretation.topology;
    assert_eq!(topology.molecule_count(), 2);
    let atoms = topology
        .molecules()
        .map(|molecule| molecule.atoms().to_vec())
        .collect::<Vec<_>>();
    assert_eq!(
        atoms,
        [
            (0..4).map(AtomIndex::new).collect::<Vec<_>>(),
            vec![AtomIndex::new(4)],
        ]
    );
    let spans = &interpretation.atom_spans;
    assert_eq!(spans[0], 0..1);
    assert_eq!(spans[4], 11..16);
}

#[test]
fn atom_mappings_retain_document_offsets() {
    let interpretation = smiles::read("C.[Na+]", &Default::default()).expect("read components");
    assert_eq!(interpretation.topology.atom_count(), 2);
    assert_eq!(interpretation.atom_spans[1], 2..7);
}

#[test]
fn dot_smiles_reads_as_one_topology() {
    let topology = smiles::read("C.O", &Default::default())
        .expect("read components")
        .topology;
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.molecule_count(), 2);
}
