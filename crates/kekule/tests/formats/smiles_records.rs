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
    let document = smiles::parse_str(source, Default::default()).unwrap();
    assert_eq!(document.source(), source);
    assert_eq!(document.base_smiles(), "[Na+].[Cl-]");
    assert_eq!(document.base_smiles_span(), 2..13);
    assert_eq!(
        document.cx_extension(),
        Some("|$ion&#124;label;$,unknown:0|")
    );
    assert_eq!(document.name(), Some("sůl | sample"));
    assert_eq!(&source[document.name_span().unwrap()], "sůl | sample");
    assert_eq!(
        &source[document.cx_extension_span().unwrap()],
        document.cx_extension().unwrap()
    );
    let error = document.interpret(Default::default()).unwrap_err();
    assert_eq!(
        byte_offset(&error),
        document.cx_extension_span().unwrap().start + 1
    );
    assert!(error.message().contains("CXSMILES"));
    assert!(document
        .interpret(Default::default())
        .map(|interpretation| interpretation.into_topology())
        .is_err());

    let projected = document.interpret_base().unwrap();
    assert_eq!(projected, document.interpret_base().unwrap());
    assert_eq!(projected.name(), document.name());
    assert_eq!(projected.cx_extension(), document.cx_extension());
    assert_eq!(
        projected.omitted_cx_extension_span(),
        document.cx_extension_span()
    );
    let topology = projected.topology();
    assert_eq!(topology.molecule_count(), 2);
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
    let mappings = projected.report().atom_mappings();
    assert_eq!(mappings.len(), 2);
    for (index, mapping) in mappings.iter().enumerate() {
        assert_eq!(mapping.atom(), AtomIndex::new(index as u32));
        assert_eq!(&source[mapping.source_span()], ["[Na+]", "[Cl-]"][index]);
    }
    assert!(topology.perception().valence().is_none());
}

#[test]
fn smiles_document_keeps_dot_separated_components_before_interpretation() {
    let input = "[Na+].[Cl-]";
    let document = smiles::parse_str(input, Default::default()).expect("document parses");
    assert_eq!(document.source(), input);
    let interpretation = document
        .interpret(Default::default())
        .expect("document interprets");
    let topology = interpretation.topology();
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.bond_count(), 0);
    assert_eq!(topology.molecule_count(), 2);
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
    assert!(topology.perception().valence().is_none());
    assert_eq!(interpretation.report().atom_mappings().len(), 2);
    assert!(interpretation.report().bond_mappings().is_empty());
}

#[test]
fn smiles_percent_ring_labels_consume_exactly_two_digits() {
    // `%123` is label 12 then label 3: atom 0 closes rings to atoms 5 and 8.
    let source = "C%123CCCCC%12CCC3";
    let document = smiles::parse_str(source, Default::default()).unwrap();
    let molecule = document
        .interpret(Default::default())
        .unwrap()
        .into_topology();
    assert_eq!(molecule.atom_count(), 9);
    assert_eq!(molecule.bond_count(), 10);
    let atom = AtomIndex::new;
    assert!(molecule.bond_between(atom(0), atom(5)).is_some());
    assert!(molecule.bond_between(atom(0), atom(8)).is_some());
}

#[test]
fn dot_smiles_interprets_as_connected_molecules() {
    let document = smiles::parse_str("CC(=O)[O-].[Na+]", Default::default()).expect("valid salt");
    let interpretation = document
        .interpret(Default::default())
        .expect("interpret salt");
    let topology = interpretation.topology();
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
    let mappings = interpretation.report().atom_mappings();
    assert_eq!(mappings[0].source_span(), 0..1);
    assert_eq!(mappings[4].source_span(), 11..16);
}

#[test]
fn atom_mappings_retain_document_offsets() {
    let document = smiles::parse_str("C.[Na+]", Default::default()).expect("valid components");
    let interpretation = document
        .interpret(Default::default())
        .expect("interpret components");
    let mapping = &interpretation.report().atom_mappings()[1];
    assert_eq!(mapping.atom(), AtomIndex::new(1));
    assert_eq!(mapping.source_span(), 2..7);
}

#[test]
fn dot_smiles_reads_as_one_topology() {
    let document = smiles::parse_str("C.O", Default::default()).expect("valid components");
    let topology = document
        .interpret(Default::default())
        .expect("interpret components")
        .into_topology();
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.molecule_count(), 2);
}
