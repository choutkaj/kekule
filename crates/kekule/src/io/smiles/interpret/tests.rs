use super::super::parse::parse_smiles_document;
use super::*;

#[test]
fn dot_smiles_interprets_as_connected_molecules() {
    let document =
        parse_smiles_document("CC(=O)[O-].[Na+]", Default::default()).expect("valid salt");
    let interpretation = interpret_smiles_document(&document, SmilesInterpretOptions::default())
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
            (0..4).map(AtomIndex::from_index).collect::<Vec<_>>(),
            vec![AtomIndex::from_index(4)],
        ]
    );
    let mappings = interpretation.report().atom_mappings();
    assert_eq!(mappings[0].source_span(), 0..1);
    assert_eq!(mappings[4].source_span(), 11..16);
}

#[test]
fn atom_mappings_retain_document_offsets() {
    let document = parse_smiles_document("C.[Na+]", Default::default()).expect("valid components");
    let interpretation = interpret_smiles_document(&document, SmilesInterpretOptions::default())
        .expect("interpret components");
    let mapping = &interpretation.report().atom_mappings()[1];
    assert_eq!(mapping.atom(), AtomIndex::from_index(1));
    assert_eq!(mapping.source_span(), 2..7);
}

#[test]
fn dot_smiles_reads_as_one_topology() {
    let document = parse_smiles_document("C.O", Default::default()).expect("valid components");
    let topology = interpret_smiles_document(&document, SmilesInterpretOptions::default())
        .expect("interpret components")
        .into_topology();
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.molecule_count(), 2);
}
