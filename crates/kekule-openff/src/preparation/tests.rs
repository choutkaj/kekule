// Expected graphs are RDKit's sanitized forms, which upstream identifies.
// The same tests run on the copy of this preparation in `kekule-nagl`, which
// compares graphs with its lookup matcher; here canonical SMILES without
// atom maps compare them.
fn same_graph(prepared: &kekule::molecule::Molecule, expected: &str) -> bool {
    use kekule::smiles::{self, SmilesWriteOptions};
    let canonical = |molecule: &kekule::molecule::Molecule| {
        let mut editor = molecule.to_editor();
        for id in molecule.atom_ids() {
            editor.atom_mut(id).unwrap().set_atom_map(None);
        }
        let mut unmapped = editor.finish().unwrap();
        unmapped.perceive().unwrap();
        smiles::write(&unmapped, SmilesWriteOptions::canonical()).unwrap()
    };
    let expected = smiles::to_molecules(expected).unwrap().remove(0);
    canonical(prepared) == canonical(&expected)
}

#[test]
fn neutral_valence_five_nitrogen_matches_charge_separated_input() {
    for (s, expected) in [
        ("[H:4][N:2](=[O:1])=[O:3]", "[H][N+](=O)[O-]"),
        ("[H:4][N:2](#[N:3])[F:1]", "[H][N+](=[N-])F"),
    ] {
        let input = kekule::smiles::to_molecules(s).unwrap().remove(0);
        let prepared = crate::explicit(&input).unwrap();
        assert!(same_graph(&prepared, expected), "{s}");
        assert!(input.atoms().all(|(_, a)| a.formal_charge() == 0));
    }
}
#[test]
fn ash_phosphorus_entry_matches_rdkit_without_mutating_input() {
    let input = kekule::smiles::to_molecules("[H:5][N:3]=[P:2](=[O:1])[H:4]")
        .unwrap()
        .remove(0);
    let normalized = crate::explicit(&input).unwrap();
    assert!(same_graph(&normalized, "[H]N=[P+]([H])[O-]"));
    assert!(input.atoms().all(|(_, a)| a.formal_charge() == 0));
    assert_eq!(
        input.atom_ids().collect::<Vec<_>>(),
        normalized.atom_ids().collect::<Vec<_>>()
    );
    assert_eq!(input.formal_charge(), normalized.formal_charge());
}
