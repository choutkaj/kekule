//! The private copy that NAGL charges and `kekule-openff` parameterizes:
//! RDKit-compatible nitrogen and phosphorus cleanup, without changing the
//! input or its atom IDs.

use kekule::molecule::Molecule;
use kekule::smiles::{self, SmilesWriteOptions};
use kekule_nagl::{prepare_molecule, NaglErrorKind};

fn molecule(text: &str) -> Molecule {
    smiles::to_molecules(text).unwrap().remove(0)
}

// Expected graphs are RDKit's sanitized forms, which upstream identifies.
// Canonical SMILES without atom maps compare the graphs.
fn same_graph(prepared: &Molecule, expected: &str) -> bool {
    let canonical = |molecule: &Molecule| {
        let mut editor = molecule.to_editor();
        for id in molecule.atom_ids() {
            editor.atom_mut(id).unwrap().set_atom_map(None);
        }
        let mut unmapped = editor.finish().unwrap();
        unmapped.perceive().unwrap();
        smiles::write(&unmapped, SmilesWriteOptions::canonical()).unwrap()
    };
    canonical(prepared) == canonical(&molecule(expected))
}

#[test]
fn neutral_valence_five_nitrogen_matches_charge_separated_input() {
    for (s, expected) in [
        ("[H:4][N:2](=[O:1])=[O:3]", "[H][N+](=O)[O-]"),
        ("[H:4][N:2](#[N:3])[F:1]", "[H][N+](=[N-])F"),
    ] {
        let input = molecule(s);
        let prepared = prepare_molecule(&input).unwrap();
        assert!(same_graph(&prepared, expected), "{s}");
        assert!(input.atoms().all(|(_, a)| a.formal_charge() == 0));
    }
}

#[test]
fn ash_phosphorus_entry_matches_rdkit_without_mutating_input() {
    let input = molecule("[H:5][N:3]=[P:2](=[O:1])[H:4]");
    let normalized = prepare_molecule(&input).unwrap();
    assert!(same_graph(&normalized, "[H]N=[P+]([H])[O-]"));
    assert!(input.atoms().all(|(_, a)| a.formal_charge() == 0));
    assert_eq!(
        input.atom_ids().collect::<Vec<_>>(),
        normalized.atom_ids().collect::<Vec<_>>()
    );
    assert_eq!(input.formal_charge(), normalized.formal_charge());
}

#[test]
fn implicit_hydrogens_and_radicals_name_their_atoms() {
    // C0 O1 C2: both carbons have implicit hydrogens.
    let error = prepare_molecule(&molecule("COC")).unwrap_err();
    assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms().len(), 2);
    assert_eq!(
        error.to_string(),
        "Atoms 0 and 2 have implicit hydrogens. Add them as explicit atoms."
    );
    let error = prepare_molecule(&molecule("[H][C]([H])[H]")).unwrap_err();
    assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
    assert_eq!(
        error.to_string(),
        "Atom 1 is a radical. Radicals are not supported."
    );
}
