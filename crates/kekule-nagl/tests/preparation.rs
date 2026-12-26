//! The private copy that NAGL charges and `kekule-openff` parameterizes:
//! RDKit-compatible nitrogen and phosphorus cleanup, without changing the
//! input or its atom IDs.

use kekule::molecule::{AtomId, BondOrder, Molecule};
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
        smiles::write(&unmapped, SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .unwrap()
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

#[test]
fn a_nitrogen_that_rdkit_separates_twice_is_refused() {
    // RDKit makes O=N#N [O-][N+]=[N-], which has a net charge.
    let error = prepare_molecule(&molecule("O=N#N")).unwrap_err();
    assert_eq!(error.kind(), NaglErrorKind::Chemistry);
    assert_eq!(
        error.to_string(),
        "Normalizing the valences changed the molecule's total charge."
    );
}

#[test]
fn a_nitrogen_counts_its_bonds_and_hydrogens_as_rdkit_does() {
    // The fixed hydrogen makes nitrogen 0 five-valent, so the molecule is
    // perceived and that hydrogen is named.
    let error = prepare_molecule(&molecule("[NH](=O)=O")).unwrap_err();
    assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
    assert_eq!(
        error.to_string(),
        "Atom 0 has implicit hydrogens. Add them as explicit atoms."
    );
    // H0 C1 H2 H3 N4 O5 O6 Fe7: a donated pair and a zero-order bond are no
    // valence of the nitrogen.
    let nitro = molecule("[H]C([H])([H])N(=O)(=O)[Fe]");
    for order in [BondOrder::Dative, BondOrder::Zero] {
        let mut editor = nitro.to_editor();
        let bond = nitro
            .bond_between(AtomId::new(4), AtomId::new(7))
            .expect("bonded");
        editor.bond_mut(bond).unwrap().set_order(order);
        let prepared = prepare_molecule(&editor.finish().unwrap()).unwrap();
        let charges: Vec<_> = prepared.atoms().map(|(_, a)| a.formal_charge()).collect();
        assert_eq!(charges, [0, 0, 0, 0, 1, -1, 0, 0], "{order:?}");
    }
}

#[test]
fn unpaired_electrons_of_bare_metal_ions_are_no_radical() {
    for text in ["[Cu+2]", "[Mn+2]", "[Fe+3]", "[Zn+2]"] {
        let ion = molecule(text);
        assert_eq!(prepare_molecule(&ion).unwrap().atom_count(), 1, "{text}");
    }
    // Those of a bare atom of another element are.
    let error = prepare_molecule(&molecule("[Cl]")).unwrap_err();
    assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
}
