//! Atoms and bonds the aromaticity models mark.

use kekule_chem::perception::Perception;

#[test]
fn charge_adjusted_candidate_valence_does_not_change_carbocation_electron_count() {
    for smiles in ["C1=C[C+]=CC(=C1)N", "C1=C[C+]=CC(=C1)C=O"] {
        let molecule = crate::support::read_smiles(smiles).expect("carbocation parses");
        let perception = Perception::perceive(&molecule).expect("carbocation perceives");
        assert!(
            molecule.atom_indices().all(|atom_id| {
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id))
                    == Some(false)
            }),
            "{smiles}"
        );
    }
}

#[test]
fn rdkit_candidate_elements_include_light_main_group_and_heavy_chalcogens() {
    // Full atom/bond masks checked against RDKit 2026.03.3 MolFromSmiles.
    for (source, aromatic) in [
        ("[Be-]1=CC=CC=C1", true),
        ("[Mg-]1=CC=CC=C1", true),
        ("[Al]1=CC=CC=C1", true),
        ("[SiH]1=CC=CC=C1", true),
        ("[SiH-]1C=CC=C1", true),
        ("[PH]1C=CC=C1", true),
        ("[Se]1C=CC=C1", true),
        ("[Te]1C=CC=C1", true),
        ("[GeH]1=CC=CC=C1", false),
        ("[AsH]1C=CC=C1", false),
    ] {
        let molecule = crate::support::read_smiles(source).expect(source);
        let perception = Perception::perceive(&molecule).expect(source);
        assert!(
            molecule.atom_indices().all(|atom| {
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
                    == Some(aromatic)
            }),
            "atom mask for {source}"
        );
        assert!(
            molecule.bond_indices().all(|bond| {
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
                    == Some(aromatic)
            }),
            "bond mask for {source}"
        );
    }
}

#[test]
fn exocyclic_electron_withdrawal_uses_all_neighbor_elements() {
    // Exocyclic halogens and transition metals participate in RDKit's
    // outer-electron electronegativity comparison despite not being ring
    // candidates. An equally or less electronegative neighbor does not
    // remove the carbon's electron.
    for (source, aromatic) in [
        ("C1(=[Cl+])C=CC=CC=C1", true),
        ("C1(=[I+])C=CC=CC=C1", true),
        ("C1(=[Fe])C=CC=CC=C1", true),
        ("C1(=[Se])C=CC=CC=C1", true),
        ("C1(=O)C=CC=CC=C1", true),
        ("C1(=C)C=CC=CC=C1", false),
        ("C1(=[SiH2])C=CC=CC=C1", false),
    ] {
        let molecule = crate::support::read_smiles(source).expect(source);
        let perception = Perception::perceive(&molecule).expect(source);
        for atom in molecule.atom_indices() {
            assert_eq!(
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
                Some(aromatic && atom.index() != 1),
                "{source}: {atom}"
            );
        }
        for (bond_id, bond) in molecule.bonds() {
            let (left, right) = bond.endpoints();
            assert_eq!(
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id)),
                Some(aromatic && left.index() != 1 && right.index() != 1),
                "{source}: {bond_id}"
            );
        }
    }
}
