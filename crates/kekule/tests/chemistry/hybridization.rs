//! RDKit-like atom hybridization, one focused molecule per rule. Expected
//! values follow RDKit's `setHybridization`, and those of molecules RDKit
//! reads alike were checked against RDKit 2025.09.6.

use std::error::Error;

use kekule::molecule::{BondOrder, Element, Molecule};
use kekule::perception::aromaticity::AromaticityModel;
use kekule::perception::conjugation::ConjugationModel;
use kekule::perception::hybridization::{
    atom_hybridizations, Hybridization, HybridizationError, HybridizationModel,
};
use kekule::perception::PerceptionBuilder;
use kekule::smiles;

use Hybridization::{Sp, Sp2, Sp3, Sp3d, Sp3d2, Unspecified, S};

fn perceived(text: &str) -> Molecule {
    let mut molecule = smiles::to_molecules(text).unwrap().remove(0);
    molecule.perceive().unwrap();
    molecule
}

fn of(molecule: &Molecule) -> Vec<Hybridization> {
    let hybridizations = atom_hybridizations(molecule, HybridizationModel::RdkitLike).unwrap();
    assert_eq!(hybridizations.model(), HybridizationModel::RdkitLike);
    assert_eq!(hybridizations.iter().len(), molecule.atom_count());
    for (atom, hybridization) in hybridizations.iter() {
        assert_eq!(hybridizations.atom(atom), Some(hybridization));
    }
    hybridizations.iter().map(|(_, h)| h).collect()
}

fn hybridizations(text: &str) -> Vec<Hybridization> {
    of(&perceived(text))
}

/// `text` with every bond between a metal and a non-metal made `order`,
/// perceived after the edit.
fn with_metal_bonds(text: &str, order: BondOrder) -> Molecule {
    with_bonds(text, order, |a, b| a.is_metal() != b.is_metal())
}

fn with_bonds(text: &str, order: BondOrder, pick: impl Fn(Element, Element) -> bool) -> Molecule {
    let molecule = smiles::to_molecules(text).unwrap().remove(0);
    let mut editor = molecule.to_editor();
    for (id, bond) in molecule.bonds() {
        let (a, b) = bond.endpoints();
        let element = |atom| molecule.atom(atom).unwrap().element();
        if pick(element(a), element(b)) {
            editor.bond_mut(id).unwrap().set_order(order);
        }
    }
    let mut molecule = editor.finish().unwrap();
    molecule.perceive().unwrap();
    molecule
}

#[test]
fn orbital_counts_give_s_through_sp3d2() {
    assert_eq!(hybridizations("[H][H]"), [S, S]);
    assert_eq!(hybridizations("[Na+]"), [S]);
    assert_eq!(hybridizations("C#C"), [Sp, Sp]);
    assert_eq!(hybridizations("O=C=O"), [Sp2, Sp, Sp2]);
    assert_eq!(hybridizations("C=C"), [Sp2, Sp2]);
    assert_eq!(hybridizations("CB(C)C"), [Sp3, Sp2, Sp3, Sp3]);
    assert_eq!(hybridizations("CC"), [Sp3, Sp3]);
    assert_eq!(hybridizations("CO"), [Sp3, Sp3]);
    assert_eq!(
        hybridizations("ClP(Cl)(Cl)(Cl)Cl"),
        [Sp3, Sp3d, Sp3, Sp3, Sp3, Sp3]
    );
    assert_eq!(
        hybridizations("FS(F)(F)(F)(F)F"),
        [Sp3, Sp3d2, Sp3, Sp3, Sp3, Sp3, Sp3]
    );
}

#[test]
fn orbital_counts_above_six_are_unspecified() {
    // Thorium counts only its eight neighbors.
    assert_eq!(
        hybridizations("[Th](C)(C)(C)(C)(C)(C)(C)C"),
        [Unspecified, Sp3, Sp3, Sp3, Sp3, Sp3, Sp3, Sp3, Sp3]
    );
}

#[test]
fn late_elements_count_only_their_degree() {
    // Two neighbors make thorium sp whatever its electrons.
    assert_eq!(hybridizations("C[Th]C"), [Sp3, Sp, Sp3]);
    assert_eq!(hybridizations("[U]"), [S]);
}

#[test]
fn implicit_and_explicit_hydrogens_count_alike() {
    for text in [
        "CC",
        "C=C",
        "CC(=O)O",
        "c1cc[nH]c1",
        "Nc1ccccc1",
        "[CH2-]C=C",
        "[NH4+]",
        "[BH4-]",
        "CS(=O)(=O)C",
    ] {
        let mut molecule = perceived(text);
        let implicit = of(&molecule);
        molecule.add_hydrogens(Default::default()).unwrap();
        molecule.perceive().unwrap();
        assert!(
            molecule
                .atom_ids()
                .all(|atom| molecule.implicit_hydrogens(atom) == Some(0)),
            "{text}"
        );
        let explicit = of(&molecule);
        assert_eq!(explicit[..implicit.len()], implicit, "{text}");
        let hydrogens = &explicit[implicit.len()..];
        assert!(hydrogens.iter().all(|&h| h == S), "{text}");
    }
    assert_eq!(
        hybridizations("[H]C([H])([H])C([H])([H])[H]"),
        [S, Sp3, S, S, Sp3, S, S, S]
    );
}

#[test]
fn four_orbitals_with_a_conjugated_bond_are_sp2() {
    // The hydroxyl oxygen of an acid, the nitrogens of an amide, pyrrole and
    // aniline, and an enolate oxygen each have a lone pair beside a
    // conjugated bond.
    assert_eq!(hybridizations("CC(=O)O"), [Sp3, Sp2, Sp2, Sp2]);
    assert_eq!(hybridizations("NC(C)=O"), [Sp2, Sp2, Sp3, Sp2]);
    assert_eq!(hybridizations("c1cc[nH]c1"), [Sp2; 5]);
    assert_eq!(hybridizations("Nc1ccccc1"), [Sp2; 7]);
    assert_eq!(hybridizations("[O-]C=C"), [Sp2, Sp2, Sp2]);
    // Without one they are sp3.
    assert_eq!(hybridizations("CN"), [Sp3, Sp3]);
}

#[test]
fn four_orbitals_and_four_neighbors_are_sp3_beside_a_conjugated_bond() {
    // Pyrrole's nitrogen donating to iron keeps its lone pair among four
    // orbitals but has four neighbors.
    let molecule = with_metal_bonds("[Fe][NH]1C=CC=C1", BondOrder::Dative);
    let nitrogen = molecule.atom_ids().nth(1).unwrap();
    let conjugation = molecule.perception().conjugation().unwrap();
    assert!(molecule
        .incident_bonds(nitrogen)
        .unwrap()
        .any(|(bond, _)| conjugation.bond_is_conjugated(bond)));
    assert_eq!(of(&molecule), [Sp3, Sp3, Sp2, Sp2, Sp2, Sp2]);
}

#[test]
fn charged_atoms_count_their_charge() {
    assert_eq!(hybridizations("[CH2-]C=C"), [Sp2, Sp2, Sp2]);
    assert_eq!(hybridizations("[CH2+]C=C"), [Sp2, Sp2, Sp2]);
    assert_eq!(hybridizations("C[N+](=O)[O-]"), [Sp3, Sp2, Sp2, Sp2]);
    assert_eq!(hybridizations("C[N+](C)(C)C"), [Sp3; 5]);
    assert_eq!(hybridizations("[Cl-]"), [Sp3]);
    assert_eq!(hybridizations("[OH-]"), [Sp3]);
    assert_eq!(hybridizations("[BH4-]"), [Sp3]);
    assert_eq!(hybridizations("[Fe+2]"), [Sp2]);
}

#[test]
fn hypervalent_centers_count_every_bond() {
    assert_eq!(hybridizations("CS(=O)(=O)C"), [Sp3, Sp3, Sp2, Sp2, Sp3]);
    assert_eq!(hybridizations("F[I-](F)(F)F"), [Sp3, Sp3d2, Sp3, Sp3, Sp3]);
}

#[test]
fn radical_electrons_below_an_octet_take_orbitals() {
    assert_eq!(hybridizations("[CH3]"), [Sp3]);
    assert_eq!(hybridizations("[CH2]C=C"), [Sp3, Sp2, Sp2]);
    assert_eq!(hybridizations("[O]"), [Sp3]);
    assert_eq!(hybridizations("[N]"), [Sp3]);
}

#[test]
fn a_dative_bond_to_a_metal_counts_at_the_metal() {
    // Each ammine donates: it leaves the bond out of its degree and keeps
    // its lone pair. Cobalt accepts six bonds of valence one.
    let molecule = with_metal_bonds(
        "[NH3][Co+3]([NH3])([NH3])([NH3])([NH3])[NH3]",
        BondOrder::Dative,
    );
    assert_eq!(of(&molecule), [Sp3, Sp3d2, Sp3, Sp3, Sp3, Sp3, Sp3]);
    let molecule = with_metal_bonds("CC(=O)[NH2][Cu]", BondOrder::Dative);
    assert_eq!(of(&molecule), [Sp3, Sp2, Sp2, Sp3, Sp3d2]);
}

#[test]
fn a_dative_bond_without_one_metal_counts_as_zero_order() {
    // Neither boron nor nitrogen is a metal, so the bond counts at neither.
    let dative = with_bonds("NB", BondOrder::Dative, |_, _| true);
    let zero = with_bonds("NB", BondOrder::Zero, |_, _| true);
    assert_eq!(of(&dative), [Sp3, Sp2]);
    assert_eq!(of(&zero), of(&dative));
}

#[test]
fn hybridization_needs_conjugation_and_hydrogen_counts() {
    let molecule = smiles::to_molecules("CC").unwrap().remove(0);
    let error = atom_hybridizations(&molecule, HybridizationModel::RdkitLike).unwrap_err();
    assert_eq!(error, HybridizationError::MissingConjugation);
    assert_eq!(
        error.to_string(),
        "Conjugation is not perceived. Perceive it before hybridization."
    );
    assert!(error.source().is_none());

    let mut molecule = smiles::to_molecules("CC").unwrap().remove(0);
    let perception = PerceptionBuilder::default()
        .with_aromaticity(AromaticityModel::RdkitLike, Vec::new(), Vec::new())
        .unwrap()
        .with_conjugation(ConjugationModel::RdkitLike, Vec::new(), Vec::new())
        .unwrap()
        .build();
    molecule.install_perception(perception).unwrap();
    let error = atom_hybridizations(&molecule, HybridizationModel::RdkitLike).unwrap_err();
    let HybridizationError::UnknownHydrogenCount(unknown) = &error else {
        panic!("{error:?}");
    };
    assert_eq!(unknown.atom().index(), 0);
    assert_eq!(error.to_string(), unknown.to_string());

    // Fixed counts need no valence perception.
    let mut molecule = smiles::to_molecules("[CH3][CH3]").unwrap().remove(0);
    let perception = PerceptionBuilder::default()
        .with_aromaticity(AromaticityModel::RdkitLike, Vec::new(), Vec::new())
        .unwrap()
        .with_conjugation(ConjugationModel::RdkitLike, Vec::new(), Vec::new())
        .unwrap()
        .build();
    molecule.install_perception(perception).unwrap();
    assert_eq!(of(&molecule), [Sp3, Sp3]);
}
