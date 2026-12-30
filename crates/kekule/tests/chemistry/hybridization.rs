//! RDKit-like atom hybridization, one focused molecule per rule. Expected
//! values follow RDKit's `setHybridization`. Every value of a molecule
//! RDKit can draw the same way was checked against RDKit 2026.03.3, the
//! pinned release: for dative fixtures with RDKit's `->` bonds, and for the
//! zero-order bond with a `ZERO` bond set on RDKit's molecule. Molecules
//! that RDKit reads differently, an undirected dative bond and a carbon
//! whose open valence RDKit makes a radical, follow this model's
//! documentation.

use kekule::topology::Topology;
use std::error::Error;

use kekule::molecule::{BondOrder, Element, ImplicitHydrogens};
use kekule::perception::aromaticity::{perceive_aromaticity, AromaticityModel};
use kekule::perception::conjugation::{perceive_conjugation, ConjugationModel};
use kekule::perception::hybridization::{atom_hybridizations, Hybridization, HybridizationModel};
use kekule::perception::{Perceived, Perception, PerceptionErrorKind, PerceptionStep};
use kekule::smiles;
use kekule::topology::AtomIndex;

use Hybridization::{Sp, Sp2, Sp3, Sp3d, Sp3d2, Unspecified, S};

fn perceived(text: &str) -> (Topology, Perception) {
    let molecule = smiles::to_topology(text).unwrap();
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

fn of(molecule: &Topology, perception: &Perception) -> Vec<Hybridization> {
    let hybridizations = atom_hybridizations(
        Perceived::new(molecule, perception).unwrap(),
        HybridizationModel::RdkitLike,
    )
    .unwrap();
    assert_eq!(hybridizations.model(), HybridizationModel::RdkitLike);
    assert_eq!(hybridizations.len(), molecule.atom_count());
    assert!(!hybridizations.is_empty());
    assert_eq!(hybridizations.iter().len(), molecule.atom_count());
    for (atom, hybridization) in hybridizations.iter() {
        assert_eq!(hybridizations.atom(atom), Some(hybridization));
        assert_eq!(hybridizations.as_slice()[atom.index()], hybridization);
    }
    let absent = u32::try_from(molecule.atom_count()).unwrap();
    assert_eq!(hybridizations.atom(AtomIndex::new(absent)), None);
    hybridizations.iter().map(|(_, h)| h).collect()
}

fn hybridizations(text: &str) -> Vec<Hybridization> {
    let (molecule, perception) = perceived(text);
    of(&molecule, &perception)
}

/// `text` with every bond between a metal and a non-metal made `order`,
/// perceived after the edit.
fn with_metal_bonds(text: &str, order: BondOrder) -> (Topology, Perception) {
    with_bonds(text, order, |a, b| a.is_metal() != b.is_metal())
}

fn with_bonds(
    text: &str,
    order: BondOrder,
    pick: impl Fn(Element, Element) -> bool,
) -> (Topology, Perception) {
    let molecule = smiles::to_topology(text).unwrap();
    let mut editor = molecule.edit();
    for (id, bond) in molecule.bonds() {
        let (a, b) = bond.endpoints();
        let element = |atom| molecule.atom(atom).unwrap().element();
        if pick(element(a), element(b)) {
            editor.set_bond_order(id, order).unwrap();
        }
    }
    let (molecule, _) = editor.finish().unwrap();
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

/// Perceives aromaticity and conjugation of a molecule whose hydrogen counts
/// are all fixed, without valence perception.
fn without_valence(molecule: &Topology) -> Perception {
    let mut perception = Perception::empty(molecule);
    perceive_aromaticity(
        molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .unwrap();
    perceive_conjugation(molecule, &mut perception, ConjugationModel::RdkitLike).unwrap();
    assert!(perception.valence().is_none());
    perception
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
fn negative_orbital_counts_are_unspecified() {
    // Iron's eight valence electrons less a charge of ten leave minus two
    // free electrons: minus one lone pair.
    assert_eq!(hybridizations("[Fe+10]"), [Unspecified]);
    assert_eq!(hybridizations("[Fe+9]"), [S]);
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
        let (mut molecule, perception) = perceived(text);
        let implicit = of(&molecule, &perception);
        molecule
            .add_hydrogens(&perception, Default::default())
            .unwrap();
        let perception = Perception::of(&molecule).unwrap();
        assert!(
            molecule
                .atom_ids()
                .all(|atom| perception.implicit_hydrogens(&molecule, atom) == Some(0)),
            "{text}"
        );
        let explicit = of(&molecule, &perception);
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
    let (molecule, perception) = with_metal_bonds("[Fe][NH]1C=CC=C1", BondOrder::Dative);
    let nitrogen = molecule.atom_ids().nth(1).unwrap();
    let conjugation = perception.conjugation().unwrap();
    assert!(molecule
        .incident_bonds(nitrogen)
        .unwrap()
        .any(|(bond, _)| conjugation.bond_is_conjugated(bond)));
    assert_eq!(of(&molecule, &perception), [Sp3, Sp3, Sp2, Sp2, Sp2, Sp2]);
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
    let (molecule, perception) = with_metal_bonds(
        "[NH3][Co+3]([NH3])([NH3])([NH3])([NH3])[NH3]",
        BondOrder::Dative,
    );
    assert_eq!(
        of(&molecule, &perception),
        [Sp3, Sp3d2, Sp3, Sp3, Sp3, Sp3, Sp3]
    );
    let (molecule, perception) = with_metal_bonds("CC(=O)[NH2][Cu]", BondOrder::Dative);
    assert_eq!(of(&molecule, &perception), [Sp3, Sp2, Sp2, Sp3, Sp3d2]);
}

#[test]
fn a_dative_bond_without_exactly_one_metal_fails() {
    // Neither boron nor nitrogen is a metal, and both irons are.
    for (text, message) in [
        (
            "NB",
            "Cannot assign hybridization. The dative bond 0 between atom 0 and atom 1 does not join exactly one metal.",
        ),
        (
            "C[Fe][Fe]",
            "Cannot assign hybridization. The dative bond 1 between atom 1 and atom 2 does not join exactly one metal.",
        ),
    ] {
        let (molecule, perception) =
            with_bonds(text, BondOrder::Dative, |a, b| a.is_metal() == b.is_metal());
        let error = atom_hybridizations(
            Perceived::new(&molecule, &perception).unwrap(),
            HybridizationModel::RdkitLike,
        )
        .unwrap_err();
        let PerceptionErrorKind::UndirectedDativeBond { bond, atoms } = error.kind() else {
            panic!("{error:?}");
        };
        let (a, b) = molecule.bond(bond).unwrap().endpoints();
        assert_eq!(molecule.bond(bond).unwrap().order(), BondOrder::Dative);
        assert_eq!(atoms, [a, b]);
        assert_eq!(error.to_string(), message, "{text}");
        assert!(error.source().is_none());
    }
}

#[test]
fn a_zero_order_bond_is_left_out_of_the_orbital_count() {
    // The amine nitrogen keeps four orbitals beside its zero-order bond to
    // sodium, which counts it in neither its degree nor its valence.
    let (molecule, perception) = with_bonds("C[NH2][Na]", BondOrder::Zero, |a, b| {
        a.is_metal() != b.is_metal()
    });
    assert_eq!(of(&molecule, &perception), [Sp3, Sp3, S]);
}

#[test]
fn radicals_are_read_as_represented() {
    // A carbon with three bonds and a fixed count of zero hydrogens keeps
    // its open valence: three orbitals, where RDKit would make it a radical.
    let molecule = smiles::to_topology("CC(C)C").unwrap();
    let mut editor = molecule.edit();
    editor
        .atom_mut(AtomIndex::new(1))
        .unwrap()
        .set_hydrogens(ImplicitHydrogens::Fixed(0));
    let (molecule, _) = editor.finish().unwrap();
    let perception = Perception::of(&molecule).unwrap();
    assert_eq!(of(&molecule, &perception), [Sp3, Sp2, Sp3, Sp3]);
}

#[test]
fn hybridization_needs_conjugation_and_hydrogen_counts() {
    let molecule = smiles::to_topology("CC").unwrap();
    let empty = Perception::empty(&molecule);
    let error = atom_hybridizations(
        Perceived::new(&molecule, &empty).unwrap(),
        HybridizationModel::RdkitLike,
    )
    .unwrap_err();
    assert_eq!(error.step(), PerceptionStep::Hybridization);
    assert_eq!(
        error.kind(),
        PerceptionErrorKind::Missing(PerceptionStep::Conjugation)
    );
    assert_eq!(
        error.to_string(),
        "Cannot assign hybridization without conjugation. Perceive conjugation first."
    );
    assert!(error.source().is_none());

    // Fixed counts need no valence perception.
    let molecule = smiles::to_topology("[CH3][CH3]").unwrap();
    let perception = without_valence(&molecule);
    assert_eq!(of(&molecule, &perception), [Sp3, Sp3]);
}
