//! CIP descriptors of ligands in mancude rings (IUPAC 2013, P-92.1.4.4):
//! a label must not depend on the drawn Kekulé structure or on where a
//! delocalized ring charge is drawn, and an exocyclic double bond keeps its
//! real duplicate atom.

use kekule::smiles;

use crate::support::{cip_labels, StereoFocus};

/// Tetrahedral labels as `<one-based SMILES atom><descriptor>`.
fn labels(source: &str) -> Vec<String> {
    let mut molecule = smiles::to_molecules(source).unwrap().pop().unwrap();
    molecule.perceive().unwrap();
    cip_labels(&mut molecule)
        .into_iter()
        .map(|(focus, descriptor)| match focus {
            StereoFocus::Atom(atom) => format!("{}{descriptor}", atom + 1),
            StereoFocus::Bond(left, right) => format!("{}-{}{descriptor}", left + 1, right + 1),
        })
        .collect()
}

fn check(cases: &[(&str, &str, &str)]) {
    let failures = cases
        .iter()
        .filter_map(|(source, want, note)| {
            let got = labels(source).join(" ");
            (got != *want).then(|| format!("{note}: {source}: got {got:?}, want {want:?}"))
        })
        .collect::<Vec<_>>();
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn equal_mancude_ring_ligands_in_different_drawings_tie() {
    check(&[
        ("F[C@H](C1=NC=CC=C1)C1=CC=CC=N1", "", "pyridin-2-yl"),
        ("F[C@H](c1ncccc1)c1ccccn1", "", "pyridin-2-yl, aromatic"),
        (
            "F[C@H](C1=NC2=C(C=CC=C2)C=C1)C1=CC=C2C=CC=CC2=N1",
            "",
            "quinolin-2-yl",
        ),
        (
            "F[C@H](C1=NC2=CC=CC=C2C=C1)C1=CC=C2C=CC=CC2=N1",
            "",
            "quinolin-2-yl, third Kekule structure",
        ),
        (
            "F[C@H](C1=[N+](C)C=CC=C1)C1=CC=CC=[N+]1C",
            "",
            "N-methylpyridinium-2-yl",
        ),
        // C2 lies between O+ and C3: (8 + 6) / 2 = 7, a whole number.
        ("F[C@H](C1=[O+]C=CC=C1)C1=CC=CC=[O+]1", "", "pyrylium-2-yl"),
        (
            "F[C@H](C1=[S+]C=CC=C1)C1=CC=CC=[S+]1",
            "",
            "thiopyrylium-2-yl",
        ),
        (
            "F[C@H](C1=[Se+]C=CC=C1)C1=CC=CC=[Se+]1",
            "",
            "selenopyrylium-2-yl",
        ),
        (
            "F[C@H](C1=CC=C[CH+]C=C1)C1=CC=CC=C[CH+]1",
            "",
            "tropylium-1-yl, charge at C4 and C2",
        ),
        (
            "F[C@H]([C+]1C=CC=CC=C1)C1=CC=CC=C[CH+]1",
            "",
            "tropylium-1-yl, charge at C1 and C2",
        ),
        (
            "F[C@H](C1=CC=C[CH-]1)C1=C[CH-]C=C1",
            "",
            "cyclopentadienide-1-yl, charge at C2 and C3",
        ),
        (
            "F[C@H]([C-]1C=CC=C1)C1=CC=C[CH-]1",
            "",
            "cyclopentadienide-1-yl, charge at C1 and C2",
        ),
    ]);
}

#[test]
fn mancude_ring_ligands_rank_whatever_the_drawing() {
    // Pyrylium-2-yl {O, C, dup 7} > phenyl {C, C, C}. F, H, pyrylium,
    // phenyl is an even permutation of the priority order: @ = S.
    check(&[
        (
            "F[C@H](C1=[O+]C=CC=C1)c1ccccc1",
            "2S",
            "pyrylium-2-yl, Kekule A",
        ),
        (
            "F[C@H](C1=CC=CC=[O+]1)c1ccccc1",
            "2S",
            "pyrylium-2-yl, Kekule B",
        ),
        (
            "F[C@@H](C1=CC=CC=[O+]1)c1ccccc1",
            "2R",
            "pyrylium-2-yl, mirror",
        ),
    ]);
}

/// A ring ligand A next to a carbonyl against B = C(CH3)2C(OH)(NH2)2. Both
/// are {C, C, C} at sphere 2. At sphere 3 the highest branches decide: A's
/// carbonyl carbon carries {O, O (duplicate of the exocyclic C=O), X} and B's
/// carbon {O, N, N}, so A > B. F > A > B > H; neighbour order F, H, A, B is
/// even: @ = S. An averaged carbonyl duplicate (below 8) would invert it.
#[test]
fn exocyclic_carbonyl_duplicates_keep_oxygen() {
    check(&[
        (
            "F[C@H](C1=CC=CC=NC1=O)C(C)(C)C(O)(N)N",
            "2S",
            "2H-azepin-2-one-3-yl",
        ),
        (
            "F[C@@H](C1=CC=CC=NC1=O)C(C)(C)C(O)(N)N",
            "2R",
            "2H-azepin-2-one-3-yl, mirror",
        ),
        (
            "F[C@H](C1=CC=CNC1=O)C(C)(C)C(O)(N)N",
            "2S",
            "2-pyridone-3-yl",
        ),
        (
            "F[C@H](c1ccc[nH]c1=O)C(C)(C)C(O)(N)N",
            "2S",
            "2-pyridone-3-yl, aromatic",
        ),
        (
            "F[C@H](C1=CNC2=CC=CC=C2C1=O)C(C)(C)C(O)(N)N",
            "2S",
            "4-quinolone-3-yl",
        ),
        (
            "F[C@H](c1c[nH]c2ccccc2c1=O)C(C)(C)C(O)(N)N",
            "2S",
            "4-quinolone-3-yl, aromatic",
        ),
        (
            "F[C@H](C1=CNC(=O)NC1=O)C(C)(C)C(O)(N)N",
            "2S",
            "uracil-5-yl",
        ),
        (
            "F[C@H](C1(C)C(=O)NC(=O)NC1=O)C(C)(C)C(O)(N)N",
            "2S",
            "5-methylbarbituric acid-5-yl",
        ),
        (
            "F[C@H](C1=CC2=CC=CC=C2OC1=O)C(C)(C)C(O)(N)N",
            "2S",
            "coumarin-3-yl",
        ),
        // N-bound rings against B = N(CH3)C(OH)(NH2)2, both {C, C} at sphere 2.
        (
            "F[C@H](N1C=C(C)C(=O)NC1=O)N(C)C(O)(N)N",
            "2S",
            "thymin-1-yl",
        ),
        (
            "F[C@H](N1C(=O)C(=O)C2=CC=CC=C12)N(C)C(O)(N)N",
            "2S",
            "isatin-1-yl",
        ),
    ]);
}
