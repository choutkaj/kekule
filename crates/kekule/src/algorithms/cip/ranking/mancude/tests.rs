use super::*;
use crate::molecule::{Perceived, Perception};

fn perceived(smiles: &str) -> (Topology, Perception) {
    let molecule = crate::smiles::parse_str(smiles, Default::default())
        .expect("parse")
        .interpret(Default::default())
        .expect("interpret")
        .into_topology();
    let perception = Perception::of(&molecule).expect("perceive");
    (molecule, perception)
}

/// Duplicate atomic numbers in SMILES atom order.
fn duplicate_atomic_numbers(smiles: &str) -> Vec<Option<AtomicNumberFraction>> {
    let (molecule, perception) = perceived(smiles);
    let mancude = cip_mancude_atoms(Perceived::unchecked(&molecule, &perception));
    molecule
        .atom_ids()
        .map(|atom| mancude[atom.index()].map(|atom| atom.duplicate_atomic_number))
        .collect()
}

fn fraction(numerator: u32, denominator: u32) -> Option<AtomicNumberFraction> {
    Some(AtomicNumberFraction::new(numerator, denominator))
}

#[test]
fn whole_number_averages_stay_averages() {
    // Pyrylium C2 sits between O+ and C3: (8 + 6) / 2 = 7 in both Kekule
    // structures, never the drawn partner's 8 or 6.
    for (smiles, oxygen, [ortho_a, ortho_b]) in
        [("C1=[O+]C=CC=C1", 1, [0, 2]), ("C1=CC=CC=[O+]1", 5, [0, 4])]
    {
        let numbers = duplicate_atomic_numbers(smiles);
        assert_eq!(numbers[oxygen], fraction(6, 1), "{smiles}");
        assert_eq!(numbers[ortho_a], fraction(7, 1), "{smiles}");
        assert_eq!(numbers[ortho_b], fraction(7, 1), "{smiles}");
    }
}

#[test]
fn heavier_chalcogen_cations_are_mancude() {
    for (smiles, average) in [
        ("C1=[S+]C=CC=C1", 22),
        ("C1=[Se+]C=CC=C1", 40),
        ("C1=[Te+]C=CC=C1", 58),
    ] {
        let numbers = duplicate_atomic_numbers(smiles);
        assert_eq!(numbers[0], fraction(average, 2), "{smiles}");
        assert_eq!(numbers[1], fraction(6, 1), "{smiles}");
    }
}

#[test]
fn exocyclic_double_bonds_leave_the_ring_unaveraged() {
    for (smiles, ring_atom) in [
        // 2H-azepin-2-one.
        ("C1=CC=CC=NC1=O", 6),
        // 3H-indol-3-one.
        ("O=C1C=NC2=CC=CC=C12", 1),
        // Tropone.
        ("O=C1C=CC=CC=C1", 1),
        // Exocyclic imine and methylidene.
        ("N=C1C=CC=CC=N1", 1),
        ("C=C1C=CC=CC=N1", 1),
    ] {
        assert_eq!(
            duplicate_atomic_numbers(smiles)[ring_atom],
            None,
            "{smiles}"
        );
    }
    // The azepinone ring has one Kekule structure: nothing is averaged.
    assert!(duplicate_atomic_numbers("C1=CC=CC=NC1=O")
        .iter()
        .all(Option::is_none));
}

#[test]
fn charged_ring_parts_share_one_average_wherever_the_charge_is_drawn() {
    // Cyclopentadienide: four pi-bond ends of carbon over five atoms.
    for smiles in ["[CH-]1C=CC=C1", "C1=C[CH-]C=C1", "C1=CC=C[CH-]1"] {
        let (molecule, perception) = perceived(smiles);
        let mancude = cip_mancude_atoms(Perceived::unchecked(&molecule, &perception));
        for (atom, payload) in molecule.atoms() {
            let mancude = mancude[atom.index()].expect("mancude ring atom");
            assert_eq!(
                mancude.duplicate_atomic_number,
                AtomicNumberFraction::new(24, 5),
                "{smiles}"
            );
            assert_eq!(
                mancude.charged_duplicate_of.is_some(),
                payload.formal_charge != 0,
                "{smiles}"
            );
        }
    }
    // Tropylium: six pi-bond ends over seven atoms.
    for smiles in ["[CH+]1C=CC=CC=C1", "C1=CC=C[CH+]C=C1"] {
        for number in duplicate_atomic_numbers(smiles) {
            assert_eq!(number, fraction(36, 7), "{smiles}");
        }
    }
}

#[test]
fn chains_and_saturated_rings_are_not_mancude() {
    for smiles in [
        "C1=CC=CCC1",
        "C1CC[CH+]CC1",
        "O=C1C=CC=CN1",
        "C1=CC=CC=C[CH2]1",
    ] {
        assert!(
            duplicate_atomic_numbers(smiles).iter().all(Option::is_none),
            "{smiles}"
        );
    }
}
