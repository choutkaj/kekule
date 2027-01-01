//! Work limits of ring perception.

use kekule_chem::perception::aromaticity::AromaticityOptions;
use kekule_chem::perception::rings::RingPerceptionOptions;
use kekule_chem::perception::{
    aromaticity as aromaticity_api, rings as rings_api, valence as valence_api, Perception,
};

use crate::support::read_smiles;

#[test]
fn standalone_aromaticity_reuses_an_installed_ring_set() {
    let molecule = read_smiles("C1=CC=CC=C1").expect("benzene should parse");
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
        .expect("valence perception");
    let ring_options = RingPerceptionOptions::for_molecule(&molecule);
    rings_api::perceive_rings(&molecule, &mut perception, &ring_options)
        .expect("ring perception should succeed");
    let installed = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        &AromaticityOptions {
            ring_options: RingPerceptionOptions {
                max_atoms: 0,
                ..RingPerceptionOptions::default()
            },
            ..AromaticityOptions::default()
        },
    )
    .expect("installed rings should bypass the impossible ring limit");

    assert_eq!(
        perception.rings().and_then(|rings| rings.ring_set()),
        Some(&installed)
    );
    assert!(perception.aromaticity().is_some());
}

#[test]
fn standalone_aromaticity_computes_a_missing_ring_set() {
    let baseline = read_smiles("C1=CC=CC=C1").expect("benzene should parse");
    let mut baseline_perception = Perception::empty(&baseline);
    valence_api::perceive_valence(&baseline, &mut baseline_perception, &Default::default())
        .expect("valence perception");

    for membership_only in [false, true] {
        let molecule = baseline.clone();
        let mut molecule_perception = baseline_perception.clone();
        if membership_only {
            rings_api::perceive_rings(
                &molecule,
                &mut molecule_perception,
                &RingPerceptionOptions::membership_only(),
            )
            .expect("membership perception cannot fail");
            assert!(molecule_perception
                .rings()
                .map(|rings| rings.membership())
                .is_some());
            assert!(molecule_perception
                .rings()
                .and_then(|rings| rings.ring_set())
                .is_none());
        }

        aromaticity_api::perceive_aromaticity(
            &molecule,
            &mut molecule_perception,
            &AromaticityOptions::default(),
        )
        .expect("aromaticity should compute a missing ring basis");

        assert_eq!(
            molecule_perception
                .rings()
                .and_then(|rings| rings.ring_set())
                .expect("computed ring basis")
                .len(),
            1
        );
        assert!(molecule_perception.aromaticity().is_some());
    }
}
