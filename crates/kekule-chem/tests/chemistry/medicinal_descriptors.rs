//! Polar surface area, Crippen logP and molar refractivity, and
//! hydrogen-bond counts, against the published reference implementation.

use kekule_chem::descriptors::{
    self, crippen_descriptors, hydrogen_bond_acceptors, hydrogen_bond_donors,
    nitrogen_oxygen_count, nitrogen_oxygen_hydrogens, polar_surface_area, polar_surface_area_with,
    PolarSurfaceOptions,
};
use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_core::topology::Topology;

/// `smiles` read and perceived.
fn perceived(smiles: &str) -> (Topology, Perception) {
    let topology = smiles::read(smiles).unwrap_or_else(|error| panic!("{smiles}: {error}"));
    let perception =
        Perception::perceive(&topology).unwrap_or_else(|error| panic!("{smiles}: {error}"));
    (topology, perception)
}

#[test]
fn polar_surface_areas_follow_the_published_fragment_table() {
    // Values from RDKit 2026.09.3, which implements Ertl, Rohde and Selzer.
    let cases = [
        ("CC(=O)Oc1ccccc1C(=O)O", 63.60),      // aspirin
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", 61.82), // caffeine
        ("CCO", 20.23),
        ("c1ccccc1", 0.00),
        ("CC(=O)O", 37.30),
        ("c1ccncc1", 12.89),   // pyridine, an aromatic N with two ring bonds
        ("c1cc[nH]c1", 15.79), // pyrrole, the same N with a hydrogen
        ("C1CN1", 21.94),      // aziridine, the three-ring value
        ("CC#N", 23.79),
        ("C[N+](C)(C)C", 0.00),
    ];
    for (smiles, expected) in cases {
        let (topology, perception) = perceived(smiles);
        let area = polar_surface_area(&topology, &perception).unwrap();
        assert!(
            (area.as_angstrom2() - expected).abs() < 0.005,
            "{smiles}: {area:?} != {expected}"
        );
    }
    // Water's oxygen is in no table row, so it takes the reference
    // implementation's fallback, 28.5 − 8.6·0 + 1.5·2.
    let (water, perception) = perceived("O");
    assert!(
        (polar_surface_area(&water, &perception)
            .unwrap()
            .as_angstrom2()
            - 31.50)
            .abs()
            < 0.005
    );
}

#[test]
fn sulfur_and_phosphorus_count_only_when_asked() {
    let with_them = PolarSurfaceOptions {
        include_sulfur_and_phosphorus: true,
    };
    // (SMILES, nitrogen and oxygen alone, with sulfur and phosphorus)
    let cases = [
        ("CS(C)=O", 17.07, 36.28),               // DMSO
        ("c1ccsc1", 0.00, 28.24),                // thiophene
        ("CS", 0.00, 38.80),                     // methanethiol
        ("COP(=O)(OC)OC", 44.76, 54.57),         // trimethyl phosphate
        ("Nc1ccc(cc1)S(N)(=O)=O", 86.18, 94.56), // sulfanilamide
    ];
    for (smiles, without, with) in cases {
        let (topology, perception) = perceived(smiles);
        let plain = polar_surface_area(&topology, &perception).unwrap();
        let extended = polar_surface_area_with(&topology, &perception, &with_them).unwrap();
        assert!(
            (plain.as_angstrom2() - without).abs() < 0.005,
            "{smiles}: {plain:?} != {without}"
        );
        assert!(
            (extended.as_angstrom2() - with).abs() < 0.005,
            "{smiles}: {extended:?} != {with}"
        );
    }
}

#[test]
fn crippen_contributions_follow_the_published_atom_types() {
    // Values from RDKit 2026.09.3, which implements Wildman and Crippen.
    let cases = [
        ("CC(=O)Oc1ccccc1C(=O)O", 1.3101, 44.7103),
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", -1.0293, 51.1960),
        ("CCO", -0.0014, 12.7598),
        ("c1ccccc1", 1.6866, 26.4420),
        ("O", -0.8247, 3.6138),
        ("CC(=O)O", 0.0909, 13.3098),
        ("c1ccncc1", 1.0816, 24.2370),
    ];
    for (smiles, log_p, refractivity) in cases {
        let topology = smiles::read(smiles).unwrap();
        let crippen = crippen_descriptors(&topology).unwrap();
        assert!(
            (crippen.log_p - log_p).abs() < 0.005,
            "{smiles}: logP {} != {log_p}",
            crippen.log_p
        );
        assert!(
            (crippen.molar_refractivity - refractivity).abs() < 0.005,
            "{smiles}: MR {} != {refractivity}",
            crippen.molar_refractivity
        );
        // The two shorthands agree with the full result.
        assert_eq!(
            descriptors::crippen_log_p(&topology).unwrap(),
            crippen.log_p
        );
        assert_eq!(
            descriptors::crippen_molar_refractivity(&topology).unwrap(),
            crippen.molar_refractivity
        );
        // Every contribution names an atom of the explicit-hydrogen
        // topology, and they sum to the totals.
        assert_eq!(crippen.contributions.len(), crippen.topology.atom_count());
        let sum = crippen
            .contributions
            .iter()
            .map(|contribution| contribution.log_p)
            .sum::<f64>();
        assert!((sum - crippen.log_p).abs() < 1e-12);
    }
    // Ethanol's atoms are typed as the paper types them, hydrogens included,
    // and the input keeps its indices.
    let ethanol = smiles::read("CCO").unwrap();
    let crippen = crippen_descriptors(&ethanol).unwrap();
    assert_eq!(
        crippen
            .contributions
            .iter()
            .map(|contribution| contribution.atom_type)
            .collect::<Vec<_>>(),
        [
            Some("C1"),
            Some("C3"),
            Some("O2"),
            Some("H1"),
            Some("H1"),
            Some("H1"),
            Some("H1"),
            Some("H1"),
            Some("H2"),
        ]
    );
    assert_eq!(crippen.topology.atom_count(), 9);
    assert_eq!(ethanol.atom_count(), 3, "the input is unchanged");
}

#[test]
fn crippen_descriptors_of_one_molecule_leave_the_others_out() {
    let mixture = smiles::read("CCO.c1ccccc1").unwrap();
    let whole = crippen_descriptors(&mixture).unwrap();
    let parts = mixture
        .molecules()
        .map(|molecule| crippen_descriptors(molecule).unwrap().log_p)
        .collect::<Vec<_>>();
    assert!((parts.iter().sum::<f64>() - whole.log_p).abs() < 1e-12);
    let ethanol = crippen_descriptors(&smiles::read("CCO").unwrap()).unwrap();
    assert!((parts[0] - ethanol.log_p).abs() < 1e-12);
}

#[test]
fn hydrogen_bond_counts_follow_the_substructure_and_lipinski_definitions() {
    // (SMILES, donors, acceptors, N-H and O-H count, N and O count), from
    // RDKit 2026.09.3.
    let cases = [
        ("O", 0, 0, 2, 1),
        ("CCO", 1, 1, 1, 1),
        ("c1ccccc1", 0, 0, 0, 0),
        ("CC(=O)Oc1ccccc1C(=O)O", 1, 3, 1, 4),
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", 0, 3, 0, 6),
        ("CC(=O)O", 1, 1, 1, 2),
        ("c1cc[nH]c1", 1, 0, 1, 1),
        ("Cn1cccc1", 0, 0, 0, 1),
        ("CC(N)=O", 1, 1, 2, 2),
        ("CN", 1, 1, 2, 1),
        ("[O-][N+](=O)c1ccccc1", 0, 2, 0, 3),
        ("CC(=O)[O-]", 0, 2, 0, 2),
        ("Oc1ccccc1", 1, 1, 1, 1),
        ("CS(C)=O", 0, 1, 0, 1),
        ("c1ccsc1", 0, 1, 0, 0),
        ("CS", 1, 1, 0, 0),
        ("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", 5, 6, 5, 6),
        // Both oxygens of hydrogen peroxide accept, though the two matches
        // of the hydroxyl pattern cover the same pair of atoms.
        ("OO", 2, 2, 2, 2),
    ];
    for (smiles, donors, acceptors, hydrogens, atoms) in cases {
        let (topology, perception) = perceived(smiles);
        let counts = (
            hydrogen_bond_donors(&topology).unwrap(),
            hydrogen_bond_acceptors(&topology).unwrap(),
            nitrogen_oxygen_hydrogens(&topology, &perception).unwrap(),
            nitrogen_oxygen_count(&topology),
        );
        assert_eq!(counts, (donors, acceptors, hydrogens, atoms), "{smiles}");
    }
}

#[test]
fn descriptors_refuse_a_perception_of_another_topology() {
    let (aspirin, _) = perceived("CC(=O)Oc1ccccc1C(=O)O");
    let (caffeine, other) = perceived("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
    let _ = caffeine;
    for error in [
        polar_surface_area(&aspirin, &other).unwrap_err(),
        nitrogen_oxygen_hydrogens(&aspirin, &other).unwrap_err(),
    ] {
        assert!(
            matches!(error.kind(), ChemistryErrorKind::TopologyMismatch(_)),
            "{error}"
        );
    }
    // Hydrogen counts must be known.
    let unperceived = Perception::empty(&aspirin);
    let error = polar_surface_area(&aspirin, &unperceived).unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::UnknownHydrogenCount(_)
    ));
}
