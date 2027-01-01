//! Ring membership and aromaticity of read molecules, and default perception,
//! which changes only perception state, never the represented molecule.

use crate::support::CanonicalizeFixture;
use kekule_chem::perception::aromaticity::AromaticityOptions;
use kekule_chem::perception::rings::RingPerceptionOptions;
use kekule_chem::perception::{aromaticity as aromaticity_api, rings as rings_api, Perception};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::properties::PropertyValue;
use kekule_core::stereo::{StereoGroup, StereoGroupKind};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};

use crate::support::{
    carbon, chain_text, charged_atom, element_atom, oxygen, sorted_atom_ids, sorted_bond_ids,
};
use crate::support::{
    perceive, read_smiles, represented_molecule_snapshot, ring_molecule, test_positions,
    tetrahedral_marked_graph,
};
use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_chem::perception::valence as valence_api;
use kekule_chem::stereo::marks::{BondMark, BondMarkKind, MarkIssue, MarkWarning};
use kekule_core::diagnostics::{LimitExceeded, Resource};
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::molecule::{Atom, AtomRadical, Element, ImplicitHydrogens};
use kekule_core::stereo::StereoElementKind;

fn aromatic_atom(perception: &Perception, atom: AtomIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)
}

fn aromatic_bond(perception: &Perception, bond: BondIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)
}

fn fully_perceived_aromatic_stereo_fixture() -> (Topology, Perception) {
    let molecule = read_smiles("c1ccccc1[C@H](F)Cl").expect("aromatic stereo fixture should parse");
    let mut perception = perceive(&molecule).expect("default perception should succeed");
    let report = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .expect("CIP assignment should succeed");
    assert!(!report.assigned.is_empty());
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.cip().is_some());
    (molecule, perception)
}

#[test]
fn ring_membership_reperception_preserves_valence_and_clears_downstream_sections() {
    let (molecule, mut perception) = fully_perceived_aromatic_stereo_fixture();
    let valence = perception.valence().expect("installed valence").clone();

    rings_api::perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let membership = perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(perception.valence(), Some(&valence));
    let rings = perception.rings().expect("membership installed");
    assert_eq!(rings.membership(), &membership);
    assert!(rings.basis().is_none());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

#[test]
fn ring_basis_reperception_preserves_valence_and_clears_downstream_sections() {
    let (molecule, mut perception) = fully_perceived_aromatic_stereo_fixture();
    let valence = perception.valence().expect("installed valence").clone();

    rings_api::perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::default(),
    )
    .expect("ring basis perception should succeed");
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    assert_eq!(perception.valence(), Some(&valence));
    assert_eq!(
        perception.rings().and_then(|rings| rings.ring_set()),
        Some(&ring_set)
    );
    let basis = perception.rings().and_then(|rings| rings.basis()).unwrap();
    assert!(!basis.used_depth_first_fallback());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

#[test]
fn aromaticity_marks_benzene_like_ring() {
    let (mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("benzene should be supported");

    assert!(perception.aromaticity().is_some());
    assert!(atoms.iter().all(|atom| aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&perception, *bond)));
}

#[test]
fn perceive_does_not_infer_or_materialize_coordinate_stereo() {
    let (graph, _center, _carriers, _) = tetrahedral_marked_graph();
    let positions = test_positions(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, -1.0),
        Point3::new(-1.0, -1.0, 1.0),
    ]);
    let molecule = graph.finish().expect("coordinate fixture publishes").0;

    Perception::perceive(&molecule).expect("ordinary workflow should succeed");

    assert!(molecule.stereo_elements().next().is_none());
    assert_eq!(
        kekule_chem::stereo::coordinates::infer_coordinate_stereo(
            &molecule,
            &positions,
            &Default::default()
        )
        .expect("separate coordinate inference")
        .elements
        .len(),
        1
    );
}

#[test]
fn aromaticity_evaluates_larger_simple_rings_like_rdkit() {
    let alternating_ten = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    let (ten_member, ten_atoms, ten_bonds) = ring_molecule(&["C"; 10], &alternating_ten);

    let mut ten_member_perception = Perception::empty(&ten_member);
    aromaticity_api::perceive_aromaticity(
        &ten_member,
        &mut ten_member_perception,
        &AromaticityOptions::default(),
    )
    .expect("10 pi-electron annulene-like ring should be supported");

    assert!(ten_atoms
        .iter()
        .all(|atom| aromatic_atom(&ten_member_perception, *atom)));
    assert!(ten_bonds
        .iter()
        .all(|bond| aromatic_bond(&ten_member_perception, *bond)));

    let alternating_twelve = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    let (twelve_member, twelve_atoms, twelve_bonds) =
        ring_molecule(&["C"; 12], &alternating_twelve);

    let mut twelve_member_perception = Perception::empty(&twelve_member);
    aromaticity_api::perceive_aromaticity(
        &twelve_member,
        &mut twelve_member_perception,
        &AromaticityOptions::default(),
    )
    .expect("12 pi-electron annulene-like ring should be supported");

    assert!(twelve_atoms
        .iter()
        .all(|atom| !aromatic_atom(&twelve_member_perception, *atom)));
    assert!(twelve_bonds
        .iter()
        .all(|bond| !aromatic_bond(&twelve_member_perception, *bond)));
}

#[test]
fn aromaticity_leaves_cyclohexane_and_cyclobutadiene_non_aromatic() {
    let (cyclohexane, atoms, bonds) =
        ring_molecule(&["C", "C", "C", "C", "C", "C"], &[BondOrder::Single; 6]);
    let mut cyclohexane_perception = Perception::empty(&cyclohexane);
    aromaticity_api::perceive_aromaticity(
        &cyclohexane,
        &mut cyclohexane_perception,
        &AromaticityOptions::default(),
    )
    .expect("cyclohexane should be supported");
    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&cyclohexane_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| !aromatic_bond(&cyclohexane_perception, *bond)));

    let (cyclobutadiene, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    let mut cyclobutadiene_perception = Perception::empty(&cyclobutadiene);
    aromaticity_api::perceive_aromaticity(
        &cyclobutadiene,
        &mut cyclobutadiene_perception,
        &AromaticityOptions::default(),
    )
    .expect("cyclobutadiene should be supported");
    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&cyclobutadiene_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| !aromatic_bond(&cyclobutadiene_perception, *bond)));
}

#[test]
fn aromaticity_supports_heteroaromatic_ring() {
    let (furan_like, atoms, bonds) = ring_molecule(
        &["O", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut furan_like_perception = Perception::empty(&furan_like);
    aromaticity_api::perceive_aromaticity(
        &furan_like,
        &mut furan_like_perception,
        &AromaticityOptions::default(),
    )
    .expect("furan-like ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&furan_like_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| aromatic_bond(&furan_like_perception, *bond)));
}

#[test]
fn aromaticity_supports_phosphorus_lone_pair_donor_ring() {
    let (phosphole_like, atoms, bonds) = ring_molecule(
        &["P", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut phosphole_like_perception = Perception::empty(&phosphole_like);
    aromaticity_api::perceive_aromaticity(
        &phosphole_like,
        &mut phosphole_like_perception,
        &AromaticityOptions::default(),
    )
    .expect("phosphole-like ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&phosphole_like_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| aromatic_bond(&phosphole_like_perception, *bond)));
}

#[test]
fn aromaticity_rejects_neutral_saturated_carbon_in_conjugated_ring() {
    let (mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("cyclopentadiene should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
}

#[test]
fn discrete_chemical_perception_changes_only_perception_state() {
    let mut molecule =
        read_smiles("F[C@](Cl)(Br)c1cc[nH]c1").expect("heteroaromatic stereo fixture should parse");

    let atom_ids = molecule.atom_indices().collect::<Vec<_>>();
    let annotated_atom = atom_ids[0];
    let annotated_bond = molecule.bond_indices().next().expect("fixture bond");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("perception_purity_fixture"),
            PropertyValue::String("molecule property".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("atom_note"),
            annotated_atom,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            String::from("bond_note"),
            annotated_bond,
            Some(PropertyValue::Int(7)),
        )
        .unwrap();

    let stereo_element = molecule
        .stereo_element_ids()
        .next()
        .expect("direct SMILES stereo element");
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_stereo_group(StereoGroup {
                kind: StereoGroupKind::Absolute,
                members: vec![stereo_element],
            })
            .expect("valid absolute stereo group");
    });

    let represented_before = represented_molecule_snapshot(&molecule);

    let perception = Perception::perceive(&molecule).expect("default perception");

    assert_eq!(represented_molecule_snapshot(&molecule), represented_before);
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert_eq!(molecule.stereo_elements().count(), 1);
    assert_eq!(molecule.stereo_groups().count(), 1);
}

#[test]
fn interpretation_and_default_perception_are_separate() {
    let small = read_smiles("CCO").expect("smiles should parse");

    let perception = Perception::perceive(&small).expect("ethanol perception");

    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(AtomIndex::new(2))),
        Some(1)
    );
}

#[test]
fn default_perception_installs_one_ring_basis_for_aromaticity() {
    let molecule = read_smiles("c1ccccc1").expect("benzene should parse");
    let perception = Perception::perceive(&molecule).expect("benzene perception");

    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("installed ring basis");
    assert_eq!(ring_set.len(), 1);
    assert!(perception
        .rings()
        .and_then(|rings| rings.basis())
        .is_some_and(|basis| !basis.used_depth_first_fallback()));
    assert!(perception.aromaticity().is_some());
    assert_eq!(
        molecule
            .atoms()
            .filter(|(atom, _)| perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(*atom))
                == Some(true))
            .count(),
        6
    );
}

#[test]
fn normalization_preserves_unknown_double_bond_stereo() {
    let mut molecule = read_smiles("CC=CC").expect("alkene should parse");
    let double_bond = molecule
        .bonds()
        .find_map(|(bond_id, bond)| (bond.order() == BondOrder::Double).then_some(bond_id))
        .expect("double bond");
    let source_stereo = [BondMark {
        bond: double_bond,
        from: molecule.bond(double_bond).expect("double bond").a(),
        kind: BondMarkKind::DoubleBondEither,
    }];

    let report = molecule
        .canonicalize_fixture_with_source_stereo(&source_stereo)
        .expect("unknown double-bond stereo should normalize");

    assert_eq!(report.created_stereo_elements.len(), 1);
    let (_, element) = molecule
        .stereo_elements()
        .next()
        .expect("unknown stereo element");
    assert!(matches!(
        &element.kind,
        StereoElementKind::DoubleBond(stereo)
            if stereo.bond == double_bond && stereo.orientation.is_none()
    ));
}

#[test]
fn failed_source_stereo_normalization_is_transactional() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let bond = mol.add_bond(a, b, BondOrder::Double).expect("bond");
    let source_stereo = [BondMark {
        bond,
        from: a,
        kind: BondMarkKind::DoubleBondEither,
    }];
    let mut molecule = mol;
    let before = molecule.clone();

    let error = molecule
        .canonicalize_fixture_with_source_stereo(&source_stereo)
        .expect_err("unsupported stereo mark should fail normalization");

    assert!(matches!(
        error.kind(),
        kekule_chem::diagnostics::ChemistryErrorKind::StereoMarks(issues)
            if issues.contains(&MarkIssue::UnsupportedSourceBondMark {
            bond,
            kind: BondMarkKind::DoubleBondEither,
        })
    ));
    assert_eq!(molecule, before);
}

#[test]
fn normalization_treats_conflicting_wedges_as_nonfatal_ambiguity() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let mut marked_bonds = Vec::new();
    for symbol in ["F", "Cl", "Br", "I"] {
        let carrier = mol
            .add_atom(element_atom(symbol))
            .expect("atom identifier capacity");
        marked_bonds.push(
            mol.add_bond(center, carrier, BondOrder::Single)
                .expect("carrier bond"),
        );
    }
    let source_stereo = marked_bonds
        .into_iter()
        .enumerate()
        .map(|(index, bond)| BondMark {
            bond,
            from: center,
            kind: if index % 2 == 0 {
                BondMarkKind::WedgeUp
            } else {
                BondMarkKind::WedgeDown
            },
        })
        .collect::<Vec<_>>();
    let mut molecule = mol;

    let report = molecule
        .canonicalize_fixture_with_source_stereo(&source_stereo)
        .expect("ambiguous drawing wedges should not reject valid chemistry");
    assert!(report
        .warnings
        .contains(&MarkWarning::AmbiguousTetrahedralWedgeMarks {
            center,
            mark_count: 4,
        }));
    assert_eq!(report.warnings.len(), 1);
    assert!(molecule.stereo_elements().next().is_none());
}

#[test]
fn failed_default_valence_perception_is_transactional() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let carbon = mol.add_atom(carbon()).expect("atom identifier capacity");
    for _ in 0..5 {
        let hydrogen = mol
            .add_atom(Atom::new(Element::from_symbol("H").expect("hydrogen")))
            .expect("atom identifier capacity");
        mol.add_bond(carbon, hydrogen, BondOrder::Single)
            .expect("bond");
    }
    let molecule = mol.into_unchecked();
    let before = molecule.clone();

    let error =
        Perception::perceive(&molecule).expect_err("pentavalent carbon should fail valence");

    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::InvalidValence(_)
    ));
    assert!(matches!(
        violations(&error),
        [ValenceViolation::ValenceExceeded { atom, .. }] if *atom == carbon
    ));
    assert_eq!(molecule, before);
}

#[test]
fn invalid_aromatic_source_is_rejected_before_publication() {
    let error = read_smiles("c1cccc1")
        .expect_err("unmatchable aromatic representation must fail interpretation");

    assert!(chain_text(&*error).contains("cannot be localized"));
}

#[test]
fn successful_default_perception_is_idempotent() {
    let mut molecule = read_smiles("CCO").expect("ethanol should parse");
    molecule
        .canonicalize_fixture()
        .expect("ethanol normalization");
    let before = molecule.clone();
    let once = Perception::perceive(&molecule).expect("first perception should succeed");

    let twice = Perception::perceive(&molecule).expect("second perception should succeed");

    assert_eq!(twice, once);
    assert_eq!(molecule, before);
}

#[test]
fn normalization_cleanup_charge_separates_chlorine_oxo_bonds() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let chlorine = mol
        .add_atom(Atom::new(Element::from_symbol("Cl").expect("chlorine")))
        .expect("atom identifier capacity");
    let oxo = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let hydroxyl = mol.add_atom(oxygen()).expect("atom identifier capacity");
    mol.add_bond(chlorine, oxo, BondOrder::Double)
        .expect("bond");
    mol.add_bond(chlorine, hydroxyl, BondOrder::Single)
        .expect("hydroxyl bond");
    let mut molecule = mol.into_unchecked();

    molecule
        .canonicalize_fixture()
        .expect("representation cleanup");

    assert_eq!(
        molecule.atom(chlorine).expect("chlorine").formal_charge(),
        1
    );
    assert_eq!(molecule.atom(oxo).expect("oxygen").formal_charge(), -1);
    assert_eq!(
        molecule
            .atom(hydroxyl)
            .expect("hydroxyl oxygen")
            .formal_charge(),
        0
    );
    assert_eq!(
        molecule.bond(BondIndex::new(0)).expect("bond").order(),
        BondOrder::Single
    );
}

#[test]
fn valence_counts_high_degree_atoms_without_narrowing_or_panicking() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let carbon = mol
        .add_atom(element_atom("C"))
        .expect("atom identifier capacity");
    for _ in 0..300 {
        let hydrogen = mol
            .add_atom(element_atom("H"))
            .expect("atom identifier capacity");
        mol.add_bond(carbon, hydrogen, BondOrder::Single)
            .expect("bond");
    }

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    let error = valence_api::perceive_valence(&mol, &mut perception, &Default::default())
        .expect_err("high-degree carbon should fail strict perception");

    assert_eq!(
        violations(&error),
        [ValenceViolation::ValenceExceeded {
            atom: carbon,
            explicit_valence: 300,
            max_allowed: 4,
        }]
    );
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(carbon)),
        None
    );
}

#[test]
fn valence_keeps_rdkit_hypervalent_anion_limits() {
    for (symbol, charge, accepted, rejected) in [
        ("P", -2, 3, 4),
        ("S", -1, 5, 6),
        ("As", -2, 3, 4),
        ("Se", -1, 5, 6),
    ] {
        let mut accepted_mol = kekule_core::topology::TopologyEditor::new();
        let accepted_center = accepted_mol
            .add_atom(charged_atom(symbol, charge))
            .expect("atom identifier capacity");
        for _ in 0..accepted {
            let hydrogen = accepted_mol
                .add_atom(element_atom("H"))
                .expect("atom identifier capacity");
            accepted_mol
                .add_bond(accepted_center, hydrogen, BondOrder::Single)
                .expect("bond");
        }
        let accepted_mol = accepted_mol.into_unchecked();
        let mut accepted_mol_perception = Perception::empty(&accepted_mol);
        let accepted_report = valence_api::perceive_valence(
            &accepted_mol,
            &mut accepted_mol_perception,
            &Default::default(),
        );
        assert!(
            accepted_report.is_ok(),
            "{symbol}{charge:+} valence {accepted}"
        );

        let mut rejected_mol = kekule_core::topology::TopologyEditor::new();
        let rejected_center = rejected_mol
            .add_atom(charged_atom(symbol, charge))
            .expect("atom identifier capacity");
        for _ in 0..rejected {
            let hydrogen = rejected_mol
                .add_atom(element_atom("H"))
                .expect("atom identifier capacity");
            rejected_mol
                .add_bond(rejected_center, hydrogen, BondOrder::Single)
                .expect("bond");
        }
        let rejected_mol = rejected_mol.into_unchecked();
        let mut rejected_mol_perception = Perception::empty(&rejected_mol);
        let rejected_error = valence_api::perceive_valence(
            &rejected_mol,
            &mut rejected_mol_perception,
            &Default::default(),
        )
        .expect_err("excess hypervalent anion valence should fail");
        assert!(
            matches!(
                violations(&rejected_error),
                [ValenceViolation::ValenceOccupancyExceeded { atom, .. }] if *atom == rejected_center
            ),
            "{symbol}{charge:+} valence {rejected}"
        );
    }
}

#[test]
fn valence_accepts_rdkit_phosphorus_minus_one_and_hydride_compatibility_cases() {
    let mut hexafluorophosphate = kekule_core::topology::TopologyEditor::new();
    let phosphorus = hexafluorophosphate
        .add_atom(charged_atom("P", -1))
        .expect("atom identifier capacity");
    for _ in 0..6 {
        let fluorine = hexafluorophosphate
            .add_atom(Atom::new(Element::from_symbol("F").expect("fluorine")))
            .expect("atom identifier capacity");
        hexafluorophosphate
            .add_bond(phosphorus, fluorine, BondOrder::Single)
            .expect("P-F bond");
    }
    let hexafluorophosphate = hexafluorophosphate.into_unchecked();
    let mut hexafluorophosphate_perception = Perception::empty(&hexafluorophosphate);
    assert!(valence_api::perceive_valence(
        &hexafluorophosphate,
        &mut hexafluorophosphate_perception,
        &Default::default(),
    )
    .is_ok());

    let mut bridged_hydride = kekule_core::topology::TopologyEditor::new();
    let mut hydride = charged_atom("H", -1);
    hydride = hydride.with_hydrogens(ImplicitHydrogens::Fixed(0));
    let hydrogen = bridged_hydride
        .add_atom(hydride)
        .expect("atom identifier capacity");
    let boron_a = bridged_hydride
        .add_atom(Atom::new(Element::from_symbol("B").expect("boron")))
        .expect("atom identifier capacity");
    let boron_b = bridged_hydride
        .add_atom(Atom::new(Element::from_symbol("B").expect("boron")))
        .expect("atom identifier capacity");
    bridged_hydride
        .add_bond(hydrogen, boron_a, BondOrder::Single)
        .expect("first hydride bond");
    bridged_hydride
        .add_bond(hydrogen, boron_b, BondOrder::Single)
        .expect("second hydride bond");
    let bridged_hydride = bridged_hydride.into_unchecked();
    let mut bridged_hydride_perception = Perception::empty(&bridged_hydride);
    assert!(valence_api::perceive_valence(
        &bridged_hydride,
        &mut bridged_hydride_perception,
        &Default::default(),
    )
    .is_ok());
}

#[test]
fn valence_supports_simple_pubchem_main_group_ions_and_salts() {
    for (symbol, charge, expected_inferred_hydrogens) in [
        ("H", 1, 0),
        ("H", -1, 0),
        ("Rb", 1, 0),
        ("Cs", 1, 0),
        ("Be", 2, 0),
        ("Al", 3, 0),
        ("Ga", 3, 0),
        ("Tl", 1, 0),
        ("U", 2, 0),
        ("Pb", 2, 0),
        ("S", -2, 0),
        ("Se", -2, 0),
    ] {
        let mut mol = kekule_core::topology::TopologyEditor::new();
        let atom_id = mol
            .add_atom(charged_atom(symbol, charge))
            .expect("atom identifier capacity");

        let mol = mol.into_unchecked();
        let mut perception = Perception::empty(&mol);
        let report = valence_api::perceive_valence(&mol, &mut perception, &Default::default());

        assert!(report.is_ok(), "{symbol}{charge:+} should be supported");
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom_id)),
            Some(expected_inferred_hydrogens),
            "{symbol}{charge:+} implicit hydrogens"
        );
    }

    for symbol in ["Ac", "Cf"] {
        let mut mol = kekule_core::topology::TopologyEditor::new();
        let atom_id = mol
            .add_atom(element_atom(symbol))
            .expect("atom identifier capacity");

        let mol = mol.into_unchecked();
        let mut perception = Perception::empty(&mol);
        let report = valence_api::perceive_valence(&mol, &mut perception, &Default::default());

        assert!(
            report.is_ok(),
            "isolated unsupported spectator {symbol} should be accepted"
        );
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom_id)),
            Some(0),
            "{symbol} implicit hydrogens"
        );
    }

    let mut mercury_cyanide = kekule_core::topology::TopologyEditor::new();
    let mercury = mercury_cyanide
        .add_atom(charged_atom("Hg", -2))
        .expect("atom identifier capacity");
    for _ in 0..4 {
        let carbon = mercury_cyanide
            .add_atom(element_atom("C"))
            .expect("atom identifier capacity");
        let nitrogen = mercury_cyanide
            .add_atom(element_atom("N"))
            .expect("atom identifier capacity");
        mercury_cyanide
            .add_bond(mercury, carbon, BondOrder::Single)
            .expect("mercury-carbon bond");
        mercury_cyanide
            .add_bond(carbon, nitrogen, BondOrder::Triple)
            .expect("cyanide bond");
    }
    let mercury_cyanide = mercury_cyanide.into_unchecked();
    let mut mercury_cyanide_perception = Perception::empty(&mercury_cyanide);
    let report = valence_api::perceive_valence(
        &mercury_cyanide,
        &mut mercury_cyanide_perception,
        &Default::default(),
    );
    assert!(report.is_ok(), "tetracyanomercurate should be supported");
    assert_eq!(
        mercury_cyanide_perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(mercury)),
        Some(0)
    );

    let mut covalent_aluminum = kekule_core::topology::TopologyEditor::new();
    let aluminum = covalent_aluminum
        .add_atom(element_atom("Al"))
        .expect("atom identifier capacity");
    for _ in 0..3 {
        let chlorine = covalent_aluminum
            .add_atom(element_atom("Cl"))
            .expect("atom identifier capacity");
        covalent_aluminum
            .add_bond(aluminum, chlorine, BondOrder::Single)
            .expect("bond");
    }

    let covalent_aluminum = covalent_aluminum.into_unchecked();
    let mut covalent_aluminum_perception = Perception::empty(&covalent_aluminum);
    let report = valence_api::perceive_valence(
        &covalent_aluminum,
        &mut covalent_aluminum_perception,
        &Default::default(),
    );

    assert!(
        report.is_ok(),
        "neutral trivalent aluminum should be supported"
    );
    assert_eq!(
        covalent_aluminum_perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(aluminum)),
        Some(0)
    );

    let mut neutral_magnesium = kekule_core::topology::TopologyEditor::new();
    let magnesium = neutral_magnesium
        .add_atom(element_atom("Mg"))
        .expect("atom identifier capacity");
    for _ in 0..2 {
        let chlorine = neutral_magnesium
            .add_atom(element_atom("Cl"))
            .expect("atom identifier capacity");
        neutral_magnesium
            .add_bond(magnesium, chlorine, BondOrder::Single)
            .expect("bond");
    }

    let neutral_magnesium = neutral_magnesium.into_unchecked();
    let mut neutral_magnesium_perception = Perception::empty(&neutral_magnesium);
    let report = valence_api::perceive_valence(
        &neutral_magnesium,
        &mut neutral_magnesium_perception,
        &Default::default(),
    );

    assert!(
        report.is_ok(),
        "neutral divalent magnesium should be supported"
    );
    assert_eq!(
        neutral_magnesium_perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(magnesium)),
        Some(0)
    );
}

/// The valence violations an error reports, or none.
fn violations(error: &ChemistryError) -> &[ValenceViolation] {
    match error.kind() {
        ChemistryErrorKind::InvalidValence(violations) => violations,
        _ => &[],
    }
}

#[test]
fn ring_membership_empty_and_linear_molecules_have_no_rings() {
    let empty = kekule_core::topology::TopologyEditor::new();
    let empty = empty.into_unchecked();
    let mut empty_perception = Perception::empty(&empty);
    rings_api::perceive_rings(
        &empty,
        &mut empty_perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let empty_membership = empty_perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();
    assert!(empty_membership.ring_atom_indices().next().is_none());
    assert!(empty_membership.ring_bond_indices().next().is_none());

    let mut chain = kekule_core::topology::TopologyEditor::new();
    let a = chain.add_atom(carbon()).expect("atom identifier capacity");
    let b = chain.add_atom(carbon()).expect("atom identifier capacity");
    let c = chain.add_atom(carbon()).expect("atom identifier capacity");
    let ab = chain
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");
    let bc = chain
        .add_bond(b, c, BondOrder::Single)
        .expect("bond should be valid");
    let chain = chain.into_unchecked();
    let mut chain_perception = Perception::empty(&chain);
    rings_api::perceive_rings(
        &chain,
        &mut chain_perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let chain_membership = chain_perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert!(!chain_membership.atom_in_ring(a));
    assert!(!chain_membership.atom_in_ring(b));
    assert!(!chain_membership.bond_in_ring(ab));
    assert!(!chain_membership.bond_in_ring(bc));
    assert!(chain_perception.rings().is_some());
}

#[test]
fn ring_membership_marks_triangle_atoms_and_bonds() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(
        &mol,
        &mut perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let membership = perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(
        sorted_atom_ids(membership.ring_atom_indices()),
        vec![a, b, c]
    );
    assert_eq!(
        sorted_bond_ids(membership.ring_bond_indices()),
        vec![ab, bc, ca]
    );
}

#[test]
fn ring_membership_excludes_tail_from_ring() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let tail = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");
    let tail_bond = mol.add_bond(c, tail, BondOrder::Single).expect("bond");

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(
        &mol,
        &mut perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let membership = perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(
        sorted_atom_ids(membership.ring_atom_indices()),
        vec![a, b, c]
    );
    assert_eq!(
        sorted_bond_ids(membership.ring_bond_indices()),
        vec![ab, bc, ca]
    );
    assert!(!membership.atom_in_ring(tail));
    assert!(!membership.bond_in_ring(tail_bond));
}

#[test]
fn ring_membership_handles_fused_rings_with_an_acyclic_tail() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let d = mol.add_atom(carbon()).expect("atom identifier capacity");
    let tail_a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let tail_b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");
    let cd = mol.add_bond(c, d, BondOrder::Single).expect("bond");
    let da = mol.add_bond(d, a, BondOrder::Single).expect("bond");
    let linker = mol
        .add_bond(d, tail_a, BondOrder::Single)
        .expect("tail linker");
    let bridge = mol
        .add_bond(tail_a, tail_b, BondOrder::Single)
        .expect("bond");

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(
        &mol,
        &mut perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let membership = perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(
        sorted_atom_ids(membership.ring_atom_indices()),
        vec![a, b, c, d]
    );
    assert_eq!(
        sorted_bond_ids(membership.ring_bond_indices()),
        vec![ab, bc, ca, cd, da]
    );
    assert!(!membership.bond_in_ring(linker));
    assert!(!membership.bond_in_ring(bridge));
}

#[test]
fn ring_membership_ignores_deleted_bonds() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");
    mol.remove_bond(ca).expect("bond should delete");

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(
        &mol,
        &mut perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let membership = perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();
    assert!(!membership.bond_in_ring(ab));
    assert!(!membership.bond_in_ring(bc));
    assert!(!membership.bond_in_ring(ca));
}

#[test]
fn default_perception_accepts_aromatic_source_localized_by_interpretation() {
    let molecule = read_smiles("c1ccccc1").expect("benzene should parse");

    let perception = Perception::perceive(&molecule)
        .expect("localized aromatic source should perceive directly");

    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
}

#[test]
fn default_perception_rolls_back_when_ring_perception_fails_after_valence() {
    const ATOM_COUNT: usize = 4_097;

    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let atoms = (0..ATOM_COUNT)
        .map(|_| {
            molecule
                .add_atom(carbon())
                .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for index in 0..ATOM_COUNT {
        molecule
            .add_bond(
                atoms[index],
                atoms[(index + 1) % ATOM_COUNT],
                BondOrder::Single,
            )
            .expect("large ring bond");
    }
    let molecule = molecule.into_unchecked();
    let original = molecule.clone();

    let error =
        Perception::perceive(&molecule).expect_err("default ring cycle-size limit must fail");

    assert!(
        error
            .to_string()
            .starts_with("Ring perception exceeded its "),
        "{error}"
    );
    assert!(matches!(
        error.kind(),
        kekule_chem::diagnostics::ChemistryErrorKind::Limit(limit)
            if *limit == LimitExceeded::new(Resource::RingSize, 4_096, ATOM_COUNT)
    ));
    assert_eq!(molecule, original);
}

#[test]
fn default_perceive_installs_only_valence_rings_and_aromaticity() {
    let molecule = read_smiles("CCO").expect("ethanol should parse");

    let perception = Perception::perceive(&molecule).expect("ethanol should perceive");

    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.rings().and_then(|rings| rings.basis()).is_some());
    assert!(perception.cip().is_none());
}

#[test]
fn perceive_rolls_back_failure_without_rewriting_canonical_representation() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let chlorine = graph
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let oxo = graph.add_atom(oxygen()).expect("atom identifier capacity");
    let hydroxyl = graph.add_atom(oxygen()).expect("atom identifier capacity");
    let carbon = graph.add_atom(carbon()).expect("atom identifier capacity");
    graph
        .add_bond(chlorine, oxo, BondOrder::Double)
        .expect("oxo bond");
    graph
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .expect("hydroxyl bond");
    graph
        .add_bond(chlorine, carbon, BondOrder::Single)
        .expect("connecting bond");
    for symbol in ["F", "F", "F", "F"] {
        let fluorine = graph
            .add_atom(element_atom(symbol))
            .expect("atom identifier capacity");
        graph
            .add_bond(carbon, fluorine, BondOrder::Single)
            .expect("pentavalent carbon bond");
    }
    let mut molecule = graph;
    molecule
        .canonicalize_fixture()
        .expect("fixture canonicalization should succeed");
    let molecule = molecule.into_unchecked();
    let before = molecule.clone();

    let error = Perception::perceive(&molecule)
        .expect_err("default perception should reject pentavalent carbon");

    assert!(
        error.to_string().starts_with("Cannot perceive valence"),
        "{error}"
    );
    assert_eq!(molecule, before);
}

#[test]
fn aromaticity_rejects_ring_atom_above_rdkit_default_valence() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["P", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    let methyl = crate::support::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    crate::support::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], methyl, BondOrder::Single)
            .expect("phosphorus substituent bond");
    });

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("hypervalent phosphorus ring should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
    assert!(!aromatic_atom(&perception, methyl));
}

#[test]
fn aromaticity_applies_rdkit_radical_candidate_rules() {
    let (mut neutral_carbon_radical, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::support::edit(&mut neutral_carbon_radical, |editor| {
        editor
            .atom_mut(atoms[0])
            .expect("ring atom exists")
            .set_radical(AtomRadical::new(1, Some(2)));
    });

    let mut neutral_carbon_radical_perception = Perception::empty(&neutral_carbon_radical);
    aromaticity_api::perceive_aromaticity(
        &neutral_carbon_radical,
        &mut neutral_carbon_radical_perception,
        &AromaticityOptions::default(),
    )
    .expect("neutral carbon radical ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&neutral_carbon_radical_perception, *atom)));

    let (mut oxygen_radical, atoms, _) = ring_molecule(
        &["O", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::support::edit(&mut oxygen_radical, |editor| {
        editor
            .atom_mut(atoms[0])
            .expect("ring atom exists")
            .set_radical(AtomRadical::new(1, Some(2)));
    });

    let mut oxygen_radical_perception = Perception::empty(&oxygen_radical);
    aromaticity_api::perceive_aromaticity(
        &oxygen_radical,
        &mut oxygen_radical_perception,
        &AromaticityOptions::default(),
    )
    .expect("heteroatom radical ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&oxygen_radical_perception, *atom)));

    let (mut charged_carbon_radical, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::support::edit(&mut charged_carbon_radical, |editor| {
        let mut atom = editor.atom_mut(atoms[0]).expect("ring atom exists");
        atom.set_formal_charge(1);
        atom.set_radical(AtomRadical::new(1, Some(2)));
    });

    let mut charged_carbon_radical_perception = Perception::empty(&charged_carbon_radical);
    aromaticity_api::perceive_aromaticity(
        &charged_carbon_radical,
        &mut charged_carbon_radical_perception,
        &AromaticityOptions::default(),
    )
    .expect("charged carbon radical ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&charged_carbon_radical_perception, *atom)));
}

#[test]
fn aromaticity_rejects_tetracoordinate_ring_atom_candidate() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["N", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::support::edit(&mut mol, |editor| {
        editor
            .atom_mut(atoms[0])
            .expect("ring atom exists")
            .set_formal_charge(1);
    });
    let methyl_a = crate::support::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    let methyl_b = crate::support::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    crate::support::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], methyl_a, BondOrder::Single)
            .expect("first substituent bond");
    });
    crate::support::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], methyl_b, BondOrder::Single)
            .expect("second substituent bond");
    });

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("tetracoordinate ring atom should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
}

#[test]
fn aromaticity_marks_azulene_whole_including_its_fusion_bond() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let atoms = (0..10)
        .map(|_| mol.add_atom(carbon()).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    let orders = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
    ];
    let mut perimeter_bonds = Vec::new();
    for index in 0..7 {
        perimeter_bonds.push(
            mol.add_bond(atoms[index], atoms[index + 1], orders[index])
                .expect("perimeter bond"),
        );
    }
    let shared = mol
        .add_bond(atoms[7], atoms[3], BondOrder::Single)
        .expect("fused shared bond");
    perimeter_bonds.push(
        mol.add_bond(atoms[7], atoms[8], BondOrder::Single)
            .expect("perimeter bond"),
    );
    perimeter_bonds.push(
        mol.add_bond(atoms[8], atoms[9], BondOrder::Double)
            .expect("perimeter bond"),
    );
    perimeter_bonds.push(
        mol.add_bond(atoms[9], atoms[0], BondOrder::Single)
            .expect("perimeter bond"),
    );

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("azulene-like fused system should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&perception, *atom)));
    assert!(perimeter_bonds
        .iter()
        .all(|bond| aromatic_bond(&perception, *bond)));
    // The rings are aromatic only together; their fusion bond is aromatic
    // with them (RDKit leaves it out).
    assert!(aromatic_bond(&perception, shared));
}

#[test]
fn aromaticity_keeps_aromatic_heteroring_bond_shared_with_saturated_ring() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let c0 = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c1 = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c2 = mol.add_atom(carbon()).expect("atom identifier capacity");
    let n3 = mol
        .add_atom(Atom::new(
            Element::from_symbol("N").expect("nitrogen should be available"),
        ))
        .expect("atom identifier capacity");
    let n4 = mol
        .add_atom(Atom::new(
            Element::from_symbol("N").expect("nitrogen should be available"),
        ))
        .expect("atom identifier capacity");
    let saturated_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let saturated_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let saturated_c = mol.add_atom(carbon()).expect("atom identifier capacity");

    let aromatic_bonds = [
        mol.add_bond(c0, c1, BondOrder::Double)
            .expect("aromatic ring bond"),
        mol.add_bond(c1, c2, BondOrder::Single)
            .expect("shared fused bond"),
        mol.add_bond(c2, n3, BondOrder::Double)
            .expect("aromatic ring bond"),
        mol.add_bond(n3, n4, BondOrder::Single)
            .expect("aromatic ring bond"),
        mol.add_bond(n4, c0, BondOrder::Single)
            .expect("aromatic ring bond"),
    ];
    let saturated_bonds = [
        mol.add_bond(c1, saturated_a, BondOrder::Single)
            .expect("saturated ring bond"),
        mol.add_bond(saturated_a, saturated_b, BondOrder::Single)
            .expect("saturated ring bond"),
        mol.add_bond(saturated_b, saturated_c, BondOrder::Single)
            .expect("saturated ring bond"),
        mol.add_bond(saturated_c, c2, BondOrder::Single)
            .expect("saturated ring bond"),
    ];

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("fused heteroaromatic ring should be supported");

    for bond_id in aromatic_bonds {
        assert!(
            aromatic_bond(&perception, bond_id),
            "aromatic ring bond {bond_id} should be aromatic"
        );
    }
    for bond_id in saturated_bonds {
        assert!(
            !aromatic_bond(&perception, bond_id),
            "saturated fused-neighbor bond {bond_id} should stay aliphatic"
        );
    }
}

#[test]
fn aromaticity_preserves_anionic_carbon_donor_with_explicit_hydrogen_bond() {
    let (mut mol, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    for atom_id in &atoms {
        crate::support::edit(&mut mol, |editor| {
            editor
                .atom_mut(*atom_id)
                .expect("ring atom exists")
                .set_formal_charge(-1);
        });
    }
    let hydrogen = crate::support::edit(&mut mol, |editor| {
        editor
            .add_atom(Atom::new(
                Element::from_symbol("H").expect("hydrogen should be available"),
            ))
            .expect("atom identifier capacity")
    });
    crate::support::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], hydrogen, BondOrder::Single)
            .expect("explicit hydrogen bond should be valid");
    });

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("cyclopentadienyl anion should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&perception, *atom)));
    assert!(!aromatic_atom(&perception, hydrogen));
}

#[test]
fn aromaticity_uses_ring_membership_not_acyclic_double_bonds() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(a, b, BondOrder::Double).expect("bond");
    mol.add_bond(b, c, BondOrder::Single).expect("bond");

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("acyclic molecule should be supported");

    assert!(!aromatic_atom(&perception, a));
    assert!(!aromatic_bond(&perception, BondIndex::new(0)));
}
