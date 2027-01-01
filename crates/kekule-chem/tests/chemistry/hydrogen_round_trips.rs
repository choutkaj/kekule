//! Hydrogen materialization and collapse: stereo carriers and groups across
//! the round trip, and transactions that fail.

use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::hydrogens::AddHydrogensOptions;
use kekule_chem::perception::valence as valence_api;
use kekule_chem::perception::Perception;
use kekule_chem::perception::PerceptionStep;
use kekule_chem::{
    smiles as smiles_api,
    stereo::cip::{CipAssignmentReport, CipSkipped, CipSkippedReason},
};
use kekule_core::hydrogens::RetainedHydrogenReason;
use kekule_core::molecule::{Atom, Element};
use kekule_core::properties::PropertyValue;
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;
use kekule_core::{
    molecule::{BondOrder, ImplicitHydrogens},
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
        StereoGroup, StereoGroupKind,
    },
};

use crate::support::read_smiles;
use kekule_core::hydrogens::AddedHydrogenOrigin;
use kekule_core::topology::AtomIndex;
use std::num::{NonZeroU16, NonZeroU32};

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

fn perceived_smiles(input: &str) -> (Topology, Perception) {
    let molecule = read_smiles(input).expect("SMILES should parse");
    let perception = perceive(&molecule).expect("molecule should perceive");
    (molecule, perception)
}

#[test]
fn hydrogen_collapse_keeps_all_tetrahedral_centers_complete_during_remapping() {
    let (mut molecule, mut perception) = perceived_smiles("F[C@H](Cl)[C@H](F)Cl");
    let expected = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .unwrap()
        .assigned;
    molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
        .unwrap()
        .topology;
    let ids = molecule.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(ids.len(), 2);
    let mut editor = molecule.into_editor();
    let group = editor
        .add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Relative,
            members: ids.clone(),
        })
        .unwrap();
    molecule = editor.finish().unwrap().0;
    let perception = perceive(&molecule).unwrap();
    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception).unwrap();
    molecule = rewrite.topology;
    assert_eq!(rewrite.report.removed.len(), 2);
    assert_eq!(molecule.stereo_element_ids().collect::<Vec<_>>(), ids);
    assert_eq!(molecule.stereo_group(group).unwrap().members, ids);
    for (_, element) in molecule.stereo_elements() {
        let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
            unreachable!()
        };
        assert!(stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen));
    }
    let mut perception = perceive(&molecule).unwrap();
    assert_eq!(
        kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
            .unwrap()
            .assigned,
        expected
    );
}

#[test]
fn add_hydrogens_fails_for_missing_perception_and_resource_limits() {
    let unperceived = read_smiles("C").expect("methane");
    let unperceived_perception = Perception::empty(&unperceived);
    let error = kekule_chem::hydrogens::add_hydrogens(&unperceived, &unperceived_perception)
        .expect_err("inferred counts need valence");
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::MissingPerception(PerceptionStep::Valence)
    );
    assert_eq!(
        error.to_string(),
        "Hydrogen counts are not perceived. Perceive valence first."
    );

    let (perceived, perceived_perception) = perceived_smiles("C");
    let options = AddHydrogensOptions {
        max_added_hydrogens: 3,
        ..AddHydrogensOptions::default()
    };
    let error =
        kekule_chem::hydrogens::add_hydrogens_with(&perceived, &perceived_perception, &options)
            .expect_err("four hydrogens exceed a limit of three");
    let limit = kekule_core::diagnostics::LimitExceeded::new(
        kekule_core::diagnostics::Resource::Hydrogens,
        3,
        4,
    );
    assert_eq!(error.kind(), &ChemistryErrorKind::Limit(limit));
    assert_eq!(
        error.to_string(),
        format!("Adding hydrogens exceeded its {}.", limit.describe())
    );
}

#[test]
fn add_and_remove_hydrogens_round_trip_methane_semantics() {
    let (mut molecule, perception) = perceived_smiles("C");
    let carbon = molecule.atom_indices().next().expect("carbon");
    let rewrite =
        kekule_chem::hydrogens::add_hydrogens(&molecule, &perception).expect("add hydrogens");
    molecule = rewrite.topology;
    let added = rewrite.report;
    let perception = perceive(&molecule).expect("re-perceive explicit methane");

    let rewrite =
        kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception).expect("remove hydrogens");
    molecule = rewrite.topology;
    let removed = rewrite.report;

    assert_eq!(removed.removed.len(), 4);
    assert!(removed.retained.is_empty());
    assert_eq!(molecule.atom_count(), 1);
    assert_eq!(molecule.bond_count(), 0);
    assert_eq!(removed.adjustments.len(), 1);
    assert_eq!(removed.adjustments[0].parent, carbon);
    assert_eq!(removed.adjustments[0].implicit_hydrogens, 4);
    assert_eq!(
        removed.adjustments[0].hydrogens,
        ImplicitHydrogens::Inferred
    );
    assert!(added
        .added
        .iter()
        .all(|entry| molecule.atom(entry.hydrogen).is_none()));
    let perception = perceive(&molecule).expect("re-perceive collapsed methane");
    assert_eq!(
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::canonical(),
        )
        .expect("canonical"),
        "C"
    );
}

#[test]
fn hydrogen_materialization_and_collapse_preserve_tetrahedral_stereo_carriers() {
    let (mut molecule, perception) = perceived_smiles("F[C@H](Cl)Br");
    let (element_id, before) = molecule
        .stereo_elements()
        .next()
        .map(|(id, element)| (id, element.clone()))
        .expect("tetrahedral stereo");
    let center = match &before.kind {
        StereoElementKind::Tetrahedral(stereo) => stereo.center,
        _ => panic!("expected tetrahedral stereo"),
    };

    let rewrite = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
        .expect("materialize hydrogen");
    molecule = rewrite.topology;
    let added = rewrite.report;
    let hydrogen = added
        .added
        .iter()
        .find(|entry| entry.parent == center)
        .expect("center hydrogen")
        .hydrogen;
    match &molecule
        .stereo_element(element_id)
        .expect("stereo after addition")
        .kind
    {
        StereoElementKind::Tetrahedral(stereo) => {
            assert!(stereo.carriers.contains(&StereoCarrier::Atom(hydrogen)));
        }
        _ => panic!("expected tetrahedral stereo"),
    }
    let perception = perceive(&molecule).expect("re-perceive explicit hydrogen");

    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .expect("collapse hydrogen");
    molecule = rewrite.topology;
    let removed = rewrite.report;
    assert_eq!(removed.adjustments[0].implicit_hydrogens, 1);
    assert_eq!(
        removed.adjustments[0].hydrogens,
        ImplicitHydrogens::Fixed(1)
    );
    match &molecule
        .stereo_element(element_id)
        .expect("stereo after removal")
        .kind
    {
        StereoElementKind::Tetrahedral(stereo) => {
            assert!(stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen));
        }
        _ => panic!("expected tetrahedral stereo"),
    }
}

#[test]
fn hydrogen_collapse_retains_a_double_bond_reference_beside_another_hydrogen() {
    // On a terminal =CH2 the reference is one of two equivalent hydrogens.
    // An implicit reference there names neither: CIP could not rank it and
    // materialization rejected it, so the reference stays a graph atom.
    // A toy molecule belongs here, not in a fixture; the external JDQ443 and
    // Sotorasib 3D records cover this through the hydrogen round-trip
    // invariant. Reference: RDKit 2026.03.3 FindPotentialStereo and
    // rdCIPLabeler find no stereo on this C=C before or after collapse
    // (F/C([H])=C(/[H])[H], F/C([H])=C/[H] and F/C=C/[H]).
    for sibling_is_explicit in [true, false] {
        let mut editor = TopologyEditor::new();
        let fluorine = editor.add_atom(element_atom("F")).unwrap();
        let left = editor.add_atom(carbon()).unwrap();
        let right = editor.add_atom(carbon()).unwrap();
        let left_hydrogen = editor.add_atom(element_atom("H")).unwrap();
        let reference = editor.add_atom(element_atom("H")).unwrap();
        editor.add_bond(fluorine, left, BondOrder::Single).unwrap();
        let bond = editor.add_bond(left, right, BondOrder::Double).unwrap();
        editor
            .add_bond(left, left_hydrogen, BondOrder::Single)
            .unwrap();
        editor
            .add_bond(right, reference, BondOrder::Single)
            .unwrap();
        if sibling_is_explicit {
            let sibling = editor.add_atom(element_atom("H")).unwrap();
            editor.add_bond(right, sibling, BondOrder::Single).unwrap();
        }
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond,
                    left,
                    right,
                    left_carrier: StereoCarrier::Atom(fluorine),
                    right_carrier: StereoCarrier::Atom(reference),
                    orientation: Some(DoubleBondOrientation::Opposite),
                },
            )))
            .unwrap();
        let mut molecule = editor.finish().unwrap().0;
        let mut perception = perceive(&molecule).unwrap();
        let id = molecule.stereo_element_ids().next().unwrap();
        let nonstereogenic = Ok(CipAssignmentReport {
            assigned: Vec::new(),
            skipped: vec![CipSkipped {
                element: id,
                reason: CipSkippedReason::NotStereogenic,
            }],
            unranked: Vec::new(),
        });
        assert_eq!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception),
            nonstereogenic
        );

        let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception).unwrap();
        molecule = rewrite.topology;
        let report = rewrite.report;

        assert_eq!(
            report
                .retained
                .iter()
                .map(|entry| (entry.hydrogen, entry.reason))
                .collect::<Vec<_>>(),
            vec![(reference, RetainedHydrogenReason::UnsupportedStereoRole)],
            "sibling_is_explicit: {sibling_is_explicit}"
        );
        let ids = &rewrite.edit_map;
        let StereoElementKind::DoubleBond(stereo) = &molecule
            .stereo_elements()
            .next()
            .expect("stereo survives")
            .1
            .kind
        else {
            unreachable!()
        };
        assert_eq!(
            stereo.right_carrier,
            StereoCarrier::Atom(ids.atom(reference).unwrap())
        );
        assert_eq!(stereo.orientation, Some(DoubleBondOrientation::Opposite));
        let mut perception = perceive(&molecule).unwrap();
        assert_eq!(
            perception.implicit_hydrogens(ids.atom(right).unwrap()),
            Some(1)
        );
        assert_eq!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception),
            nonstereogenic
        );
        let rewrite = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception).unwrap();
        assert_eq!(rewrite.report.added.len(), 2);
    }
}

#[test]
fn hydrogen_collapse_preserves_a_double_bond_with_only_hydrogen_references() {
    let (mut molecule, _) = perceived_smiles("[H]/N=N/[H]");
    let id = molecule.stereo_element_ids().next().unwrap();
    let mut editor = molecule.into_editor();
    let group = editor
        .add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Relative,
            members: vec![id],
        })
        .unwrap();
    molecule = editor.finish().unwrap().0;
    let perception = perceive(&molecule).unwrap();
    let before = molecule.stereo_elements().next().unwrap().1.clone();
    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception).unwrap();
    molecule = rewrite.topology;
    assert_eq!(rewrite.report.removed.len(), 2);
    let element = molecule
        .stereo_elements()
        .next()
        .expect("diazene stereo survives hydrogen collapse")
        .1;
    let StereoElementKind::DoubleBond(stereo) = &element.kind else {
        unreachable!()
    };
    assert_eq!(stereo.left_carrier, StereoCarrier::ImplicitHydrogen);
    assert_eq!(stereo.right_carrier, StereoCarrier::ImplicitHydrogen);
    let StereoElementKind::DoubleBond(original) = &before.kind else {
        unreachable!()
    };
    assert_eq!(stereo.orientation, original.orientation);
    assert_eq!(element.group(), Some(group));
    assert_eq!(molecule.stereo_group(group).unwrap().members, vec![id]);

    let perception = perceive(&molecule).unwrap();
    molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
        .unwrap()
        .topology;
    let restored = molecule.stereo_elements().next().unwrap().1;
    let StereoElementKind::DoubleBond(stereo) = &restored.kind else {
        unreachable!()
    };
    assert!(matches!(stereo.left_carrier, StereoCarrier::Atom(_)));
    assert!(matches!(stereo.right_carrier, StereoCarrier::Atom(_)));
    assert_eq!(stereo.orientation, original.orientation);
}

#[test]
fn add_hydrogens_materializes_perceived_counts() {
    let (mut molecule, perception) = perceived_smiles("C");
    let carbon = molecule.atom_indices().next().expect("carbon");
    assert_eq!(perception.implicit_hydrogens(carbon), Some(4));

    let rewrite = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
        .expect("materialize hydrogens");
    molecule = rewrite.topology;
    let report = rewrite.report;

    assert_eq!(report.added.len(), 4);
    assert!(report
        .added
        .iter()
        .all(|entry| entry.parent == carbon && entry.origin == AddedHydrogenOrigin::Inferred));
    assert_eq!(molecule.atom_count(), 5);
    assert_eq!(molecule.bond_count(), 4);
    for entry in &report.added {
        assert_eq!(
            molecule
                .atom(entry.hydrogen)
                .expect("added hydrogen")
                .element()
                .symbol(),
            "H"
        );
        assert_eq!(
            molecule
                .neighbors(entry.hydrogen)
                .expect("hydrogen neighbor")
                .collect::<Vec<_>>(),
            vec![carbon]
        );
    }
}

#[test]
fn added_hydrogens_use_ordinary_atom_defaults_and_do_not_expand_again() {
    for source in ["C", "N", "O", "[NH4+]", "c1cc[nH]c1", "[CH3]"] {
        for scope in [
            kekule_chem::hydrogens::AddHydrogensScope::All,
            kekule_chem::hydrogens::AddHydrogensScope::FixedOnly,
        ] {
            let (mut molecule, perception) = perceived_smiles(source);
            let declarations = molecule
                .atoms()
                .map(|(id, atom)| (id, atom.hydrogens()))
                .collect::<Vec<_>>();
            let options = AddHydrogensOptions {
                scope,
                ..AddHydrogensOptions::default()
            };
            let rewrite =
                kekule_chem::hydrogens::add_hydrogens_with(&molecule, &perception, &options)
                    .unwrap();
            molecule = rewrite.topology;
            let added = rewrite.report;
            for entry in &added.added {
                let atom = molecule.atom(entry.hydrogen).unwrap();
                assert_eq!(atom.hydrogens(), ImplicitHydrogens::default(), "{source}");
                assert_eq!(molecule.neighbors(entry.hydrogen).unwrap().count(), 1);
            }
            for (id, declaration) in declarations {
                let expected = match declaration {
                    ImplicitHydrogens::Fixed(_) => ImplicitHydrogens::Fixed(0),
                    ImplicitHydrogens::Inferred => ImplicitHydrogens::Inferred,
                };
                assert_eq!(molecule.atom(id).unwrap().hydrogens(), expected, "{source}");
            }
            let perception = perceive(&molecule).unwrap();
            for entry in &added.added {
                assert_eq!(perception.implicit_hydrogens(entry.hydrogen), Some(0));
            }
            let atom_count = molecule.atom_count();
            let bond_count = molecule.bond_count();
            let rewrite =
                kekule_chem::hydrogens::add_hydrogens_with(&molecule, &perception, &options)
                    .unwrap();
            molecule = rewrite.topology;
            assert!(rewrite.report.added.is_empty());
            assert_eq!(molecule.atom_count(), atom_count);
            assert_eq!(molecule.bond_count(), bond_count);
        }
    }
}

#[test]
fn fixed_only_materializes_bracket_counts_without_inferred_hydrogens() {
    let (mut molecule, perception) = perceived_smiles("[CH3]");
    let carbon = molecule.atom_indices().next().expect("carbon");
    let rewrite = kekule_chem::hydrogens::add_hydrogens_with(
        &molecule,
        &perception,
        &AddHydrogensOptions {
            scope: kekule_chem::hydrogens::AddHydrogensScope::FixedOnly,
            ..AddHydrogensOptions::default()
        },
    )
    .expect("materialize fixed count");
    molecule = rewrite.topology;
    let report = rewrite.report;

    assert_eq!(report.added.len(), 3);
    assert!(report
        .added
        .iter()
        .all(|entry| entry.origin == AddedHydrogenOrigin::Fixed));
    assert_eq!(
        molecule.atom(carbon).expect("carbon").hydrogens(),
        ImplicitHydrogens::Fixed(0)
    );

    let perception = perceive(&molecule).expect("materialized fixed hydrogens perceive");
    molecule = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .expect("fixed graph hydrogens collapse")
        .topology;
    assert_eq!(
        molecule.atom(carbon).expect("carbon").hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
}

#[test]
fn fixed_only_leaves_inferred_counts_implicit_without_perception() {
    let mut molecule = read_smiles("[CH3]C").expect("ethane parses");
    let (fixed, inferred) = (AtomIndex::new(0), AtomIndex::new(1));
    let perception = Perception::empty(&molecule);

    let rewrite = kekule_chem::hydrogens::add_hydrogens_with(
        &molecule,
        &perception,
        &AddHydrogensOptions {
            scope: kekule_chem::hydrogens::AddHydrogensScope::FixedOnly,
            ..AddHydrogensOptions::default()
        },
    )
    .expect("fixed count materializes without perception");
    molecule = rewrite.topology;
    let report = rewrite.report;

    assert_eq!(
        report
            .added
            .iter()
            .map(|entry| (entry.parent, entry.origin))
            .collect::<Vec<_>>(),
        vec![(fixed, AddedHydrogenOrigin::Fixed); 3]
    );
    assert_eq!(
        molecule.atom(fixed).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(0)
    );
    assert_eq!(
        molecule.atom(inferred).unwrap().hydrogens(),
        ImplicitHydrogens::Inferred
    );
    let perception = perceive(&molecule).expect("partially materialized ethane perceives");
    assert_eq!(molecule.explicit_hydrogens(fixed), Some(3));
    assert_eq!(perception.implicit_hydrogens(fixed), Some(0));
    assert_eq!(molecule.explicit_hydrogens(inferred), Some(0));
    assert_eq!(perception.implicit_hydrogens(inferred), Some(3));
}

#[test]
fn remove_hydrogens_preserves_aromatic_bracket_hydrogen_counts() {
    let (mut molecule, perception) = perceived_smiles("c1cc[nH]c1");
    let nitrogen = molecule
        .atoms()
        .find_map(|(id, atom)| (atom.element().symbol() == "N").then_some(id))
        .expect("nitrogen");
    let rewrite = kekule_chem::hydrogens::add_hydrogens_with(
        &molecule,
        &perception,
        &AddHydrogensOptions {
            scope: kekule_chem::hydrogens::AddHydrogensScope::FixedOnly,
            ..AddHydrogensOptions::default()
        },
    )
    .expect("materialize bracket hydrogen");
    molecule = rewrite.topology;
    let added = rewrite.report;
    assert_eq!(added.added.len(), 1);
    assert_eq!(added.added[0].parent, nitrogen);
    let perception = perceive(&molecule).expect("re-perceive explicit pyrrole");

    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .expect("collapse hydrogen");
    molecule = rewrite.topology;
    let removed = rewrite.report;

    assert_eq!(removed.removed.len(), 1);
    assert_eq!(removed.adjustments[0].parent, nitrogen);
    assert_eq!(removed.adjustments[0].implicit_hydrogens, 1);
    assert_eq!(
        removed.adjustments[0].hydrogens,
        ImplicitHydrogens::Fixed(1)
    );
    assert_eq!(
        molecule.atom(nitrogen).expect("nitrogen").hydrogens(),
        ImplicitHydrogens::Fixed(1)
    );
}

#[test]
fn hydrogen_collapse_fixes_counts_that_inference_cannot_reproduce() {
    // Inference assigns no hydrogens to these metals and only the lowest
    // allowed valence to S and P (SH2, PH3), so keeping inference would drop
    // hydrogens. Each expected count is the input's own graph-hydrogen count.
    for (symbol, count) in [("Ir", 1), ("Mo", 2), ("S", 4), ("P", 5)] {
        let mut editor = TopologyEditor::new();
        let parent = editor.add_atom(element_atom(symbol)).unwrap();
        for _ in 0..count {
            let hydrogen = editor.add_atom(element_atom("H")).unwrap();
            editor
                .add_bond(parent, hydrogen, BondOrder::Single)
                .unwrap();
        }
        let mut molecule = editor.finish().unwrap().0;
        let perception = perceive(&molecule).unwrap();
        assert_eq!(perception.implicit_hydrogens(parent), Some(0), "{symbol}");
        let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception).unwrap();
        molecule = rewrite.topology;
        let report = rewrite.report;
        assert_eq!(report.removed.len(), count, "{symbol}");
        assert_eq!(
            report.adjustments[0].hydrogens,
            ImplicitHydrogens::Fixed(count as u8),
            "{symbol}"
        );
        assert_eq!(molecule.atom_count(), 1);
        assert_eq!(
            molecule.atom(parent).unwrap().hydrogens(),
            ImplicitHydrogens::Fixed(count as u8)
        );
        let perception = perceive(&molecule).unwrap();
        assert_eq!(perception.implicit_hydrogens(parent), Some(count));
        let rewrite = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception).unwrap();
        molecule = rewrite.topology;
        assert_eq!(rewrite.report.added.len(), count);
        assert_eq!(molecule.atom_count(), count + 1);
        assert_eq!(molecule.bond_count(), count);
    }
}

#[test]
fn remove_hydrogens_reports_lossy_hydrogens_as_retained() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let first_carbon = graph.add_atom(carbon()).expect("atom identifier capacity");

    let mut isotope = element_atom("H");
    isotope = isotope.with_isotope(NonZeroU16::new(2));
    let isotope = graph.add_atom(isotope).expect("atom identifier capacity");
    graph
        .add_bond(first_carbon, isotope, BondOrder::Single)
        .expect("isotope bond");

    let second_carbon = graph.add_atom(carbon()).expect("atom identifier capacity");
    let mut mapped = element_atom("H");
    mapped = mapped.with_atom_map(NonZeroU32::new(7));
    let mapped = graph.add_atom(mapped).expect("atom identifier capacity");
    graph
        .add_bond(second_carbon, mapped, BondOrder::Single)
        .expect("mapped bond");

    let third_carbon = graph.add_atom(carbon()).expect("atom identifier capacity");
    let property_hydrogen = graph
        .add_atom(element_atom("H"))
        .expect("atom identifier capacity");
    graph
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("source"),
            property_hydrogen,
            Some(PropertyValue::String("kept".into())),
        )
        .unwrap();
    graph
        .add_bond(third_carbon, property_hydrogen, BondOrder::Single)
        .expect("property bond");
    graph
        .add_bond(first_carbon, second_carbon, BondOrder::Single)
        .expect("first carbon link");
    graph
        .add_bond(second_carbon, third_carbon, BondOrder::Single)
        .expect("second carbon link");

    let molecule = graph.into_unchecked();
    let mut perception = Perception::empty(&molecule);
    let _ = valence_api::perceive_valence(&molecule, &mut perception, &Default::default());
    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .expect("conservative removal");
    let report = rewrite.report;

    assert!(report.removed.is_empty());
    assert_eq!(
        report
            .retained
            .iter()
            .map(|entry| (entry.hydrogen, entry.reason))
            .collect::<Vec<_>>(),
        vec![
            (isotope, RetainedHydrogenReason::Isotopic),
            (mapped, RetainedHydrogenReason::Mapped),
            (property_hydrogen, RetainedHydrogenReason::AtomProperties),
        ]
    );
}

#[test]
fn remove_hydrogens_preserves_double_bond_stereo_carriers() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let left = graph.add_atom(carbon()).expect("atom identifier capacity");
    let right = graph.add_atom(carbon()).expect("atom identifier capacity");
    let double_bond = graph
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    let hydrogen = graph
        .add_atom(element_atom("H"))
        .expect("atom identifier capacity");
    graph
        .add_bond(left, hydrogen, BondOrder::Single)
        .expect("hydrogen bond");
    let fluorine = graph
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    graph
        .add_bond(left, fluorine, BondOrder::Single)
        .expect("fluorine bond");
    let chlorine = graph
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    graph
        .add_bond(right, chlorine, BondOrder::Single)
        .expect("chlorine bond");
    let bromine = graph
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    graph
        .add_bond(right, bromine, BondOrder::Single)
        .expect("bromine bond");
    let mut graph = graph.into_unchecked();
    crate::support::edit(&mut graph, |editor| {
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond: double_bond,
                    left,
                    right,
                    left_carrier: StereoCarrier::Atom(hydrogen),
                    right_carrier: StereoCarrier::Atom(chlorine),
                    orientation: Some(DoubleBondOrientation::Opposite),
                },
            )))
            .expect("double-bond stereo")
    });
    let mut perception = Perception::empty(&graph);
    let _ = valence_api::perceive_valence(&graph, &mut perception, &Default::default());
    let mut molecule = graph;

    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .expect("collapse hydrogen");
    molecule = rewrite.topology;
    let report = rewrite.report;

    assert_eq!(report.removed[0].hydrogen, hydrogen);
    assert_eq!(report.adjustments[0].implicit_hydrogens, 1);
    assert_eq!(report.adjustments[0].hydrogens, ImplicitHydrogens::Inferred);
    // Atoms after the removed hydrogen are renumbered densely.
    let ids = &rewrite.edit_map;
    assert_eq!(ids.atom(hydrogen), None);
    assert_eq!(ids.atom(fluorine), Some(hydrogen));
    match &molecule
        .stereo_elements()
        .next()
        .expect("stereo survives")
        .1
        .kind
    {
        StereoElementKind::DoubleBond(stereo) => {
            assert_eq!(
                stereo.left_carrier,
                StereoCarrier::Atom(ids.atom(fluorine).unwrap())
            );
            assert_eq!(
                stereo.right_carrier,
                StereoCarrier::Atom(ids.atom(chlorine).unwrap())
            );
            assert_eq!(stereo.orientation, Some(DoubleBondOrientation::Together));
        }
        _ => panic!("expected double-bond stereo"),
    };
}
