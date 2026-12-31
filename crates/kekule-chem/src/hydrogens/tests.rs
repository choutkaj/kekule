use crate::diagnostics::ChemistryErrorKind;
use crate::hydrogens::AddHydrogensOptions;
use crate::perception::Perception;
use crate::perception::{valence as valence_api, valence::ValenceOptions};
use crate::test_fixtures::{carbon, element_atom, perceive, read_smiles};
use kekule_core::hydrogens::{AddedHydrogenOrigin, RetainedHydrogenReason};
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;
use kekule_core::{
    molecule::{BondOrder, ImplicitHydrogens},
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
        StereoGroup, StereoGroupKind,
    },
};
use std::num::{NonZeroU16, NonZeroU32};

fn perceived_smiles(input: &str) -> (Topology, Perception) {
    let molecule = read_smiles(input).expect("SMILES should parse");
    let perception = perceive(&molecule).expect("molecule should perceive");
    (molecule, perception)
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
    assert_eq!(
        crate::hydrogens::remove_hydrogens(&mut molecule, &perception)
            .unwrap()
            .removed
            .len(),
        2
    );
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
    crate::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default()).unwrap();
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
    let carbon = molecule.atom_ids().next().expect("carbon");
    assert_eq!(perception.implicit_hydrogens(&molecule, carbon), Some(4));

    let report = crate::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
        .expect("materialize hydrogens");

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
            crate::hydrogens::AddHydrogensScope::All,
            crate::hydrogens::AddHydrogensScope::FixedOnly,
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
            let added =
                crate::hydrogens::add_hydrogens(&mut molecule, &perception, options).unwrap();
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
                assert_eq!(
                    perception.implicit_hydrogens(&molecule, entry.hydrogen),
                    Some(0)
                );
            }
            let atom_count = molecule.atom_count();
            let bond_count = molecule.bond_count();
            assert!(
                crate::hydrogens::add_hydrogens(&mut molecule, &perception, options)
                    .unwrap()
                    .added
                    .is_empty()
            );
            assert_eq!(molecule.atom_count(), atom_count);
            assert_eq!(molecule.bond_count(), bond_count);
        }
    }
}

#[test]
fn fixed_only_materializes_bracket_counts_without_inferred_hydrogens() {
    let (mut molecule, perception) = perceived_smiles("[CH3]");
    let carbon = molecule.atom_ids().next().expect("carbon");
    let report = crate::hydrogens::add_hydrogens(
        &mut molecule,
        &perception,
        AddHydrogensOptions {
            scope: crate::hydrogens::AddHydrogensScope::FixedOnly,
            ..AddHydrogensOptions::default()
        },
    )
    .expect("materialize fixed count");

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
    crate::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect("fixed graph hydrogens collapse");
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

    let report = crate::hydrogens::add_hydrogens(
        &mut molecule,
        &perception,
        AddHydrogensOptions {
            scope: crate::hydrogens::AddHydrogensScope::FixedOnly,
            ..AddHydrogensOptions::default()
        },
    )
    .expect("fixed count materializes without perception");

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
    assert_eq!(perception.implicit_hydrogens(&molecule, fixed), Some(0));
    assert_eq!(molecule.explicit_hydrogens(inferred), Some(0));
    assert_eq!(perception.implicit_hydrogens(&molecule, inferred), Some(3));
}

#[test]
fn remove_hydrogens_preserves_aromatic_bracket_hydrogen_counts() {
    let (mut molecule, perception) = perceived_smiles("c1cc[nH]c1");
    let nitrogen = molecule
        .atoms()
        .find_map(|(id, atom)| (atom.element().symbol() == "N").then_some(id))
        .expect("nitrogen");
    let added = crate::hydrogens::add_hydrogens(
        &mut molecule,
        &perception,
        AddHydrogensOptions {
            scope: crate::hydrogens::AddHydrogensScope::FixedOnly,
            ..AddHydrogensOptions::default()
        },
    )
    .expect("materialize bracket hydrogen");
    assert_eq!(added.added.len(), 1);
    assert_eq!(added.added[0].parent, nitrogen);
    let perception = perceive(&molecule).expect("re-perceive explicit pyrrole");

    let removed =
        crate::hydrogens::remove_hydrogens(&mut molecule, &perception).expect("collapse hydrogen");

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
        assert_eq!(
            perception.implicit_hydrogens(&molecule, parent),
            Some(0),
            "{symbol}"
        );
        let report = crate::hydrogens::remove_hydrogens(&mut molecule, &perception).unwrap();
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
        assert_eq!(
            perception.implicit_hydrogens(&molecule, parent),
            Some(count)
        );
        assert_eq!(
            crate::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
                .unwrap()
                .added
                .len(),
            count
        );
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
            PropertyKey::new("source").unwrap(),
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

    let mut molecule = graph.into_unchecked();
    let mut perception = Perception::empty(&molecule);
    let _ = valence_api::perceive_valence(&molecule, &mut perception, Default::default());
    let report = crate::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect("conservative removal");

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
fn remove_hydrogens_is_transactional_when_encoded_count_overflows() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut parent = carbon();
    parent = parent.with_hydrogens(ImplicitHydrogens::Fixed(u8::MAX));
    let parent = graph.add_atom(parent).expect("atom identifier capacity");
    let hydrogen = graph
        .add_atom(element_atom("H"))
        .expect("atom identifier capacity");
    graph
        .add_bond(parent, hydrogen, BondOrder::Single)
        .expect("hydrogen bond");
    let mut molecule = graph.into_unchecked();
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceOptions {
            validation: crate::perception::ValenceValidation::Permissive,
            ..ValenceOptions::default()
        },
    )
    .expect("permissive valence perception");
    let original = molecule.clone();

    let error = crate::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect_err("256 hydrogens do not fit a count");
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::HydrogenCountOverflow {
            atom: parent,
            count: 256,
        }
    );
    assert_eq!(
        error.to_string(),
        format!(
            "Atom {} needs 256 hydrogens. That count is too large to store.",
            parent.index()
        )
    );
    assert_eq!(molecule, original);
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
    crate::test_fixtures::edit(&mut graph, |editor| {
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
    let _ = valence_api::perceive_valence(&graph, &mut perception, Default::default());
    let mut molecule = graph;

    let report =
        crate::hydrogens::remove_hydrogens(&mut molecule, &perception).expect("collapse hydrogen");

    assert_eq!(report.removed[0].hydrogen, hydrogen);
    assert_eq!(report.adjustments[0].implicit_hydrogens, 1);
    assert_eq!(report.adjustments[0].hydrogens, ImplicitHydrogens::Inferred);
    // Atoms after the removed hydrogen are renumbered densely.
    let ids = &report.edit_map;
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
