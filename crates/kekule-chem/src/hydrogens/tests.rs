use crate::diagnostics::ChemistryErrorKind;
use crate::perception::Perception;
use crate::perception::{valence as valence_api, valence::ValenceOptions};
use crate::test_fixtures::{carbon, element_atom};
use kekule_core::hydrogens::RetainedHydrogenReason;
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::{
    molecule::{BondOrder, ImplicitHydrogens},
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
    },
};
use std::num::{NonZeroU16, NonZeroU32};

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
    let _ = valence_api::perceive_valence(&molecule, &mut perception, &Default::default());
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
        &ValenceOptions {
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
    let _ = valence_api::perceive_valence(&graph, &mut perception, &Default::default());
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
