//! Hydrogen materialization and collapse: stereo carriers and groups across
//! the round trip, and transactions that fail.

use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::hydrogens::AddHydrogensOptions;
use kekule_chem::perception::PerceptionStep;
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::{
    smiles as smiles_api,
    stereo::cip::{CipAssignmentReport, CipSkipped, CipSkippedReason},
};
use kekule_core::hydrogens::RetainedHydrogenReason;
use kekule_core::molecule::{Atom, Element};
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

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::of(molecule)?)
}

fn perceived_smiles(input: &str) -> (Topology, Perception) {
    let molecule = read_smiles(input).expect("SMILES should parse");
    let perception = perceive(&molecule).expect("molecule should perceive");
    (molecule, perception)
}

#[test]
fn hydrogen_collapse_keeps_all_tetrahedral_centers_complete_during_remapping() {
    let (mut molecule, mut perception) = perceived_smiles("F[C@H](Cl)[C@H](F)Cl");
    let expected = kekule_chem::stereo::cip::assign_cip_descriptors(
        &molecule,
        &mut perception,
        Default::default(),
    )
    .unwrap()
    .assigned;
    kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default()).unwrap();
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
    assert_eq!(
        kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception)
            .unwrap()
            .removed
            .len(),
        2
    );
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
        kekule_chem::stereo::cip::assign_cip_descriptors(
            &molecule,
            &mut perception,
            Default::default()
        )
        .unwrap()
        .assigned,
        expected
    );
}

#[test]
fn add_hydrogens_is_transactional_for_missing_perception_and_resource_limits() {
    let mut unperceived = read_smiles("C").expect("methane");
    let unperceived_perception = Perception::empty(&unperceived);
    let original = unperceived.clone();
    let error = kekule_chem::hydrogens::add_hydrogens(
        &mut unperceived,
        &unperceived_perception,
        Default::default(),
    )
    .expect_err("inferred counts need valence");
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::MissingPerception(PerceptionStep::Valence)
    );
    assert_eq!(
        error.to_string(),
        "Hydrogen counts are not perceived. Perceive valence first."
    );
    assert_eq!(unperceived, original);

    let (mut perceived, perceived_perception) = perceived_smiles("C");
    let original = perceived.clone();
    let options = AddHydrogensOptions {
        max_added_hydrogens: 3,
        ..AddHydrogensOptions::default()
    };
    let error =
        kekule_chem::hydrogens::add_hydrogens(&mut perceived, &perceived_perception, options)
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
    assert_eq!(perceived, original);
}

#[test]
fn add_and_remove_hydrogens_round_trip_methane_semantics() {
    let (mut molecule, perception) = perceived_smiles("C");
    let carbon = molecule.atom_ids().next().expect("carbon");
    let added =
        kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
            .expect("add hydrogens");
    let perception = perceive(&molecule).expect("re-perceive explicit methane");

    let removed = kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect("remove hydrogens");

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
        smiles_api::write(
            Perceived::new(&molecule, &perception).expect("perception fits"),
            smiles_api::SmilesWriteOptions::canonical(),
        )
        .map(|(text, _)| text)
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

    let added =
        kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
            .expect("materialize hydrogen");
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

    let removed = kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect("collapse hydrogen");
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
            kekule_chem::stereo::cip::assign_cip_descriptors(
                &molecule,
                &mut perception,
                Default::default()
            ),
            nonstereogenic
        );

        let report = kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception).unwrap();

        assert_eq!(
            report
                .retained
                .iter()
                .map(|entry| (entry.hydrogen, entry.reason))
                .collect::<Vec<_>>(),
            vec![(reference, RetainedHydrogenReason::UnsupportedStereoRole)],
            "sibling_is_explicit: {sibling_is_explicit}"
        );
        let ids = &report.edit_map;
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
            perception.implicit_hydrogens(&molecule, ids.atom(right).unwrap()),
            Some(1)
        );
        assert_eq!(
            kekule_chem::stereo::cip::assign_cip_descriptors(
                &molecule,
                &mut perception,
                Default::default()
            ),
            nonstereogenic
        );
        assert_eq!(
            kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
                .unwrap()
                .added
                .len(),
            2
        );
    }
}
