//! CIP descriptors of ligands in mancude rings (IUPAC 2013, P-92.1.4.4):
//! a label must not depend on the drawn Kekulé structure or on where a
//! delocalized ring charge is drawn, and an exocyclic double bond keeps its
//! real duplicate atom. Also the assignment of the descriptors that can be
//! ranked when others cannot.

use std::collections::BTreeMap;

use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_chem::stereo::cip::{
    assign_cip_descriptors, assign_rankable_cip_descriptors, CipAssignmentFailure,
    CipAssignmentOptions, CipSkippedReason,
};
use kekule_core::stereo::{
    StereoCarrier, StereoDescriptor, StereoElement, StereoElementId, StereoElementKind,
    TetrahedralOrientation, TetrahedralStereo,
};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;

use crate::support::{cip_labels, StereoFocus};

/// The CIP failures an error carries; empty for an error of another kind.
fn cip_failures(error: &ChemistryError) -> &[CipAssignmentFailure] {
    match error.kind() {
        ChemistryErrorKind::CipAssignment(failures) => failures,
        _ => &[],
    }
}

/// Tetrahedral labels as `<one-based SMILES atom><descriptor>`.
fn labels(source: &str) -> Vec<String> {
    let (molecule, mut perception) = perceived(source);
    cip_labels(&molecule, &mut perception)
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

fn perceived(source: &str) -> (Topology, Perception) {
    let molecule = smiles::read(source, &Default::default()).unwrap().topology;
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

fn installed(perception: &Perception) -> BTreeMap<StereoElementId, StereoDescriptor> {
    let cip = perception.cip().expect("installed");
    cip.cip_descriptors().collect()
}

#[test]
fn an_unranked_element_leaves_the_others_their_descriptors() {
    // The second center's chains first differ at their third carbons.
    let (molecule, mut perception) = perceived("F[C@H](Cl)CC[C@H](O)CCCF");
    let elements = molecule.stereo_element_ids().collect::<Vec<_>>();
    let shallow = CipAssignmentOptions {
        max_depth: 1,
        ..CipAssignmentOptions::default()
    };

    let strict = assign_cip_descriptors(&molecule, &mut perception, shallow).unwrap_err();
    assert!(perception.cip().is_none());

    let report = assign_rankable_cip_descriptors(&molecule, &mut perception, shallow).unwrap();
    assert_eq!(report.unranked, cip_failures(&strict));
    let [CipAssignmentFailure::LimitExceeded { element, .. }] = report.unranked.as_slice() else {
        panic!("one limit: {report:?}");
    };
    assert_eq!(*element, elements[1]);
    assert_eq!(report.unranked[0].element(), Some(elements[1]));
    assert!(report.skipped.is_empty());
    let shallow_labels = installed(&perception);
    assert_eq!(
        shallow_labels.keys().copied().collect::<Vec<_>>(),
        [elements[0]]
    );

    // Bounds that suffice rank both, by either function.
    let report =
        assign_rankable_cip_descriptors(&molecule, &mut perception, Default::default()).unwrap();
    assert!(report.unranked.is_empty());
    let all = installed(&perception);
    assert_eq!(all.len(), 2);
    assert_eq!(all[&elements[0]], shallow_labels[&elements[0]]);
    assert_eq!(
        assign_cip_descriptors(&molecule, &mut perception, Default::default()),
        Ok(report)
    );
}

/// Whatever the bounds, a partial assignment holds only results of the
/// complete one, and accounts for every element once.
#[test]
fn partial_assignments_agree_with_the_complete_one() {
    let sources = [
        // Meso and pseudoasymmetric centers.
        "OC(=O)[C@H](O)[C@H](O)[C@@H](O)C(=O)O",
        "C[C@H](F)[C@H](O)[C@@H](F)C",
        "CCCC[C@H](F)CC[C@H](O)CC[C@@H](F)CCCC",
        "N[C@H]([C@H]([C@H](F)C)[C@H](F)C)[C@H]([C@@H](F)C)[C@@H](F)C",
        // A center ranked by the double bonds of its ligands.
        "C/C=C/C[C@H](O)C/C=C\\C",
        // Rings, and an allene.
        "C[C@H]1CC[C@@H](C)CC1",
        "C[C@@H]1CC[C@H](O)C[C@@H]1C(C)C",
        "CC=[C@]=CCC[C@H](O)CCCF",
    ];
    let mut partial = 0;
    for source in sources {
        let (molecule, mut perception) = perceived(source);
        let complete =
            assign_cip_descriptors(&molecule, &mut perception, Default::default()).unwrap();
        for (depth, nodes) in (0..12)
            .map(|depth| (depth, CipAssignmentOptions::DEFAULT_MAX_NODES))
            .chain((0..60).map(|nodes| (CipAssignmentOptions::DEFAULT_MAX_DEPTH, nodes)))
        {
            let options = CipAssignmentOptions {
                max_depth: depth,
                max_nodes: nodes,
            };
            let strict = assign_cip_descriptors(&molecule, &mut perception.clone(), options);
            let report =
                assign_rankable_cip_descriptors(&molecule, &mut perception, options).unwrap();
            let context = format!("{source} at depth {depth}, {nodes} nodes");
            for assigned in &report.assigned {
                assert!(complete.assigned.contains(assigned), "{context}");
            }
            for skipped in &report.skipped {
                assert!(complete.skipped.contains(skipped), "{context}");
            }
            let unranked = report.unranked.iter().map(|failure| {
                assert!(!failure.to_string().is_empty());
                failure.element().expect("an element")
            });
            let mut accounted = (report.assigned.iter().map(|assigned| assigned.element))
                .chain(report.skipped.iter().map(|skipped| skipped.element))
                .chain(unranked)
                .collect::<Vec<_>>();
            accounted.sort_unstable();
            assert_eq!(
                accounted,
                molecule.stereo_element_ids().collect::<Vec<_>>(),
                "{context}"
            );
            assert_eq!(installed(&perception).len(), report.assigned.len());
            match strict {
                Ok(strict) => assert_eq!(strict, report, "{context}"),
                Err(_) => assert!(!report.unranked.is_empty(), "{context}"),
            }
            if !report.unranked.is_empty() && !report.assigned.is_empty() {
                partial += 1;
            }
        }
    }
    assert!(partial > 20, "{partial} partial assignments");
}

#[test]
fn a_partial_assignment_still_needs_a_sound_molecule() {
    // Without valence perception no hydrogen count is known.
    let molecule = smiles::read("F[C@H](Cl)C", &Default::default())
        .unwrap()
        .topology;
    let mut perception = Perception::empty(&molecule);
    let error = assign_rankable_cip_descriptors(&molecule, &mut perception, Default::default())
        .unwrap_err();
    assert!(!cip_failures(&error).is_empty());
    for failure in cip_failures(&error) {
        assert!(matches!(
            failure,
            CipAssignmentFailure::UnknownHydrogenCount(_)
        ));
        assert_eq!(failure.element(), None);
    }
    assert!(perception.cip().is_none());

    // A nonstereogenic element is skipped, not unranked.
    let mut editor = smiles::read("FC(Cl)(C)C", &Default::default())
        .unwrap()
        .topology
        .into_editor();
    let carriers = [0, 2, 3, 4].map(|index| StereoCarrier::Atom(AtomIndex::new(index)));
    let center = TetrahedralStereo::new(
        AtomIndex::new(1),
        carriers,
        Some(TetrahedralOrientation::Clockwise),
    );
    editor
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(center)))
        .unwrap();
    let (molecule, _) = editor.finish().unwrap();
    let mut perception = Perception::of(&molecule).unwrap();
    let report =
        assign_rankable_cip_descriptors(&molecule, &mut perception, Default::default()).unwrap();
    assert!(report.unranked.is_empty());
    let [skipped] = report.skipped.as_slice() else {
        panic!("one skipped element: {report:?}");
    };
    assert_eq!(skipped.reason, CipSkippedReason::NotStereogenic);
    // Bounds too small to compare the two methyls leave it unranked.
    let none = CipAssignmentOptions {
        max_nodes: 0,
        ..CipAssignmentOptions::default()
    };
    let report = assign_rankable_cip_descriptors(&molecule, &mut perception, none).unwrap();
    assert!(report.skipped.is_empty());
    assert_eq!(report.unranked.len(), 1);
}

#[test]
fn symmetric_stereo_assertions_do_not_create_cip_centers() {
    let smiles = "C1[C@H]2C[C@H]3C[C@@H]1C[C@@H](C2)C3";
    let molecule = smiles::read(smiles, &Default::default())
        .expect("SMILES")
        .topology;
    let mut perception = Perception::of(&molecule).expect("perceive");
    let report =
        assign_cip_descriptors(&molecule, &mut perception, CipAssignmentOptions::default())
            .expect("CIP");
    assert!(
        report.assigned.is_empty(),
        "{smiles}: {:?}",
        report.assigned
    );
}
