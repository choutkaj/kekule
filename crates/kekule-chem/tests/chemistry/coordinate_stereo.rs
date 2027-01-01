//! Stereo inferred from positions, and represented stereo restated from them
//! with its enhanced stereo groups kept.

use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::Perception;
use kekule_chem::stereo::cleanup::detect_stereo_candidates;
use kekule_chem::stereo::coordinates::{
    infer_coordinate_stereo, materialize_coordinate_stereo, state_coordinate_stereo,
    CoordinateStereoOptions,
};
use kekule_core::math::Point3;
use kekule_core::stereo::{
    DoubleBondOrientation, StereoCarrier, StereoElement, StereoElementId, StereoElementKind,
    StereoGroup, StereoGroupKind, TetrahedralOrientation,
};
use kekule_core::structure::Positions;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Rewrite;
use kekule_core::topology::Topology;

use crate::support::{self, positions, read_smiles};

/// Three stereocenters (atoms 1, 3 and 6) with no stereo stored.
const BARE: &str = "CC(F)C(Cl)CC(Br)C";

/// Scattered positions for `atom_count` atoms, one of a family numbered by
/// `seed`.
fn scattered_family(atom_count: usize, seed: usize) -> Positions {
    let phase = 0.4 + 0.37 * seed as f64;
    positions(
        (0..atom_count)
            .map(|index| {
                let t = index as f64;
                Point3::new(
                    1.5 * t + (1.3 * t + phase).sin(),
                    1.7 * (2.1 * t + phase).cos(),
                    1.9 * (0.9 * t + phase).sin(),
                )
            })
            .collect(),
    )
}

/// The first scattered positions in which every center of `molecule` has a
/// handedness the coordinates read.
fn scattered(molecule: &Topology) -> Positions {
    (0..64)
        .map(|seed| scattered_family(molecule.atom_count(), seed))
        .find(|positions| {
            infer_coordinate_stereo(molecule, positions, &Default::default()).is_ok_and(
                |inferred| inferred.disagreements.is_empty() && inferred.elements.len() == 3,
            )
        })
        .expect("a scattered placement reads every center")
}

/// The configurations the coordinates give the molecule's centers, by
/// center atom order.
fn coordinate_kinds(molecule: &Topology, positions: &Positions) -> Vec<StereoElementKind> {
    let inferred = infer_coordinate_stereo(molecule, positions, &Default::default()).unwrap();
    assert!(inferred.disagreements.is_empty());
    let mut kinds = inferred
        .elements
        .iter()
        .map(|element| element.kind.clone())
        .collect::<Vec<_>>();
    kinds.sort_by_key(center);
    assert_eq!(kinds.len(), 3, "every center has a handedness");
    kinds
}

fn center(kind: &StereoElementKind) -> usize {
    match kind {
        StereoElementKind::Tetrahedral(stereo) => stereo.center.index(),
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

fn flipped(kind: &StereoElementKind) -> StereoElementKind {
    let mut kind = kind.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut kind else {
        panic!("a tetrahedral element");
    };
    stereo.orientation = stereo.orientation.map(|orientation| match orientation {
        TetrahedralOrientation::Clockwise => TetrahedralOrientation::CounterClockwise,
        TetrahedralOrientation::CounterClockwise => TetrahedralOrientation::Clockwise,
    });
    kind
}

fn unknown(kind: &StereoElementKind) -> StereoElementKind {
    let mut kind = kind.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut kind else {
        panic!("a tetrahedral element");
    };
    stereo.orientation = None;
    kind
}

/// The bare molecule with `stored` asserted and the first `grouped` of them
/// in a group of `group` kind.
fn asserted(
    stored: &[StereoElementKind],
    grouped: usize,
    group: StereoGroupKind,
) -> (Topology, Vec<StereoElementId>) {
    let mut editor = read_smiles(BARE).unwrap().edit();
    let ids = stored
        .iter()
        .map(|kind| {
            editor
                .add_stereo_element(StereoElement::new(kind.clone()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    if grouped > 0 {
        editor
            .add_stereo_group(StereoGroup::new(group, ids[..grouped].to_vec()))
            .unwrap();
    }
    (editor.finish().unwrap().0, ids)
}

fn kinds_of(molecule: &Topology) -> Vec<StereoElementKind> {
    let mut kinds = molecule
        .stereo_elements()
        .map(|(_, element)| element.kind.clone())
        .collect::<Vec<_>>();
    kinds.sort_by_key(center);
    kinds
}

fn groups_of(molecule: &Topology) -> Vec<(StereoGroupKind, Vec<usize>)> {
    molecule
        .stereo_groups()
        .map(|(_, group)| {
            let mut centers = group
                .members
                .iter()
                .map(|&member| center(&molecule.stereo_element(member).unwrap().kind))
                .collect::<Vec<_>>();
            centers.sort_unstable();
            (group.kind, centers)
        })
        .collect()
}

#[test]
fn a_relative_group_whose_members_the_coordinates_all_contradict_inverts_together() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    for group in [
        StereoGroupKind::And,
        StereoGroupKind::Or,
        StereoGroupKind::Relative,
        StereoGroupKind::Racemic,
    ] {
        let stored = truth.iter().map(flipped).collect::<Vec<_>>();
        let (molecule, ids) = asserted(&stored, 2, group);

        let Rewrite {
            topology: stated,
            report: statement,
            ..
        } = state_coordinate_stereo(&molecule, &positions, &Default::default())
            .unwrap_or_else(|error| panic!("{group:?}: {error}"));

        assert_eq!(statement.inverted_elements, &ids[..], "{group:?}");
        assert_eq!(statement.created_elements, [], "{group:?}");
        assert_eq!(statement.contradicted_groups, [], "{group:?}");
        assert_eq!(kinds_of(&stated), truth, "{group:?}");
        assert_eq!(groups_of(&stated), [(group, vec![1, 3])], "{group:?}");
    }
}

#[test]
fn a_relative_group_the_coordinates_show_as_another_diastereomer_is_reported_and_kept() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    // Center 1 contradicts the coordinates, center 3 agrees; center 6 is
    // unasserted.
    let stored = [flipped(&truth[0]), truth[1].clone()];
    let (molecule, ids) = asserted(&stored, 2, StereoGroupKind::And);
    let group = molecule.stereo_groups().next().unwrap().0;

    let Rewrite {
        topology: stated,
        report: statement,
        ..
    } = state_coordinate_stereo(&molecule, &positions, &Default::default()).unwrap();

    assert_eq!(statement.inverted_elements, []);
    assert_eq!(statement.contradicted_groups, [group]);
    let [created] = statement.created_elements.as_slice() else {
        panic!("expected one created element, got {statement:?}");
    };
    let created = stated.stereo_element(*created).unwrap();
    assert_eq!(created.kind, truth[2]);
    assert_eq!(created.group(), None, "a created element is absolute");
    assert_eq!(stated.stereo_element(ids[0]).unwrap().kind, stored[0]);
    assert_eq!(stated.stereo_element(ids[1]).unwrap().kind, stored[1]);
    assert_eq!(groups_of(&stated), [(StereoGroupKind::And, vec![1, 3])]);
}

#[test]
fn absolute_and_ungrouped_elements_follow_the_coordinates_one_by_one() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    // In an absolute group, center 1 contradicts and center 3 agrees; the
    // ungrouped center 6 contradicts.
    let stored = [flipped(&truth[0]), truth[1].clone(), flipped(&truth[2])];
    let (molecule, ids) = asserted(&stored, 2, StereoGroupKind::Absolute);

    let Rewrite {
        topology: stated,
        report: statement,
        ..
    } = state_coordinate_stereo(&molecule, &positions, &Default::default()).unwrap();

    assert_eq!(statement.inverted_elements, [ids[0], ids[2]]);
    assert_eq!(statement.contradicted_groups, []);
    assert_eq!(statement.created_elements, []);
    assert_eq!(kinds_of(&stated), truth);
    assert_eq!(
        groups_of(&stated),
        [(StereoGroupKind::Absolute, vec![1, 3])]
    );
}

#[test]
fn unknown_configurations_stay_unknown_and_do_not_decide_a_group() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    // The group's only configured member contradicts the coordinates.
    let stored = [flipped(&truth[0]), unknown(&truth[1]), unknown(&truth[2])];
    let (molecule, ids) = asserted(&stored, 2, StereoGroupKind::Or);

    let Rewrite {
        topology: stated,
        report: statement,
        ..
    } = state_coordinate_stereo(&molecule, &positions, &Default::default()).unwrap();

    assert_eq!(statement.inverted_elements, [ids[0]]);
    assert_eq!(statement.contradicted_groups, []);
    assert_eq!(statement.created_elements, []);
    assert_eq!(
        kinds_of(&stated),
        [truth[0].clone(), stored[1].clone(), stored[2].clone()]
    );
    assert_eq!(groups_of(&stated), [(StereoGroupKind::Or, vec![1, 3])]);
}

#[test]
fn flat_coordinates_leave_stored_stereo_as_it_is() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    let stored = truth.iter().map(flipped).collect::<Vec<_>>();
    let (molecule, _) = asserted(&stored, 2, StereoGroupKind::And);
    let before = molecule.clone();
    let flat = support::positions(
        positions
            .values()
            .iter()
            .map(|point| Point3::new(point.x, point.y, 0.0))
            .collect(),
    );

    let Rewrite {
        topology: stated,
        report: statement,
        ..
    } = state_coordinate_stereo(&molecule, &flat, &Default::default()).unwrap();

    assert_eq!(statement.inverted_elements, []);
    assert_eq!(statement.created_elements, []);
    assert_eq!(statement.contradicted_groups, []);
    assert_eq!(kinds_of(&stated), kinds_of(&before));
    assert_eq!(groups_of(&stated), groups_of(&before));
}

#[test]
fn stating_is_transactional_on_mismatched_positions() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    let stored = truth.iter().map(flipped).collect::<Vec<_>>();
    let (molecule, _) = asserted(&stored, 2, StereoGroupKind::And);
    let before = molecule.clone();

    let error = state_coordinate_stereo(
        &molecule,
        &scattered_family(bare.atom_count() - 1, 0),
        &Default::default(),
    )
    .unwrap_err();

    // Not a failure to add a perceived stereo element.
    assert!(
        !(matches!(error.kind(), ChemistryErrorKind::Edit)
            && error.to_string() == "Cannot add a stereo element perceived from coordinates."),
        "{error:?}"
    );
    assert_eq!(molecule, before);
}

#[test]
fn coordinate_stereo_infers_three_explicit_ligands_and_preserves_handedness() {
    let implicit = read_smiles("C(F)(Cl)Br").unwrap();
    let mut explicit = implicit.clone();
    explicit =
        kekule_chem::hydrogens::add_hydrogens(&explicit, &Perception::perceive(&implicit).unwrap())
            .unwrap()
            .topology;
    for scale in [1.0e-100, 1.0, 1.0e100] {
        for sign in [-1.0, 1.0] {
            let points = vec![
                Point3::origin(),
                Point3::new(scale, 0.0, 0.0),
                Point3::new(0.0, scale, 0.0),
                Point3::new(0.0, 0.0, sign * scale),
            ];
            let inferred =
                infer_coordinate_stereo(&implicit, &positions(points.clone()), &Default::default())
                    .unwrap();
            assert_eq!(inferred.elements.len(), 1);
            let StereoElementKind::Tetrahedral(stereo) = &inferred.elements[0].kind else {
                unreachable!()
            };
            assert_eq!(stereo.carriers[3], StereoCarrier::ImplicitHydrogen);
            let expected = if sign > 0.0 {
                TetrahedralOrientation::Clockwise
            } else {
                TetrahedralOrientation::CounterClockwise
            };
            assert_eq!(stereo.orientation, Some(expected));

            let mut explicit_points = points;
            explicit_points.push(Point3::new(-scale, -scale, -sign * scale));
            let expanded = infer_coordinate_stereo(
                &explicit,
                &positions(explicit_points),
                &Default::default(),
            )
            .unwrap();
            assert_eq!(expanded.elements.len(), 1);
            let StereoElementKind::Tetrahedral(stereo) = &expanded.elements[0].kind else {
                unreachable!()
            };
            assert_eq!(stereo.orientation, Some(expected));
        }
    }
    let flat = positions(vec![
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(-1.0, -1.0, 0.0),
    ]);
    assert!(
        infer_coordinate_stereo(&implicit, &flat, &Default::default())
            .unwrap()
            .elements
            .is_empty()
    );
}

#[test]
fn coordinate_stereo_skips_overcoordinated_double_bond_endpoints() {
    let molecule = read_smiles("CP(C)(C)=NC").unwrap();
    assert!(detect_stereo_candidates(&molecule).unwrap().is_empty());
    let placed = positions(vec![
        Point3::new(0.0, 1.0, 0.0),
        Point3::origin(),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
    ]);
    let materialized = materialize_coordinate_stereo(&molecule, &placed, &Default::default())
        .unwrap()
        .topology;
    assert_eq!(materialized.stereo_elements().count(), 0);
}

#[test]
fn coordinate_stereo_infers_fully_substituted_alkene_at_any_coordinate_scale() {
    let molecule = read_smiles("FC(Cl)=C(Br)I").unwrap();
    for scale in [1.0e-100, 1.0, 1.0e100] {
        let points = [
            (0.0, 1.0),
            (0.0, 0.0),
            (0.0, -1.0),
            (1.0, 0.0),
            (1.0, -1.0),
            (1.0, 1.0),
        ]
        .map(|(x, y)| Point3::new(x * scale, y * scale, 0.0));
        let result =
            infer_coordinate_stereo(&molecule, &positions(points.to_vec()), &Default::default())
                .unwrap();
        assert_eq!(result.elements.len(), 1);
        let StereoElementKind::DoubleBond(stereo) = &result.elements[0].kind else {
            unreachable!()
        };
        assert_eq!(stereo.left_carrier, StereoCarrier::Atom(AtomIndex::new(0)));
        assert_eq!(stereo.right_carrier, StereoCarrier::Atom(AtomIndex::new(4)));
        assert_eq!(stereo.orientation, Some(DoubleBondOrientation::Opposite));
    }
}

#[test]
fn coordinate_stereo_infers_a_tetrahedral_sulfoxide_lone_pair() {
    for input in ["S(=O)(C)CC", "[Se](=O)(C)CC", "[S+](C)(CC)CCC"] {
        let molecule = read_smiles(input).unwrap();
        let mut points = vec![
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        points.extend(
            (3..molecule.atom_count()).map(|index| Point3::new(0.0, 0.0, (index - 2) as f64)),
        );
        let result =
            infer_coordinate_stereo(&molecule, &positions(points), &Default::default()).unwrap();
        let stereo = result
            .elements
            .iter()
            .find_map(|element| match &element.kind {
                StereoElementKind::Tetrahedral(stereo) if stereo.center == AtomIndex::new(0) => {
                    Some(stereo)
                }
                _ => None,
            })
            .expect("three-coordinate S/Se stereo");
        assert_eq!(stereo.carriers[3], StereoCarrier::ImplicitLonePair);
        assert_eq!(stereo.orientation, Some(TetrahedralOrientation::Clockwise));
    }
}

#[test]
fn coordinate_axis_inference_respects_pyramidal_lone_pair_endpoints() {
    for source in ["S(=O)(C)C1=CC=CC=C1", "[Se](=O)(C)C1=CC=CC=C1"] {
        let molecule = read_smiles(source).unwrap();
        let points = (0..molecule.atom_count())
            .map(|index| {
                let t = index as f64;
                Point3::new(t, (t * 1.7).sin(), (t * 2.3).cos())
            })
            .collect();
        let result = infer_coordinate_stereo(
            &molecule,
            &positions(points),
            &CoordinateStereoOptions { infer_axes: true },
        )
        .unwrap();
        assert!(result.elements.iter().any(|element| matches!(
            &element.kind,
            StereoElementKind::Tetrahedral(stereo) if stereo.center == AtomIndex::new(0)
        )));
        assert!(
            result
                .elements
                .iter()
                .all(|element| !matches!(element.kind, StereoElementKind::Axis(_))),
            "{source}: {:?}",
            result.elements
        );
    }
}

#[test]
fn coordinate_axis_inference_does_not_treat_saturated_rings_as_sp2() {
    let molecule = read_smiles("C1CCCCC1C2CCCCC2").unwrap();
    let points = (0..molecule.atom_count())
        .map(|index| {
            let t = index as f64;
            Point3::new(t, (t * 1.7).sin(), (t * 2.3).cos())
        })
        .collect();
    let result = infer_coordinate_stereo(
        &molecule,
        &positions(points),
        &CoordinateStereoOptions { infer_axes: true },
    )
    .unwrap();
    assert!(result
        .elements
        .iter()
        .all(|element| !matches!(element.kind, StereoElementKind::Axis(_))));
}

#[test]
fn stereocenters_list_stated_and_open_centers_in_atom_order() {
    // An N-(butan-2-yl)alanine: the alanine carbon (atom 1) stated, the
    // butyl carbon (atom 6) open.
    let amine = kekule_chem::smiles::read("C[C@@H](C(=O)O)NC(C)CC").unwrap();
    let centers = kekule_chem::stereo::stereocenters(&amine).unwrap();
    assert_eq!(
        centers
            .iter()
            .map(|center| (center.atom.index(), center.specified, center.descriptor))
            .collect::<Vec<_>>(),
        [
            (1, true, Some(kekule_core::stereo::StereoDescriptor::S)),
            (6, false, None)
        ]
    );
    assert!(
        kekule_chem::stereo::stereocenters(&kekule_chem::smiles::read("CCO").unwrap())
            .unwrap()
            .is_empty()
    );
}

#[test]
fn a_structure_states_the_stereo_its_coordinates_show() {
    // (S)-CHFClBr and its mirror image, (R).
    for (mirror, descriptor) in [
        (1.0, kekule_core::stereo::StereoDescriptor::S),
        (-1.0, kekule_core::stereo::StereoDescriptor::R),
    ] {
        let topology = kekule_chem::smiles::read("[H]C(F)(Cl)Br").unwrap();
        let positions = Positions::from_angstrom(
            [
                Point3::new(0.0, 0.0, 1.09),
                Point3::origin(),
                Point3::new(1.03, 0.0, -0.36),
                Point3::new(-0.88, 1.45, -0.59),
                Point3::new(-0.95, -1.65, -0.64),
            ]
            .map(|point| Point3::new(mirror * point.x, point.y, point.z)),
        )
        .unwrap();
        let structure = kekule_core::structure::Structure::new(topology, positions).unwrap();
        let (stated, report) =
            kekule_chem::stereo::coordinates::stereo_from_coordinates(&structure).unwrap();
        assert_eq!(report.created_elements.len(), 1);
        assert!(report.disagreements.is_empty());
        assert_eq!(stated.positions(), structure.positions());
        let centers = kekule_chem::stereo::stereocenters(stated.topology()).unwrap();
        assert_eq!(centers.len(), 1);
        assert_eq!(centers[0].descriptor, Some(descriptor), "mirror {mirror}");
        // Stating it again finds nothing new.
        let (_, again) =
            kekule_chem::stereo::coordinates::stereo_from_coordinates(&stated).unwrap();
        assert!(again.created_elements.is_empty());
    }
}
