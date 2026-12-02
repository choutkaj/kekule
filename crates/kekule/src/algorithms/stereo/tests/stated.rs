//! Represented stereo restated from coordinates, enhanced stereo groups kept.

use crate::math::Point3;
use crate::molecule::{
    Molecule, MoleculeEditor, StereoElement, StereoElementId, StereoElementKind, StereoGroup,
    StereoGroupKind,
};
use crate::stereo::coordinates::{
    infer_coordinate_stereo, state_coordinate_stereo, CoordinateStereoError,
};
use crate::structure::Positions;
use crate::test_fixtures::{read_smiles, test_positions};

/// Three stereocenters (atoms 1, 3 and 6) with no stereo stored.
const BARE: &str = "CC(F)C(Cl)CC(Br)C";

/// Scattered positions for `atom_count` atoms, one of a family numbered by
/// `seed`.
fn scattered_family(atom_count: usize, seed: usize) -> Positions {
    let phase = 0.4 + 0.37 * seed as f64;
    test_positions(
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
fn scattered(molecule: &Molecule) -> Positions {
    (0..64)
        .map(|seed| scattered_family(molecule.atom_count(), seed))
        .find(|positions| {
            infer_coordinate_stereo(molecule, positions, Default::default()).is_ok_and(|inferred| {
                inferred.disagreements.is_empty() && inferred.elements.len() == 3
            })
        })
        .expect("a scattered placement reads every center")
}

/// The configurations the coordinates give the molecule's centers, by
/// center atom order.
fn coordinate_kinds(molecule: &Molecule, positions: &Positions) -> Vec<StereoElementKind> {
    let inferred = infer_coordinate_stereo(molecule, positions, Default::default()).unwrap();
    assert!(inferred.disagreements.is_empty());
    let mut kinds = inferred
        .elements
        .into_iter()
        .map(|element| element.kind)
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
    stereo.orientation = stereo.orientation.map(|orientation| orientation.inverted());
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
) -> (MoleculeEditor, Vec<StereoElementId>) {
    let mut editor = read_smiles(BARE).unwrap().to_editor();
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
            .add_stereo_group(StereoGroup {
                kind: group,
                members: ids[..grouped].to_vec(),
            })
            .unwrap();
    }
    (editor, ids)
}

fn kinds_of(editor: &MoleculeEditor) -> Vec<StereoElementKind> {
    let mut kinds = editor
        .graph()
        .stereo_elements()
        .map(|(_, element)| element.kind.clone())
        .collect::<Vec<_>>();
    kinds.sort_by_key(center);
    kinds
}

fn groups_of(editor: &MoleculeEditor) -> Vec<(StereoGroupKind, Vec<usize>)> {
    editor
        .graph()
        .stereo_groups()
        .map(|(_, group)| {
            let mut centers = group
                .members
                .iter()
                .map(|&member| center(&editor.stereo_element(member).unwrap().kind))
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
        let (mut editor, ids) = asserted(&stored, 2, group);

        let statement = state_coordinate_stereo(&mut editor, &positions, Default::default())
            .unwrap_or_else(|error| panic!("{group:?}: {error}"));

        assert_eq!(statement.inverted_elements(), &ids[..], "{group:?}");
        assert_eq!(statement.created_elements(), [], "{group:?}");
        assert_eq!(statement.contradicted_groups(), [], "{group:?}");
        assert_eq!(kinds_of(&editor), truth, "{group:?}");
        assert_eq!(groups_of(&editor), [(group, vec![1, 3])], "{group:?}");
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
    let (mut editor, ids) = asserted(&stored, 2, StereoGroupKind::And);
    let group = editor.graph().stereo_groups().next().unwrap().0;

    let statement = state_coordinate_stereo(&mut editor, &positions, Default::default()).unwrap();

    assert_eq!(statement.inverted_elements(), []);
    assert_eq!(statement.contradicted_groups(), [group]);
    let [created] = statement.created_elements() else {
        panic!("expected one created element, got {statement:?}");
    };
    let created = editor.stereo_element(*created).unwrap();
    assert_eq!(created.kind, truth[2]);
    assert_eq!(created.group, None, "a created element is absolute");
    assert_eq!(editor.stereo_element(ids[0]).unwrap().kind, stored[0]);
    assert_eq!(editor.stereo_element(ids[1]).unwrap().kind, stored[1]);
    assert_eq!(groups_of(&editor), [(StereoGroupKind::And, vec![1, 3])]);
}

#[test]
fn absolute_and_ungrouped_elements_follow_the_coordinates_one_by_one() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    // In an absolute group, center 1 contradicts and center 3 agrees; the
    // ungrouped center 6 contradicts.
    let stored = [flipped(&truth[0]), truth[1].clone(), flipped(&truth[2])];
    let (mut editor, ids) = asserted(&stored, 2, StereoGroupKind::Absolute);

    let statement = state_coordinate_stereo(&mut editor, &positions, Default::default()).unwrap();

    assert_eq!(statement.inverted_elements(), [ids[0], ids[2]]);
    assert_eq!(statement.contradicted_groups(), []);
    assert_eq!(statement.created_elements(), []);
    assert_eq!(kinds_of(&editor), truth);
    assert_eq!(
        groups_of(&editor),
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
    let (mut editor, ids) = asserted(&stored, 2, StereoGroupKind::Or);

    let statement = state_coordinate_stereo(&mut editor, &positions, Default::default()).unwrap();

    assert_eq!(statement.inverted_elements(), [ids[0]]);
    assert_eq!(statement.contradicted_groups(), []);
    assert_eq!(statement.created_elements(), []);
    assert_eq!(
        kinds_of(&editor),
        [truth[0].clone(), stored[1].clone(), stored[2].clone()]
    );
    assert_eq!(groups_of(&editor), [(StereoGroupKind::Or, vec![1, 3])]);
}

#[test]
fn flat_coordinates_leave_stored_stereo_as_it_is() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    let stored = truth.iter().map(flipped).collect::<Vec<_>>();
    let (mut editor, _) = asserted(&stored, 2, StereoGroupKind::And);
    let before = editor.clone();
    let flat = test_positions(
        positions
            .values()
            .value()
            .iter()
            .map(|point| Point3::new(point.x, point.y, 0.0))
            .collect(),
    );

    let statement = state_coordinate_stereo(&mut editor, &flat, Default::default()).unwrap();

    assert_eq!(statement.inverted_elements(), []);
    assert_eq!(statement.created_elements(), []);
    assert_eq!(statement.contradicted_groups(), []);
    assert_eq!(kinds_of(&editor), kinds_of(&before));
    assert_eq!(groups_of(&editor), groups_of(&before));
}

#[test]
fn stating_is_transactional_on_mismatched_positions() {
    let bare = read_smiles(BARE).unwrap();
    let positions = scattered(&bare);
    let truth = coordinate_kinds(&bare, &positions);
    let stored = truth.iter().map(flipped).collect::<Vec<_>>();
    let (mut editor, _) = asserted(&stored, 2, StereoGroupKind::And);
    let before = editor.clone();

    let error = state_coordinate_stereo(
        &mut editor,
        &scattered_family(bare.atom_count() - 1, 0),
        Default::default(),
    )
    .unwrap_err();

    assert!(
        !matches!(error, CoordinateStereoError::CouldNotCreateElement(_)),
        "{error:?}"
    );
    assert_eq!(editor, before);
}
