//! Stereo cleanup and symmetry: invariance to atom and bond numbering,
//! transactional removal, and what cleanup keeps and reports.

use crate::support::read_smiles;
use kekule_chem::perception::Perception;
use kekule_chem::stereo::cleanup::StereoCandidate;
use kekule_core::stereo::{
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
    StereoGroupKind,
};
use kekule_core::topology::Rewrite;
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, BondIndex};

#[test]
fn stereo_symmetry_is_invariant_to_atom_and_bond_numbering() {
    use std::collections::{BTreeMap, BTreeSet};
    for source in [
        "C(C(CC)(CC)F)(C(CC)(CC)F)(Br)I",
        "CC1CCC(C)CC1",
        "C([C@H](F)Cl)([C@@H](F)Cl)(Br)I",
        "FC=C([C@H](F)Cl)[C@H](F)Cl",
        "FC=C([C@H](F)Cl)[C@@H](F)Cl",
        "CC12CCN(CC1)C2",
        "C1C2CC3CC1N2C3",
        "O=CN1CC1C",
    ] {
        let original = read_smiles(source).unwrap();
        let expected = kekule_chem::stereo::cleanup::detect_stereo_candidates(&original).unwrap();
        for shift in [1, 3] {
            let mut order: Vec<_> = original.atoms().collect();
            order.reverse();
            order.rotate_left(shift);
            let mut editor = TopologyEditor::new();
            let atoms: BTreeMap<_, _> = order
                .into_iter()
                .map(|(id, atom)| (id, editor.add_atom(atom.clone()).unwrap()))
                .collect();
            let mut order: Vec<_> = original.bonds().collect();
            order.reverse();
            let bonds: BTreeMap<_, _> = order
                .into_iter()
                .map(|(id, bond)| {
                    (
                        id,
                        editor
                            .add_bond(atoms[&bond.a()], atoms[&bond.b()], bond.order())
                            .unwrap(),
                    )
                })
                .collect();
            let carrier = |c: StereoCarrier| match c {
                StereoCarrier::Atom(id) => StereoCarrier::Atom(atoms[&id]),
                other => other,
            };
            for (_, element) in original.stereo_elements() {
                let mut element = element.clone();
                match &mut element.kind {
                    StereoElementKind::Tetrahedral(s) => {
                        s.center = atoms[&s.center];
                        s.carriers = s.carriers.map(carrier);
                    }
                    StereoElementKind::DoubleBond(s) => {
                        s.bond = bonds[&s.bond];
                        s.left = atoms[&s.left];
                        s.right = atoms[&s.right];
                        s.left_carrier = carrier(s.left_carrier);
                        s.right_carrier = carrier(s.right_carrier);
                    }
                    StereoElementKind::Allene(s) => {
                        s.center = atoms[&s.center];
                        s.left = atoms[&s.left];
                        s.right = atoms[&s.right];
                        s.left_carrier = carrier(s.left_carrier);
                        s.right_carrier = carrier(s.right_carrier);
                    }
                    StereoElementKind::Axis(_) => unreachable!(),
                }
                editor.add_stereo_element(element).unwrap();
            }
            let reordered = editor.finish().unwrap().0;
            let expected: BTreeSet<_> = expected
                .iter()
                .map(|candidate| match candidate {
                    StereoCandidate::Tetrahedral { center, .. } => (0, atoms[center].raw()),
                    StereoCandidate::DoubleBond { bond, .. } => (1, bonds[bond].raw()),
                    StereoCandidate::Allene { center, .. } => (2, atoms[center].raw()),
                })
                .collect();
            let actual: BTreeSet<_> =
                kekule_chem::stereo::cleanup::detect_stereo_candidates(&reordered)
                    .unwrap()
                    .iter()
                    .map(|candidate| match candidate {
                        StereoCandidate::Tetrahedral { center, .. } => (0, center.raw()),
                        StereoCandidate::DoubleBond { bond, .. } => (1, bond.raw()),
                        StereoCandidate::Allene { center, .. } => (2, center.raw()),
                    })
                    .collect();
            assert_eq!(actual, expected, "{source}, shift={shift}");
        }
    }
}

#[test]
fn stereo_cleanup_is_explicit_transactional_and_preserves_surviving_groups() {
    // Deleting the propyl's end leaves a center with two ethyls, which
    // interpretation and the edit's own check would drop. Stated again
    // after the edit, its assertion stays until cleanup.
    let mut trimmed = read_smiles("F[C@](CC)(CCC)C[C@H](Cl)Br |&1:1,8|")
        .unwrap()
        .edit();
    let groups: Vec<_> = trimmed.stereo_groups().map(|(id, _)| id).collect();
    for group in groups {
        trimmed.remove_stereo_group(group).unwrap();
    }
    let ids: Vec<_> = trimmed.stereo_element_ids().collect();
    let stated: Vec<_> = ids
        .into_iter()
        .map(|id| trimmed.remove_stereo_element(id).unwrap())
        .collect();
    trimmed.remove_atom(AtomIndex::new(6)).unwrap();
    let members = stated
        .into_iter()
        .map(|element| {
            trimmed
                .add_stereo_element(StereoElement::new(element.kind))
                .unwrap()
        })
        .collect();
    trimmed
        .add_stereo_group(kekule_core::stereo::StereoGroup {
            kind: StereoGroupKind::And,
            members,
        })
        .unwrap();
    let molecule = trimmed.finish().unwrap().0;
    let perception = Perception::perceive(&molecule).unwrap();
    assert_eq!(
        molecule.stereo_elements().count(),
        2,
        "default perception preserves assertions"
    );
    let before = molecule.clone();
    let elements: Vec<_> = molecule
        .stereo_elements()
        .map(|(id, element)| (id, element.clone()))
        .collect();
    for options in [
        kekule_chem::stereo::StereoSearchOptions {
            max_atoms: 1,
            ..Default::default()
        },
        kekule_chem::stereo::StereoSearchOptions {
            max_search_states: 1,
            ..Default::default()
        },
    ] {
        let error = kekule_chem::stereo::cleanup::cleanup_stereo_with(&molecule, &options)
            .expect_err("a search past its limit fails");
        assert!(
            matches!(
                error.kind(),
                kekule_chem::diagnostics::ChemistryErrorKind::Limit(_)
            ),
            "{error}"
        );
        assert!(
            error
                .to_string()
                .starts_with("The stereo search exceeded its "),
            "{error}"
        );
        assert_eq!(&molecule, &before);
    }
    let Rewrite {
        topology: cleaned,
        report,
        ..
    } = kekule_chem::stereo::cleanup::cleanup_stereo(&molecule).unwrap();
    assert_eq!(report.removed_elements, vec![elements[0].0]);
    assert_eq!(cleaned.stereo_elements().count(), 1);
    // The removed element's slot is dropped; the survivor is renumbered.
    let (survivor, kept) = cleaned.stereo_elements().next().unwrap();
    assert_eq!(survivor, elements[0].0);
    let (group_id, group) = cleaned.stereo_groups().next().unwrap();
    assert_eq!(kept.kind, elements[1].1.kind);
    assert_eq!(kept.group(), Some(group_id));
    assert_eq!(group.kind, StereoGroupKind::And);
    assert_eq!(group.members, vec![survivor]);
    let cleaned_perception = Perception::perceive(&cleaned).unwrap();
    assert!(cleaned_perception.valence().is_some());
    for id in before.atom_indices() {
        assert_eq!(
            cleaned_perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(id)),
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(id))
        );
    }
    assert_eq!(molecule, before);
}

#[test]
fn stereo_cleanup_removes_assertions_on_perceived_aromatic_bonds() {
    let molecule = read_smiles("C1=CC=CC=C1").unwrap();
    let mut editor = molecule.into_editor();
    let id = editor
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: BondIndex::new(0),
                left: AtomIndex::new(0),
                right: AtomIndex::new(1),
                left_carrier: StereoCarrier::Atom(AtomIndex::new(5)),
                right_carrier: StereoCarrier::Atom(AtomIndex::new(2)),
                orientation: Some(DoubleBondOrientation::Together),
            },
        )))
        .unwrap();
    let molecule = editor.finish().unwrap().0;
    assert!(molecule.stereo_element(id).is_some());
    let Rewrite {
        topology: cleaned,
        report,
        ..
    } = kekule_chem::stereo::cleanup::cleanup_stereo(&molecule).unwrap();
    assert_eq!(report.removed_elements, vec![id]);
    assert_eq!(cleaned.stereo_elements().count(), 0);
    assert_eq!(molecule.stereo_elements().count(), 1);
}

#[test]
fn stereo_cleanup_preserves_and_reports_unclassified_geometry() {
    let molecule = read_smiles("C([Sb@](F)Cl)([Sb@@](F)Cl)(Br)I").unwrap();
    let before = molecule.clone();
    let Rewrite {
        topology: cleaned,
        report: result,
        ..
    } = kekule_chem::stereo::cleanup::cleanup_stereo(&molecule).unwrap();
    assert!(result.removed_elements.is_empty());
    assert_eq!(result.unclassified_elements.len(), 2);
    assert_eq!(cleaned, before);
    let candidates = kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule).unwrap();
    assert!(candidates.iter().any(|candidate| matches!(candidate,
        StereoCandidate::Tetrahedral { center, .. } if *center == AtomIndex::new(0))));
}
