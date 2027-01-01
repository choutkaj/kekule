//! Allene and cumulene stereo: CIP descriptors, which chains are
//! stereogenic, the stereo that coordinates give them, and edits.

use kekule_chem::perception::Perception;
use kekule_chem::smiles as smiles_api;
use kekule_chem::stereo::cleanup::prune_ineligible_stereo;
use kekule_chem::stereo::coordinates::state_coordinate_stereo;
use kekule_core::diagnostics::Severity;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::stereo::{AlleneStereo, StereoElementKind};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::Rewrite;
use kekule_core::topology::{AtomIndex, Topology};

use crate::support::{
    cip_atom_labels as labels, issue_messages, perceived_smiles, positions as test_positions,
    read_smiles, read_smiles_with_report,
};

/// The molecule of one SMILES record, checked to perceive.
fn molecule(source: &str) -> Topology {
    perceived_smiles(source).0
}

/// Canonical SMILES of `molecule` under its default perception.
fn canonical(molecule: &Topology) -> String {
    let perception = Perception::perceive(molecule).unwrap();
    smiles_api::write_with(
        (molecule, &perception),
        &smiles_api::SmilesWriteOptions::canonical(),
    )
    .unwrap()
}

fn allenes(molecule: &Topology) -> Vec<AlleneStereo> {
    molecule
        .stereo_elements()
        .filter_map(|(_, element)| match &element.kind {
            StereoElementKind::Allene(stereo) => Some(stereo.clone()),
            _ => None,
        })
        .collect()
}

fn carbon_atom() -> Atom {
    Atom::new(Element::from_symbol("C").unwrap())
}

#[test]
fn validation_suite_cumulenes_get_their_published_descriptors() {
    // Hanson et al., J. Chem. Inf. Model. 2018, 58, 1755, validation suite
    // records with allenes and cumulenes, and their published labels.
    for (record, source, expected) in [
        ("VS079", "ClC=[C@]=CCl", "2M 4M"),
        ("VS118", r"Br\C=C=C=C\Cl", "2E 5E"),
        ("VS135", r"C/C=C=C=C\C", "2Z 5Z"),
        ("VS141", r"C/C=C\C=C=[C@@]=C=CO", "2Z 3Z 4P 8P"),
        ("VS144", "NC(=[C@]=C(C)O)Br", "2P 4P"),
        ("VS154", "C/C=C=C=C/C=C/C", "2E 5E 6E 7E"),
        ("VS166", "ClC=C=[C@@]=C=CC(=O)O", "2P 6P"),
        ("VS231", "CC=[C@]=C1CC[C@H](CC1)CC", "2p 4p 7s"),
        ("VS232", "CC=[C@]=C1CCC(CC1)=[C@]=CC", "2m 4m 7m 11m"),
        ("VS243", "BrC=[C@@]=C([C@H](S)CC)[C@H](CC)S", "2m 4m 5R 9S"),
        (
            "VS063",
            "O[C@H]/1CCCCCCCCCCCCCCCCCCCCCCC[C@H]2CC1=C=C=C/CCCCCCCCCCCCCCCCC2",
            "2S 26R 28E 31E",
        ),
        (
            "VS078",
            "C1CCCCCCCCCCCCCCCCCCCC[C@@H]2CCCCCCCCCCCCCCCCCCCC(=[C@]=C1)C2",
            "22R 42P 44P",
        ),
        (
            "VS120",
            "O=C([C@@H]1CCCCCCCCCCCCCCCCCCCCCC[C@@H]2CCCCCCCCCCCCCCCCCC=[C@]=C1C2)O",
            "3R 26R 44P 46P",
        ),
        (
            "VS164",
            "C/1CCCCCCCCCCCCCCCCCCC[C@@H]2CC1=C=C=C/CCCCCCCCCCCCCCCCCCCCC2",
            "21R 23Z 26Z",
        ),
    ] {
        assert_eq!(labels(source), expected, "{record} {source}");
    }
}

#[test]
fn penta_2_3_diene_enantiomers_are_m_and_p() {
    // IUPAC 2013 P-93.5.1.1: (R)-penta-2,3-diene is (M), (S) is (P).
    assert_eq!(labels("CC=[C@]=CC"), "2M 4M");
    assert_eq!(labels("CC=[C@@]=CC"), "2P 4P");
    // The same enantiomer written from the other end, with the hydrogen
    // first, and with the @AL class.
    assert_eq!(
        canonical(&molecule("CC=[C@@]=CC")),
        canonical(&molecule("C(C)=[C@]=CC"))
    );
    for (source, same) in [
        ("CC=[C@]=CC", "CC=[C@AL1]=CC"),
        ("CC=[C@@]=CC", "CC=[C@AL2]=CC"),
        ("CC=[C@]=CC", "C(=[C@@]=CC)C"),
    ] {
        assert_eq!(
            canonical(&molecule(source)),
            canonical(&molecule(same)),
            "{source} {same}"
        );
    }
    assert_ne!(
        canonical(&molecule("CC=[C@]=CC")),
        canonical(&molecule("CC=[C@@]=CC"))
    );
}

#[test]
fn a_ranked_branch_allene_decides_a_center() {
    // The two branches of C5 differ only in their allenes' handedness. Of
    // opposite handedness, they make C5 pseudoasymmetric, and its label
    // follows them; of the same, C5 bears two equal branches.
    let unlike = labels("CC=[C@]=C[C@@H](F)C=[C@@]=CC");
    let mirrored = labels("CC=[C@@]=C[C@@H](F)C=[C@]=CC");
    assert_eq!(unlike.matches('M').count(), 2, "{unlike}");
    assert_eq!(unlike.matches('P').count(), 2, "{unlike}");
    let center = |labels: &str| {
        labels
            .split(' ')
            .find(|label| label.starts_with('5'))
            .map(str::to_owned)
    };
    assert!(
        matches!(center(&unlike).as_deref(), Some("5r" | "5s")),
        "{unlike}"
    );
    assert_ne!(center(&unlike), center(&mirrored), "{unlike} {mirrored}");
    let like = labels("CC=[C@]=C[C@@H](F)C=[C@]=CC");
    assert_eq!(center(&like), None, "{like}");
}

#[test]
fn an_end_with_two_equal_substituents_has_no_axis() {
    for (source, omitted) in [
        ("C=[C@]=CC", 1),
        ("CC(C)=[C@]=CC", 3),
        ("CC(C)=[C@@]=C(C)C", 3),
        ("CC=[C@]=C(C)C", 2),
    ] {
        let report = read_smiles_with_report(source).unwrap();
        let molecule = &report.topology;
        assert_eq!(molecule.stereo_elements().count(), 0, "{source}");
        assert_eq!(
            issue_messages(&report.issues),
            [format!(
                "The chirality mark on allene atom {} is not read. The allene cannot have a \
                 configuration.",
                omitted + 1
            )],
            "{source}"
        );
        assert_eq!(report.issues[0].severity(), Severity::Note, "{source}");
        assert_eq!(
            report.issues[0].atoms(),
            [AtomIndex::new(omitted)],
            "{source}"
        );
    }
    // 3-methylbuta-1,2-diene and 2-methylpenta-2,3-diene unmarked.
    for source in ["C=C=C(C)C", "CC=C=C(C)C"] {
        let molecule = molecule(source);
        assert_eq!(labels(source), "", "{source}");
        assert!(
            kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule)
                .unwrap()
                .is_empty(),
            "{source}"
        );
    }
}

#[test]
fn hexa_2_3_4_triene_is_e_or_z() {
    assert_eq!(labels("C/C=C=C=C/C"), "2E 5E");
    assert_eq!(labels(r"C/C=C=C=C\C"), "2Z 5Z");
    assert_eq!(labels(r"C\C=C=C=C\C"), "2E 5E");
    // The stereo sits on the middle bond, between the chain's ends.
    let molecule = molecule("C/C=C=C=C/C");
    let (_, element) = molecule.stereo_elements().next().unwrap();
    let StereoElementKind::DoubleBond(stereo) = &element.kind else {
        panic!("{element:?}");
    };
    let middle = molecule.bond(stereo.bond).unwrap();
    assert_eq!((middle.a().raw(), middle.b().raw()), (2, 3));
    assert_eq!((stereo.left.raw(), stereo.right.raw()), (1, 4));
    // Odd and even chains longer than three atoms.
    assert_eq!(labels("C/C=C=C=C=C=C/C"), "2E 7E");
    assert_eq!(labels("CC=C=[C@]=C=CC"), "2M 6M");
}

#[test]
fn ring_butatrienes_have_e_z_only_in_large_rings() {
    // A ring needs the chain's four atoms plus ten for an E butatriene.
    for (size, stereo) in [(8, false), (10, false), (13, false), (14, true), (16, true)] {
        let bridge = "C".repeat(size - 4);
        let marked = format!(r"C/1=C=C=C\{bridge}1");
        let report = read_smiles_with_report(&marked).unwrap();
        let molecule = &report.topology;
        assert_eq!(
            molecule.stereo_elements().count(),
            usize::from(stereo),
            "{marked}"
        );
        let omitted = (report.issues.iter())
            .filter(|issue| {
                issue
                    .message()
                    .starts_with("The directional marks on the double bond between")
            })
            .count();
        assert_eq!(
            omitted,
            usize::from(!stereo),
            "{marked}: {:#?}",
            issue_messages(&report.issues)
        );
        let plain = self::molecule(&format!("C1=C=C=C{bridge}1"));
        assert_eq!(
            kekule_chem::stereo::cleanup::detect_stereo_candidates(&plain)
                .unwrap()
                .len(),
            usize::from(stereo),
            "{size}"
        );
    }
    // A hexapentaene needs sixteen.
    let molecule = read_smiles_with_report(&format!(r"C/1=C=C=C=C=C\{}1", "C".repeat(9)))
        .unwrap()
        .topology;
    assert_eq!(molecule.stereo_elements().count(), 0);
    let molecule = read_smiles_with_report(&format!(r"C/1=C=C=C=C=C\{}1", "C".repeat(10)))
        .unwrap()
        .topology;
    assert_eq!(molecule.stereo_elements().count(), 1);
    // Allenes keep their axis from eight atoms on.
    assert_eq!(
        self::molecule("C1=[C@]=CCCCCC1").stereo_elements().count(),
        1
    );
}

/// Penta-2,3-diene with its chain on the x axis, C1 in the xy plane and C5
/// at `c5`.
fn pentadiene_positions(c5: Point3) -> Positions {
    test_positions(vec![
        Point3::new(-2.0, 1.1, 0.0),
        Point3::new(-1.3, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.3, 0.0, 0.0),
        c5,
    ])
}

#[test]
fn coordinates_give_each_enantiomer_and_nothing_when_flat() {
    // Seen along the axis, C1 up and C5 toward +z is clockwise: (P).
    for (c5, expected) in [
        (Point3::new(2.0, 0.0, 1.1), Some("CC=[C@@]=CC")),
        (Point3::new(2.0, 0.0, -1.1), Some("CC=[C@]=CC")),
        (Point3::new(2.0, 0.8, 0.8), Some("CC=[C@@]=CC")),
        // Flat, and nearly flat: no handedness is read.
        (Point3::new(2.0, 1.1, 0.0), None),
        (Point3::new(2.0, -1.1, 0.0), None),
        (Point3::new(2.0, -1.1, 1.0e-4), None),
    ] {
        let Rewrite {
            topology: stated,
            report: statement,
            ..
        } = state_coordinate_stereo(
            &read_smiles("CC=C=CC").unwrap(),
            &pentadiene_positions(c5),
            &Default::default(),
        )
        .unwrap();
        match expected {
            Some(expected) => {
                assert_eq!(statement.created_elements.len(), 1, "{c5:?}");
                assert_eq!(canonical(&stated), canonical(&molecule(expected)), "{c5:?}");
            }
            None => assert_eq!(stated.stereo_elements().count(), 0, "{c5:?}"),
        }
    }
    // A stored configuration the coordinates contradict is inverted.
    let Rewrite {
        topology: stated,
        report: statement,
        ..
    } = state_coordinate_stereo(
        &read_smiles("CC=[C@]=CC").unwrap(),
        &pentadiene_positions(Point3::new(2.0, 0.0, 1.1)),
        &Default::default(),
    )
    .unwrap();
    assert_eq!(statement.inverted_elements.len(), 1);
    assert_eq!(canonical(&stated), canonical(&molecule("CC=[C@@]=CC")));
}

#[test]
fn coordinates_read_odd_cumulenes_and_skip_near_linear_ends() {
    let positions = |c6_y: f64| {
        test_positions(vec![
            Point3::new(-2.0, 1.1, 0.0),
            Point3::new(-1.3, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.3, 0.0, 0.0),
            Point3::new(2.6, 0.0, 0.0),
            Point3::new(3.3, c6_y, 0.0),
        ])
    };
    for (c6_y, expected) in [(1.1, Some(r"C/C=C=C=C\C")), (-1.1, Some("C/C=C=C=C/C"))] {
        let stated = state_coordinate_stereo(
            &read_smiles("CC=C=C=CC").unwrap(),
            &positions(c6_y),
            &Default::default(),
        )
        .unwrap()
        .topology;
        assert_eq!(
            canonical(&stated),
            canonical(&molecule(expected.unwrap())),
            "{c6_y}"
        );
    }
    // A carrier along the axis gives nothing.
    let molecule = read_smiles("CC=C=C=CC").unwrap();
    let mut points = (0..6)
        .map(|index| Point3::new(1.3 * index as f64, 0.0, 0.0))
        .collect::<Vec<_>>();
    points[5] = Point3::new(7.8, 1.0e-4, 0.0);
    let stated = state_coordinate_stereo(&molecule, &test_positions(points), &Default::default())
        .unwrap()
        .topology;
    assert_eq!(stated.stereo_elements().count(), 0);
}

#[test]
fn edits_that_break_the_chain_or_equalize_an_end_prune_the_stereo() {
    let source = molecule("CC=[C@]=CC");
    // A chain bond made single leaves no allene.
    let mut editor = source.edit();
    let bond = source
        .bond_between(AtomIndex::new(2), AtomIndex::new(3))
        .unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo().len(), 1);
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.finish().unwrap().0.stereo_elements().count(), 0);
    // An end's hydrogen made a methyl repeats a substituent.
    let mut editor = source.edit();
    let carbon = editor.add_atom(carbon_atom()).unwrap();
    editor
        .add_bond(AtomIndex::new(1), carbon, BondOrder::Single)
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    let (edited, _) = editor.finish().unwrap();
    assert_eq!(
        edited.stereo_elements().count(),
        0,
        "{}",
        canonical(&edited)
    );
    // An ethyl in place of a methyl keeps the axis.
    let mut editor = source.edit();
    let carbon = editor.add_atom(carbon_atom()).unwrap();
    editor
        .add_bond(AtomIndex::new(4), carbon, BondOrder::Single)
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo(), []);
    prune_ineligible_stereo(&mut editor);
    let (edited, _) = editor.finish().unwrap();
    assert_eq!(allenes(&edited).len(), 1);
    // An end's single bond made double lengthens the chain to a butatriene.
    let mut editor = source.edit();
    let bond = source
        .bond_between(AtomIndex::new(0), AtomIndex::new(1))
        .unwrap();
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo().len(), 1);
    // Removing the middle atom ends the chain.
    let mut editor = source.edit();
    editor.remove_atom(AtomIndex::new(2)).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo().len(), 1);
    // A hexatriene's middle bond made single leaves two alkenes without
    // stereo.
    let triene = molecule(r"C/C=C=C=C\C");
    let mut editor = triene.edit();
    let bond = triene
        .bond_between(AtomIndex::new(2), AtomIndex::new(3))
        .unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo().len(), 1);
}

#[test]
fn a_structure_takes_allene_stereo_stated_from_its_coordinates() {
    let positions = pentadiene_positions(Point3::new(2.0, 0.0, 1.1));
    let structure = Structure::new(read_smiles("CC=C=CC").unwrap(), positions.clone()).unwrap();
    let Rewrite {
        topology: stated,
        edit_map: map,
        ..
    } = state_coordinate_stereo(structure.topology(), &positions, &Default::default()).unwrap();
    let edited = structure.edited(stated, &map, &[]).unwrap();
    assert_eq!(edited.positions(), structure.positions());
    let molecule = edited.topology();
    assert_eq!(allenes(molecule).len(), 1);
    assert_eq!(
        canonical(molecule),
        canonical(&self::molecule("CC=[C@@]=CC"))
    );
}
