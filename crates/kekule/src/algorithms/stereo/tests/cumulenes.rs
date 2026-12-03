//! Allene and cumulene stereo: SMILES, coordinates, Molfile, native files,
//! CIP descriptors and edits.

use crate::math::Point3;
use crate::molecule::{
    AlleneStereo, AtomId, BondOrder, Molecule, StereoElementKind, StereoGroupKind,
};
use crate::stereo::coordinates::state_coordinate_stereo;
use crate::structure::Structure;
use crate::test_fixtures::{
    perceive, read_molfile, read_molfile_with_report, read_smiles, read_smiles_with_report,
    test_positions,
};
use crate::{molfile, native, smiles as smiles_api, stereo as stereo_api};

fn molecule(source: &str) -> Molecule {
    let mut molecule =
        read_smiles(source).unwrap_or_else(|error| panic!("{source} reads: {error}"));
    perceive(&mut molecule).unwrap();
    molecule
}

fn canonical(molecule: &Molecule) -> String {
    smiles_api::write(molecule, smiles_api::SmilesWriteOptions::canonical()).unwrap()
}

fn isomeric(molecule: &Molecule) -> String {
    smiles_api::write(molecule, smiles_api::SmilesWriteOptions::isomeric()).unwrap()
}

fn allenes(molecule: &Molecule) -> Vec<AlleneStereo> {
    molecule
        .stereo_elements()
        .filter_map(|(_, element)| match &element.kind {
            StereoElementKind::Allene(stereo) => Some(stereo.clone()),
            _ => None,
        })
        .collect()
}

/// The CIP descriptors in the validation suite's notation: each at the
/// one-based number of its center, or of both ends of a double bond,
/// cumulene or allene, in atom order.
fn labels(source: &str) -> String {
    let mut molecule = molecule(source);
    stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    let cip = molecule.perception().cip().unwrap();
    let mut labels = Vec::new();
    for (id, element) in molecule.stereo_elements() {
        let Some(descriptor) = cip.cip_descriptor(id) else {
            continue;
        };
        let atoms = match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
            StereoElementKind::DoubleBond(stereo) => vec![stereo.left, stereo.right],
            StereoElementKind::Allene(stereo) => vec![stereo.left, stereo.right],
            StereoElementKind::Axis(_) => unreachable!("no atropisomer here"),
        };
        labels.extend(atoms.into_iter().map(|atom| (atom.raw() + 1, descriptor)));
    }
    labels.sort_by_key(|(atom, _)| *atom);
    labels
        .iter()
        .map(|(atom, descriptor)| format!("{atom}{descriptor}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// The descriptors of [`labels`] without their atom numbers, sorted.
fn descriptors(source: &str) -> Vec<String> {
    let mut descriptors = labels(source)
        .split(' ')
        .map(|label| {
            label
                .trim_start_matches(|c: char| c.is_ascii_digit())
                .to_owned()
        })
        .collect::<Vec<_>>();
    descriptors.sort();
    descriptors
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
        let (molecule, report) = read_smiles_with_report(source).unwrap();
        assert_eq!(molecule.stereo_elements().count(), 0, "{source}");
        assert_eq!(
            report.omitted_allene_stereo(),
            [AtomId::new(omitted)],
            "{source}"
        );
    }
    // 3-methylbuta-1,2-diene and 2-methylpenta-2,3-diene unmarked.
    for source in ["C=C=C(C)C", "CC=C=C(C)C"] {
        let molecule = molecule(source);
        assert_eq!(labels(source), "", "{source}");
        assert!(
            stereo_api::cleanup::detect_stereo_candidates(&molecule, Default::default())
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
fn allene_class_marks_must_name_an_allene() {
    for source in ["C[C@AL1](F)(Cl)Br", "CC=C=[C@AL1]=CC", "C=C[C@AL2]C=C"] {
        let error = smiles_api::parse_str(source, Default::default())
            .unwrap()
            .interpret(Default::default())
            .err();
        assert!(error.is_some(), "{source}");
    }
    let error = smiles_api::parse_str("CC=[C@TH1]=CC", Default::default())
        .unwrap()
        .interpret(Default::default())
        .err();
    assert!(error.is_some());
}

#[test]
fn smiles_round_trips_keep_the_axis() {
    for source in [
        "CC=[C@]=CC",
        "CC=[C@@]=CC",
        "ClC=[C@]=CCl",
        "NC(=[C@]=C(C)O)Br",
        "OC(=O)C=[C@@]=CC1CC1",
        "C1=[C@]=CCCCCCC1",
        "CC=C=[C@@]=C=CC",
        "CC=[C@]=C1CCC(CC1)=[C@]=CC",
        r"C/C=C=C=C\C",
        "C/C=C=C=C=C=C/C",
        r"F/C=C/C=[C@]=CC",
    ] {
        let original = molecule(source);
        assert!(original.stereo_elements().next().is_some(), "{source}");
        let canonical_text = canonical(&original);
        for written in [isomeric(&original), canonical_text.clone()] {
            let reread = molecule(&written);
            assert_eq!(canonical(&reread), canonical_text, "{source} -> {written}");
            assert_eq!(
                descriptors(&written),
                descriptors(source),
                "{source} -> {written}"
            );
        }
    }
    // Small rings have no allene stereo; their marks are dropped and
    // reported.
    let (molecule, report) = read_smiles_with_report("C1=[C@]=CCCC1").unwrap();
    assert_eq!(molecule.stereo_elements().count(), 0);
    assert_eq!(report.omitted_allene_stereo(), [AtomId::new(1)]);
}

#[test]
fn canonical_smiles_is_the_same_from_every_writing() {
    // The neighbors of both ends in written order, reversed, are an even
    // permutation; one end's swapped, an odd one.
    let expected = canonical(&molecule("CC=[C@]=CC(=O)O"));
    assert_ne!(canonical(&molecule("CC=[C@@]=CC(=O)O")), expected);
    for source in [
        "OC(=O)C=[C@]=CC",
        "C(C(=O)O)=[C@@]=CC",
        "C(=[C@@]=CC)C(O)=O",
        "CC=[C@]=CC(O)=O",
    ] {
        assert_eq!(canonical(&molecule(source)), expected, "{source}");
    }
}

#[test]
fn enhanced_groups_hold_allenes() {
    for (source, kind) in [
        ("CC=[C@]=CC |&1:2|", StereoGroupKind::And),
        ("CC=[C@]=CC |o1:2|", StereoGroupKind::Or),
        ("CC=[C@]=C[C@H](F)Cl |&1:2,4|", StereoGroupKind::And),
    ] {
        let original = molecule(source);
        let (_, group) = original.stereo_groups().next().unwrap();
        assert_eq!(group.kind, kind, "{source}");
        let written = canonical(&original);
        assert!(written.contains('|'), "{source} -> {written}");
        assert_eq!(canonical(&molecule(&written)), written, "{source}");
    }
    // A group's joint inversion is the same racemate.
    assert_eq!(
        canonical(&molecule("CC=[C@]=C[C@H](F)Cl |&1:2,4|")),
        canonical(&molecule("CC=[C@@]=C[C@@H](F)Cl |&1:2,4|"))
    );
    assert_ne!(
        canonical(&molecule("CC=[C@]=C[C@H](F)Cl |&1:2,4|")),
        canonical(&molecule("CC=[C@]=C[C@@H](F)Cl |&1:2,4|"))
    );
}

/// Penta-2,3-diene with its chain on the x axis, C1 in the xy plane and C5
/// at `c5`.
fn pentadiene_positions(c5: Point3) -> crate::structure::Positions {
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
        let mut editor = read_smiles("CC=C=CC").unwrap().to_editor();
        let statement =
            state_coordinate_stereo(&mut editor, &pentadiene_positions(c5), Default::default())
                .unwrap();
        let stated = editor.finish().unwrap();
        match expected {
            Some(expected) => {
                assert_eq!(statement.created_elements().len(), 1, "{c5:?}");
                assert_eq!(canonical(&stated), canonical(&molecule(expected)), "{c5:?}");
            }
            None => assert_eq!(stated.stereo_elements().count(), 0, "{c5:?}"),
        }
    }
    // A stored configuration the coordinates contradict is inverted.
    let mut editor = read_smiles("CC=[C@]=CC").unwrap().to_editor();
    let statement = state_coordinate_stereo(
        &mut editor,
        &pentadiene_positions(Point3::new(2.0, 0.0, 1.1)),
        Default::default(),
    )
    .unwrap();
    assert_eq!(statement.inverted_elements().len(), 1);
    assert_eq!(
        canonical(&editor.finish().unwrap()),
        canonical(&molecule("CC=[C@@]=CC"))
    );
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
        let mut editor = read_smiles("CC=C=C=CC").unwrap().to_editor();
        state_coordinate_stereo(&mut editor, &positions(c6_y), Default::default()).unwrap();
        let stated = editor.finish().unwrap();
        assert_eq!(
            canonical(&stated),
            canonical(&molecule(expected.unwrap())),
            "{c6_y}"
        );
    }
    // A carrier along the axis gives nothing.
    let mut editor = read_smiles("CC=C=C=CC").unwrap().to_editor();
    let mut points = (0..6)
        .map(|index| Point3::new(1.3 * index as f64, 0.0, 0.0))
        .collect::<Vec<_>>();
    points[5] = Point3::new(7.8, 1.0e-4, 0.0);
    state_coordinate_stereo(&mut editor, &test_positions(points), Default::default()).unwrap();
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 0);
}

fn structure(source: &str, points: Vec<Point3>) -> Structure {
    Structure::from_molecule(molecule(source), &test_positions(points)).unwrap()
}

fn molfiles(structure: &Structure) -> [String; 2] {
    [
        molfile::MolfileWriteVersion::V2000,
        molfile::MolfileWriteVersion::V3000,
    ]
    .map(|version| {
        molfile::write(
            structure,
            molfile::MolfileWriteOptions::default().with_version(version),
        )
        .unwrap_or_else(|error| panic!("{version:?}: {error}"))
        .0
    })
}

#[test]
fn molfiles_round_trip_allenes_drawn_flat_and_in_3d() {
    // A zigzag drawing: the writer wedges one end, and the reader lifts it.
    let flat = vec![
        Point3::new(-2.0, 1.0, 0.0),
        Point3::new(-1.3, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.3, 0.0, 0.0),
        Point3::new(2.0, 1.0, 0.0),
    ];
    let spatial = vec![
        Point3::new(-2.0, 1.1, 0.0),
        Point3::new(-1.3, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.3, 0.0, 0.0),
        Point3::new(2.0, 0.0, 1.1),
    ];
    for source in ["CC=[C@]=CC", "CC=[C@@]=CC"] {
        let expected = canonical(&molecule(source));
        for written in molfiles(&structure(source, flat.clone())) {
            assert!(
                written.contains("  1") || written.contains("CFG"),
                "{written}"
            );
            let reread = read_molfile(&written).unwrap();
            assert_eq!(canonical(&reread), expected, "{written}");
        }
    }
    // Coordinates that show the stored enantiomer round trip; the other is
    // refused, not written inverted.
    let expected = canonical(&molecule("CC=[C@@]=CC"));
    for written in molfiles(&structure("CC=[C@@]=CC", spatial.clone())) {
        assert_eq!(canonical(&read_molfile(&written).unwrap()), expected);
    }
    assert!(molfile::write(
        &structure("CC=[C@]=CC", spatial),
        molfile::MolfileWriteOptions::default()
    )
    .is_err());
    // An odd cumulene is read from its drawing.
    let triene = vec![
        Point3::new(-2.0, 1.0, 0.0),
        Point3::new(-1.3, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.3, 0.0, 0.0),
        Point3::new(2.6, 0.0, 0.0),
        Point3::new(3.3, 1.0, 0.0),
    ];
    let expected = canonical(&molecule(r"C/C=C=C=C\C"));
    for written in molfiles(&structure(r"C/C=C=C=C\C", triene)) {
        assert_eq!(canonical(&read_molfile(&written).unwrap()), expected);
    }
}

/// Penta-2,3-diene drawn flat with both methyls up and the bond from C4
/// to C5 marked `stereo` (1 wedge, 6 hash, 4 either).
fn wedged_pentadiene(stereo: u8) -> String {
    format!(
        "allene\nkekule\n\n  5  4  0  0  0  0            999 V2000\n   -2.0000    1.0000    0.0000 C   0  0  0  0  0  0\n   -1.3000    0.0000    0.0000 C   0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0\n    2.0000    1.0000    0.0000 C   0  0  0  0  0  0\n  1  2  1  0  0  0  0\n  2  3  2  0  0  0  0\n  3  4  2  0  0  0  0\n  4  5  1  {stereo}  0  0  0\nM  END\n"
    )
}

#[test]
fn molfile_wedges_at_an_allene_end_read_its_handedness() {
    // A wedge puts C5 toward the viewer: seen along the axis, C1 up and C5
    // toward +z is clockwise, (P). A hash gives (M).
    let p = read_molfile(&wedged_pentadiene(1)).unwrap();
    assert_eq!(canonical(&p), canonical(&molecule("CC=[C@@]=CC")));
    let m = read_molfile(&wedged_pentadiene(6)).unwrap();
    assert_eq!(canonical(&m), canonical(&molecule("CC=[C@]=CC")));
    // A wavy bond states an unknown configuration.
    let either = read_molfile(&wedged_pentadiene(4)).unwrap();
    assert_eq!(allenes(&either).len(), 1);
    assert_eq!(allenes(&either)[0].orientation, None);
    // No mark: nothing is read from a flat drawing.
    let (plain, _) = read_molfile_with_report(&wedged_pentadiene(0)).unwrap();
    assert_eq!(plain.stereo_elements().count(), 0);
}

#[test]
fn native_files_keep_allenes_and_cumulenes() {
    for source in [
        "CC=[C@]=CC",
        "CC=[C@@]=CC |o1:2|",
        r"C/C=C=C=C\C",
        "CC=C=[C@@]=C=CC",
    ] {
        let original = molecule(source);
        let bytes = native::write(&original, native::NativeWriteOptions::default()).unwrap();
        let decoded = native::read(bytes.as_slice(), native::NativeReadOptions::default())
            .unwrap()
            .into_molecule()
            .unwrap();
        assert_eq!(
            decoded.stereo_elements().collect::<Vec<_>>(),
            original.stereo_elements().collect::<Vec<_>>(),
            "{source}"
        );
        assert_eq!(canonical(&decoded), canonical(&original), "{source}");
    }
}

#[test]
fn edits_that_break_the_chain_or_equalize_an_end_prune_the_stereo() {
    let source = molecule("CC=[C@]=CC");
    // A chain bond made single leaves no allene.
    let mut editor = source.to_editor();
    let bond = source.bond_between(AtomId::new(2), AtomId::new(3)).unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    assert_eq!(editor.take_pruned_stereo_elements().len(), 1);
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 0);
    // An end's hydrogen made a methyl repeats a substituent.
    let mut editor = source.to_editor();
    let carbon = editor.add_atom(crate::test_fixtures::carbon()).unwrap();
    editor
        .add_bond(AtomId::new(1), carbon, BondOrder::Single)
        .unwrap();
    let edited = editor.finish().unwrap();
    assert_eq!(
        edited.stereo_elements().count(),
        0,
        "{}",
        canonical(&edited)
    );
    // An ethyl in place of a methyl keeps the axis.
    let mut editor = source.to_editor();
    let carbon = editor.add_atom(crate::test_fixtures::carbon()).unwrap();
    editor
        .add_bond(AtomId::new(4), carbon, BondOrder::Single)
        .unwrap();
    assert_eq!(editor.take_pruned_stereo_elements(), []);
    let edited = editor.finish().unwrap();
    assert_eq!(allenes(&edited).len(), 1);
    // An end's single bond made double lengthens the chain to a butatriene.
    let mut editor = source.to_editor();
    let bond = source.bond_between(AtomId::new(0), AtomId::new(1)).unwrap();
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    assert_eq!(editor.take_pruned_stereo_elements().len(), 1);
    // Removing the middle atom ends the chain.
    let mut editor = source.to_editor();
    editor.delete_atom(AtomId::new(2)).unwrap();
    assert_eq!(editor.take_pruned_stereo_elements().len(), 1);
    // A hexatriene's middle bond made single leaves two alkenes without
    // stereo.
    let triene = molecule(r"C/C=C=C=C\C");
    let mut editor = triene.to_editor();
    let bond = triene.bond_between(AtomId::new(2), AtomId::new(3)).unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    assert_eq!(editor.take_pruned_stereo_elements().len(), 1);
}

#[test]
fn a_structure_instance_takes_allene_stereo_stated_from_its_coordinates() {
    let positions = pentadiene_positions(Point3::new(2.0, 0.0, 1.1));
    let structure = Structure::from_molecule(read_smiles("CC=C=CC").unwrap(), &positions).unwrap();
    let instance = structure.topology().instances().next().unwrap().id();
    let mut draft = structure
        .topology()
        .instance(instance)
        .unwrap()
        .molecule()
        .to_editor();
    state_coordinate_stereo(&mut draft, &positions, Default::default()).unwrap();
    let stated = draft.finish().unwrap();
    let mut editor = structure.to_editor();
    editor
        .replace_source_instance_stereo_from(instance, &stated)
        .unwrap();
    let edited = editor.finish().unwrap();
    let molecule = edited.topology().instance(instance).unwrap().molecule();
    assert_eq!(allenes(molecule).len(), 1);
    assert_eq!(
        canonical(molecule),
        canonical(&self::molecule("CC=[C@@]=CC"))
    );
}

#[test]
fn ring_butatrienes_have_e_z_only_in_large_rings() {
    // A ring needs the chain's four atoms plus ten for an E butatriene.
    for (size, stereo) in [(8, false), (10, false), (13, false), (14, true), (16, true)] {
        let bridge = "C".repeat(size - 4);
        let marked = format!(r"C/1=C=C=C\{bridge}1");
        let (molecule, report) = read_smiles_with_report(&marked).unwrap();
        assert_eq!(
            molecule.stereo_elements().count(),
            usize::from(stereo),
            "{marked}"
        );
        assert_eq!(
            report.omitted_double_bond_stereo().len(),
            usize::from(!stereo),
            "{marked}"
        );
        let plain = self::molecule(&format!("C1=C=C=C{bridge}1"));
        assert_eq!(
            stereo_api::cleanup::detect_stereo_candidates(&plain, Default::default())
                .unwrap()
                .len(),
            usize::from(stereo),
            "{size}"
        );
    }
    // A hexapentaene needs sixteen.
    let (molecule, _) =
        read_smiles_with_report(&format!(r"C/1=C=C=C=C=C\{}1", "C".repeat(9))).unwrap();
    assert_eq!(molecule.stereo_elements().count(), 0);
    let (molecule, _) =
        read_smiles_with_report(&format!(r"C/1=C=C=C=C=C\{}1", "C".repeat(10))).unwrap();
    assert_eq!(molecule.stereo_elements().count(), 1);
    // Allenes keep their axis from eight atoms on.
    assert_eq!(
        self::molecule("C1=[C@]=CCCCCC1").stereo_elements().count(),
        1
    );
}

#[test]
fn chirality_inside_a_cumulated_chain_names_the_allene_rule() {
    for source in ["CC=[C@]=C=O", "CC=[C@]=C=[C@]=CC", "CC=C=[C@]=C=C=CC"] {
        let error = smiles_api::parse_str(source, Default::default())
            .unwrap()
            .interpret(Default::default())
            .err()
            .unwrap_or_else(|| panic!("{source} reads"));
        assert!(
            crate::test_fixtures::chain_text(&error).contains("not the middle atom of an allene"),
            "{source}: {error}"
        );
    }
}
