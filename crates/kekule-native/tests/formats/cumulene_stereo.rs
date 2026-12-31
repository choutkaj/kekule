//! Allene and cumulene stereo in SMILES, Molfile and native files.

use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::smiles as smiles_api;
use kekule_core::diagnostics::{FormatStage, Severity};
use kekule_core::math::Point3;
use kekule_core::stereo::{AlleneStereo, StereoElementKind, StereoGroupKind};
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, Topology};
use kekule_io::molfile;
use kekule_native::native;

use crate::support::{
    cip_descriptors as descriptors, issue_messages, positions as test_positions, read_smiles,
    read_smiles_with_report,
};

fn molecule(source: &str) -> Topology {
    read_smiles(source).unwrap_or_else(|error| panic!("{source} reads: {error}"))
}

/// Writes `molecule` with its default perception.
fn write(molecule: &Topology, options: smiles_api::SmilesWriteOptions) -> String {
    let perception = Perception::of(molecule).unwrap();
    smiles_api::write(Perceived::new(molecule, &perception).unwrap(), options)
        .map(|(text, _)| text)
        .unwrap()
}

fn canonical(molecule: &Topology) -> String {
    write(molecule, smiles_api::SmilesWriteOptions::canonical())
}

fn isomeric(molecule: &Topology) -> String {
    write(molecule, smiles_api::SmilesWriteOptions::isomeric())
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

fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input, &Default::default())?
        .structure
        .shared_topology();
    assert_eq!(topology.molecule_count(), 1, "one molecule");
    Ok(std::sync::Arc::unwrap_or_clone(topology))
}

fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, molfile::MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read(input, &Default::default())?;
    assert_eq!(
        read.structure.topology().molecule_count(),
        1,
        "one molecule"
    );
    Ok((read.structure.topology().clone(), read))
}

/// An error with its chain of causes.
fn chain_text(error: &(dyn std::error::Error + 'static)) -> String {
    let mut text = error.to_string();
    let mut source = error.source();
    while let Some(cause) = source {
        text.push_str(": ");
        text.push_str(&cause.to_string());
        source = cause.source();
    }
    text
}

#[test]
fn allene_class_marks_must_name_an_allene() {
    for source in ["C[C@AL1](F)(Cl)Br", "CC=C=[C@AL1]=CC", "C=C[C@AL2]C=C"] {
        let error = smiles_api::read(source, &Default::default()).err();
        assert_eq!(
            error.map(|error| error.stage()),
            Some(FormatStage::Interpret),
            "{source}"
        );
    }
    let error = smiles_api::read("CC=[C@TH1]=CC", &Default::default()).err();
    assert_eq!(
        error.map(|error| error.stage()),
        Some(FormatStage::Interpret)
    );
}

#[test]
fn chirality_inside_a_cumulated_chain_names_the_allene_rule() {
    for source in ["CC=[C@]=C=O", "CC=[C@]=C=[C@]=CC", "CC=C=[C@]=C=C=CC"] {
        let error = smiles_api::read(source, &Default::default())
            .err()
            .unwrap_or_else(|| panic!("{source} reads"));
        assert_eq!(error.stage(), FormatStage::Interpret, "{source}: {error}");
        assert!(
            chain_text(&error).contains("not the middle atom of an allene"),
            "{source}: {error}"
        );
    }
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
    let report = read_smiles_with_report("C1=[C@]=CCCC1").unwrap();
    assert_eq!(report.topology.stereo_elements().count(), 0);
    assert_eq!(
        issue_messages(&report.issues),
        [
            "The chirality mark on allene atom 2 is not read. The allene cannot have a \
          configuration."
        ]
    );
    assert_eq!(report.issues[0].severity(), Severity::Note);
    assert_eq!(report.issues[0].atoms(), [AtomIndex::new(1)]);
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

fn structure(source: &str, points: Vec<Point3>) -> Structure {
    Structure::new(molecule(source), test_positions(points)).unwrap()
}

fn molfiles(structure: &Structure) -> [String; 2] {
    [
        molfile::MolfileWriteVersion::V2000,
        molfile::MolfileWriteVersion::V3000,
    ]
    .map(|version| {
        molfile::write(
            structure,
            molfile::MolfileWriteOptions {
                version,
                ..molfile::MolfileWriteOptions::default()
            },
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
        let bytes = native::write(&original, native::NativeWriteOptions::default())
            .unwrap()
            .0;
        let decoded = native::read(bytes.as_slice(), native::NativeReadOptions::default())
            .unwrap()
            .into_topology()
            .unwrap();
        assert_eq!(
            decoded.stereo_elements().collect::<Vec<_>>(),
            original.stereo_elements().collect::<Vec<_>>(),
            "{source}"
        );
        assert_eq!(canonical(&decoded), canonical(&original), "{source}");
    }
}
