use crate::diagnostics::{DiagnosticKind, SourceLocation, UnsupportedContent};
use crate::math::Point3;
use crate::molecule::{
    Atom, AtomId, AtomRadical, BondId, BondOrder, DoubleBondOrientation, DoubleBondStereo, Element,
    ImplicitHydrogens, Molecule, MoleculeEditor, StereoCarrier, StereoDescriptor, StereoElement,
    StereoElementKind, TetrahedralOrientation, TetrahedralStereo,
};
use crate::properties::{PropertyKey, PropertyValue};
use crate::structure::{Positions, Structure};
use crate::test_fixtures::{
    assert_all_stale, carbon, molfile_failure, oxygen, perceive, read_molfile,
    read_molfile_with_report, read_smiles, test_positions, FailureStage,
    MolfileInterpretationTestExt, SdfRecordTestExt,
};
use crate::{molfile, sdf, smiles as smiles_api, stereo as stereo_api};
use std::num::{NonZeroU16, NonZeroU32};

#[test]
fn v3000_fixed_hydrogens_use_molecular_valence_not_query_constraints() {
    for source in ["[CH4]", "[NH4+]", "[nH]1cccc1", "F[C@H](Cl)Br"] {
        let original = read_smiles(source).unwrap();
        let written = if source == "F[C@H](Cl)Br" {
            let structure = Structure::from_molecule(
                original.clone(),
                &test_positions(vec![
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::origin(),
                    Point3::new(-1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                ]),
            )
            .unwrap();
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V3000),
            )
            .unwrap()
            .0
        } else {
            molfile::write(
                &original,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V3000),
            )
            .unwrap()
            .0
        };
        assert!(!written.contains("HCOUNT="), "{written}");
        assert!(written.contains("VAL="), "{written}");
        let actual = read_molfile(&written).unwrap();
        let hydrogens = |molecule: &Molecule| {
            molecule
                .atoms()
                .map(|(_, atom)| atom.hydrogens)
                .collect::<Vec<_>>()
        };
        assert_eq!(hydrogens(&actual), hydrogens(&original), "{source}");
    }
}

#[test]
fn v3000_structure_writers_preserve_free_format_coordinate_precision() {
    let source = "precision\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.709510123456789 -0.242001234567891 0.000000123456789 1000\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
    let document = molfile::parse_str(source, Default::default()).unwrap();
    let interpreted = document.interpret(Default::default()).unwrap();
    let structure = interpreted.structure();
    let expected = structure
        .position(structure.topology().atom_ids()[0])
        .unwrap()
        .value_in(crate::units::ANGSTROM)
        .unwrap();
    let check = |actual: &crate::structure::Structure| {
        let point = actual
            .position(actual.topology().atom_ids()[0])
            .unwrap()
            .value_in(crate::units::ANGSTROM)
            .unwrap();
        for (actual, expected) in [
            (point.x, expected.x),
            (point.y, expected.y),
            (point.z, expected.z),
        ] {
            assert!(
                (actual - expected).abs() <= 16.0 * f64::EPSILON * expected.abs(),
                "{actual} != {expected}"
            );
        }
    };
    // The map exceeds the V2000 limit, so Auto must use fresh V3000 geometry.
    assert!(molfile::write(
        structure,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V2000)
    )
    .is_err());
    let direct = molfile::write(
        structure,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .unwrap()
    .0;
    let parsed = molfile::parse_str(&direct, Default::default()).unwrap();
    check(parsed.interpret(Default::default()).unwrap().structure());
    for version in [
        molfile::MolfileWriteVersion::V3000,
        molfile::MolfileWriteVersion::Auto,
    ] {
        let options = molfile::MolfileWriteOptions::default().with_version(version);
        let text = molfile::write(structure, options).unwrap().0;
        assert!(text.lines().nth(3).unwrap().ends_with("V3000"));
        let mut sink = Vec::new();
        molfile::write_to(&mut sink, structure, options).unwrap();
        assert_eq!(sink, text.as_bytes());
        let parsed = molfile::parse_str(&text, Default::default()).unwrap();
        check(parsed.interpret(Default::default()).unwrap().structure());
        let text = sdf::write(
            [structure],
            sdf::SdfWriteOptions::from(
                molfile::MolfileWriteOptions::default().with_version(version),
            ),
        )
        .unwrap()
        .0;
        let parsed = sdf::parse_str(&text, Default::default()).unwrap();
        check(
            parsed.records()[0]
                .interpret(Default::default())
                .unwrap()
                .structure(),
        );
    }
}

#[test]
fn v3000_stereo_projection_uses_unrounded_coordinates() {
    let source = "small drawing\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 4 3 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 F -0.00001 0.00001 0 0\nM  V30 2 C 0 0 0 0\nM  V30 3 C 0.00001 0 0 0\nM  V30 4 F 0.00002 -0.00001 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 2 2 3\nM  V30 3 1 3 4\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
    let document = molfile::parse_str(source, Default::default()).unwrap();
    let interpreted = document.interpret(Default::default()).unwrap();
    let molecule = interpreted.molecules().next().unwrap();
    let expected = &molecule.stereo_elements().next().unwrap().1.kind;
    assert!(
        matches!(expected, StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_some())
    );
    // Four-place rounding collapses the drawing and cannot preserve its E/Z.
    assert!(molfile::write(
        interpreted.structure(),
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V2000)
    )
    .is_err());
    for version in [
        molfile::MolfileWriteVersion::V3000,
        molfile::MolfileWriteVersion::Auto,
    ] {
        let text = molfile::write(
            interpreted.structure(),
            molfile::MolfileWriteOptions::default().with_version(version),
        )
        .unwrap()
        .0;
        assert!(text.lines().nth(3).unwrap().ends_with("V3000"));
        let reparsed = read_molfile(&text).unwrap();
        assert_eq!(&reparsed.stereo_elements().next().unwrap().1.kind, expected);
    }
}

fn atom_cfg_tetrahedron(cfg: u8, fourth: Option<&str>) -> String {
    let atoms = if fourth.is_some() { 5 } else { 4 };
    let extra_atom = fourth
        .map(|symbol| format!("M  V30 15 {symbol} 0 -1 0 0\n"))
        .unwrap_or_default();
    let extra_bond = fourth.map(|_| "M  V30 4 1 99 15\n").unwrap_or_default();
    // Deliberately nonmonotonic atom serials and bond rows: parity follows
    // atom-block position, not serial number or incident-bond insertion order.
    format!("parity\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {atoms} {} 0 0 0\nM  V30 BEGIN ATOM\nM  V30 99 C 0 0 0 0 CFG={cfg}\nM  V30 20 F 1 0 0 0\nM  V30 70 Cl -1 0 0 0\nM  V30 4 Br 0 1 0 0\n{extra_atom}M  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 3 1 99 4\nM  V30 1 1 99 20\nM  V30 2 1 99 70\n{extra_bond}M  V30 END BOND\nM  V30 END CTAB\nM  END\n", atoms - 1)
}

#[test]
fn v3000_atom_cfg_preserves_parity_unknown_and_atom_block_order() {
    // Reference: RDKit 2026.03.6 AssignAtomChiralTagsFromMolParity,
    // followed by rdCIPLabeler.AssignCIPLabels (the default reader only
    // retains molParity, so the explicit parity conversion is required).
    for (fourth, expected) in [
        (None, StereoDescriptor::S),
        (Some("I"), StereoDescriptor::R),
        (Some("H"), StereoDescriptor::S),
    ] {
        for cfg in 0..=3 {
            let source = atom_cfg_tetrahedron(cfg, fourth);
            let (mut molecule, report) = read_molfile_with_report(&source).unwrap();
            assert!(molecule.perception().valence().is_none());
            assert_eq!(
                report.created_stereo_elements().len(),
                usize::from(cfg != 0)
            );
            if cfg == 0 {
                continue;
            }
            assert_eq!(
                molecule
                    .stereo_elements()
                    .next()
                    .unwrap()
                    .1
                    .is_explicitly_unknown(),
                cfg == 3
            );
            perceive(&mut molecule).unwrap();
            let assigned =
                stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
            if cfg == 3 {
                assert!(assigned.assigned.is_empty());
            } else {
                let expected = if cfg == 1 {
                    expected
                } else if expected == StereoDescriptor::R {
                    StereoDescriptor::S
                } else {
                    StereoDescriptor::R
                };
                assert_eq!(assigned.assigned[0].descriptor, expected);
            }
            let document = molfile::parse_str(&source, Default::default()).unwrap();
            let interpreted = document.interpret(Default::default()).unwrap();
            for output in [
                molfile::write(
                    interpreted.structure(),
                    molfile::MolfileWriteOptions::default()
                        .with_version(molfile::MolfileWriteVersion::V2000),
                )
                .unwrap()
                .0,
                molfile::write(
                    interpreted.structure(),
                    molfile::MolfileWriteOptions::default()
                        .with_version(molfile::MolfileWriteVersion::V3000),
                )
                .unwrap()
                .0,
            ] {
                let mut reread = read_molfile(&output).unwrap();
                perceive(&mut reread).unwrap();
                assert_eq!(
                    stereo_api::cip::assign_cip_descriptors(&mut reread, Default::default())
                        .unwrap()
                        .assigned,
                    assigned.assigned
                );
            }
        }
    }
    for cfg in ["4", "-1", "1 CFG=1"] {
        assert!(molfile::parse_str(
            &atom_cfg_tetrahedron(1, None).replace("CFG=1", &format!("CFG={cfg}")),
            Default::default()
        )
        .is_err());
    }
}

#[test]
fn v3000_atom_cfg_yields_to_contradicting_3d_coordinates() {
    // Reference, by hand: with H pointing away, F -> Cl -> Br (atom-block
    // order) runs counterclockwise, which CTfile defines as even parity
    // (CFG=2), and Br -> Cl -> F runs clockwise, so the coordinates are (R).
    let source = |cfg: u8| {
        format!("parity\n  kekule            3D\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 5 4 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 CFG={cfg}\nM  V30 2 F 0.6 0.6 0.6 0\nM  V30 3 Cl 0.6 -0.6 -0.6 0\nM  V30 4 Br -0.6 0.6 -0.6 0\nM  V30 5 H -0.6 -0.6 0.6 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 1 1 3\nM  V30 3 1 1 4\nM  V30 4 1 1 5\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n")
    };
    for (cfg, descriptor, contradicted) in [
        (0, Some(StereoDescriptor::R), false),
        (1, Some(StereoDescriptor::R), true),
        (2, Some(StereoDescriptor::R), false),
        // An explicitly unknown parity is an assertion the coordinates keep.
        (3, None, false),
    ] {
        let (mut molecule, report) = read_molfile_with_report(&source(cfg)).unwrap();
        match report.issues() {
            [] => assert!(!contradicted, "CFG={cfg}"),
            [issue] => {
                assert!(contradicted, "CFG={cfg}");
                assert_eq!(issue.severity(), crate::diagnostics::Severity::Note);
                assert!(issue.message().contains("contradicts its 3D coordinates"));
                assert_eq!(
                    issue.location(),
                    Some(crate::diagnostics::SourceLocation::at_line(8))
                );
                assert_eq!(issue.atoms(), [crate::topology::TopologyAtomIndex::new(0)]);
            }
            issues => panic!("CFG={cfg}: {issues:?}"),
        }
        perceive(&mut molecule).unwrap();
        let assigned =
            stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
        assert_eq!(
            assigned
                .assigned
                .iter()
                .map(|assignment| assignment.descriptor)
                .collect::<Vec<_>>(),
            descriptor.into_iter().collect::<Vec<_>>(),
            "CFG={cfg}"
        );
    }
}

#[test]
fn v3000_atom_cfg_checks_redundant_wedges_and_unknown_precedence() {
    let source = atom_cfg_tetrahedron(1, None);
    let molecule = read_molfile(&source).unwrap();
    let document = molfile::parse_str(&source, Default::default()).unwrap();
    let interpreted = document.interpret(Default::default()).unwrap();
    let wedged = molfile::write(
        interpreted.structure(),
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .unwrap()
    .0;
    let atom_line = wedged
        .lines()
        .find(|line| line.starts_with("M  V30 1 C "))
        .unwrap();
    let with_cfg = |cfg| wedged.replacen(atom_line, &format!("{atom_line} CFG={cfg}"), 1);
    assert_eq!(
        read_molfile(&with_cfg(1))
            .unwrap()
            .stereo_elements()
            .next()
            .unwrap()
            .1,
        molecule.stereo_elements().next().unwrap().1
    );
    assert!(read_molfile(&with_cfg(2))
        .unwrap_err()
        .to_string()
        .contains("contradicts its wedge bonds"));
    assert!(read_molfile(&with_cfg(3))
        .unwrap()
        .stereo_elements()
        .next()
        .unwrap()
        .1
        .is_explicitly_unknown());
    let wavy = with_cfg(1)
        .lines()
        .map(|line| {
            if line.starts_with("M  V30 ") && line.contains(" CFG=") && !line.contains(" C ") {
                line.replace("CFG=1", "CFG=2").replace("CFG=3", "CFG=2")
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    assert!(read_molfile(&wavy)
        .unwrap()
        .stereo_elements()
        .next()
        .unwrap()
        .1
        .is_explicitly_unknown());
}

#[test]
fn v3000_atom_cfg_numbers_explicit_hydrogen_last_regardless_of_atom_row() {
    // CTfile Appendix A makes hydrogen highest numbered. RDKit's explicit
    // AssignAtomChiralTagsFromMolParity helper omits this special case in
    // 2026.03.6, so this assertion follows the format specification.
    let source = atom_cfg_tetrahedron(1, Some("H"));
    let hydrogen_row = "M  V30 15 H 0 -1 0 0\n";
    for before in [
        "M  V30 20 F",
        "M  V30 70 Cl",
        "M  V30 4 Br",
        "M  V30 END ATOM",
    ] {
        let reordered = source
            .replace(hydrogen_row, "")
            .replace(before, &format!("{hydrogen_row}{before}"));
        let mut molecule = read_molfile(&reordered).unwrap();
        perceive(&mut molecule).unwrap();
        assert_eq!(
            stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default())
                .unwrap()
                .assigned[0]
                .descriptor,
            StereoDescriptor::S
        );
    }
}

#[test]
fn molfile_structure_preserves_drawn_e_z_and_rejects_inconsistent_or_degenerate_output() {
    for (smiles, last_y, expected) in [
        ("F/C=C/Cl", -1.0, StereoDescriptor::E),
        ("F/C=C\\Cl", 1.0, StereoDescriptor::Z),
    ] {
        let molecule = read_smiles(smiles).unwrap();
        let points = vec![
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, last_y, 0.0),
        ];
        let structure =
            Structure::from_molecule(molecule.clone(), &test_positions(points.clone())).unwrap();
        let original = structure.clone();
        for output in [
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V2000),
            )
            .unwrap()
            .0,
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V3000),
            )
            .unwrap()
            .0,
        ] {
            let mut reread = read_molfile(&output).unwrap();
            assert_eq!(reread.stereo_elements().count(), 1);
            assert!(reread.perception().valence().is_none());
            perceive(&mut reread).unwrap();
            assert_eq!(
                stereo_api::cip::assign_cip_descriptors(&mut reread, Default::default())
                    .unwrap()
                    .assigned[0]
                    .descriptor,
                expected
            );
        }
        assert_eq!(structure, original);
        for output in [
            molfile::write(
                &molecule,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V2000),
            ),
            molfile::write(
                &molecule,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V3000),
            ),
        ] {
            assert!(output
                .unwrap_err()
                .message()
                .contains("Molfile stereo needs coordinates"));
        }
        for invalid_y in [-last_y, 0.0, 0.00000001 * last_y] {
            let mut invalid_points = points.clone();
            invalid_points[3].y = invalid_y;
            let structure =
                Structure::from_molecule(molecule.clone(), &test_positions(invalid_points))
                    .unwrap();
            for output in [
                molfile::write(
                    &structure,
                    molfile::MolfileWriteOptions::default()
                        .with_version(molfile::MolfileWriteVersion::V2000),
                ),
                molfile::write(
                    &structure,
                    molfile::MolfileWriteOptions::default()
                        .with_version(molfile::MolfileWriteVersion::V3000),
                ),
            ] {
                assert!(output
                    .unwrap_err()
                    .message()
                    .contains("written coordinates"));
            }
        }
    }
}

#[test]
fn molfile_structure_preserves_drawn_stereo_on_large_ring_imines() {
    let molecule = read_smiles("C1/N=C\\CCCCC1").unwrap();
    let points = (0..8)
        .map(|index| {
            let angle = f64::from(index) * std::f64::consts::TAU / 8.0;
            Point3::new(angle.cos(), angle.sin(), 0.0)
        })
        .collect();
    let structure = Structure::from_molecule(molecule.clone(), &test_positions(points)).unwrap();
    for output in [
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions::default()
                .with_version(molfile::MolfileWriteVersion::V2000),
        )
        .unwrap()
        .0,
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions::default()
                .with_version(molfile::MolfileWriteVersion::V3000),
        )
        .unwrap()
        .0,
    ] {
        let actual = read_molfile(&output).unwrap();
        assert_eq!(actual.stereo_elements().count(), 1);
        assert_eq!(
            actual.stereo_elements().next().unwrap().1,
            molecule.stereo_elements().next().unwrap().1
        );
        assert!(actual.perception().valence().is_none());
    }
}

#[test]
fn molfile_drawn_double_bond_unknown_annotations_override_coordinates() {
    fn collapse_coordinates(source: &str) -> String {
        let mut in_atoms = false;
        let mut collapsed = String::new();
        for line in source.lines() {
            if line == "M  V30 END ATOM" {
                in_atoms = false;
            }
            if in_atoms {
                let mut fields: Vec<_> = line.split_whitespace().collect();
                fields[4..7].fill("0");
                collapsed.push_str("M  V30 ");
                collapsed.push_str(&fields[2..].join(" "));
            } else {
                collapsed.push_str(line);
            }
            collapsed.push('\n');
            if line == "M  V30 BEGIN ATOM" {
                in_atoms = true;
            }
        }
        assert_ne!(collapsed, source);
        collapsed
    }

    let molecule = read_smiles("F/C=C/Cl").unwrap();
    let structure = Structure::from_molecule(
        molecule.clone(),
        &test_positions(vec![
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, -1.0, 0.0),
        ]),
    )
    .unwrap();
    let source = molfile::write(
        &structure,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .unwrap()
    .0;
    for marked in [
        source.replace("M  V30 2 2 2 3", "M  V30 2 2 2 3 CFG=2"),
        source.replace("M  V30 1 1 1 2", "M  V30 1 1 1 2 CFG=2"),
    ] {
        for text in [marked.clone(), collapse_coordinates(&marked)] {
            let parsed = read_molfile(&text).unwrap();
            assert_eq!(parsed.stereo_elements().count(), 1);
            assert!(parsed
                .stereo_elements()
                .next()
                .unwrap()
                .1
                .is_explicitly_unknown());
        }
    }
    assert!(read_molfile(&collapse_coordinates(&source))
        .unwrap()
        .stereo_elements()
        .next()
        .is_none());
}

#[test]
fn molfile_structure_does_not_promote_unasserted_alkene_geometry_to_specified_stereo() {
    let molecule = read_smiles("FC=CCl").unwrap();
    assert_eq!(molecule.stereo_elements().count(), 0);
    let structure = Structure::from_molecule(
        molecule.clone(),
        &test_positions(vec![
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, -1.0, 0.0),
        ]),
    )
    .unwrap();
    for output in [
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions::default()
                .with_version(molfile::MolfileWriteVersion::V2000),
        )
        .unwrap()
        .0,
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions::default()
                .with_version(molfile::MolfileWriteVersion::V3000),
        )
        .unwrap()
        .0,
    ] {
        let mut reread = read_molfile(&output).unwrap();
        assert_eq!(reread.stereo_elements().count(), 1);
        assert!(reread
            .stereo_elements()
            .next()
            .unwrap()
            .1
            .is_explicitly_unknown());
        perceive(&mut reread).unwrap();
        assert!(
            stereo_api::cip::assign_cip_descriptors(&mut reread, Default::default())
                .unwrap()
                .assigned
                .is_empty()
        );
    }
    assert_eq!(molecule.stereo_elements().count(), 0);
}

/// Propene drawn with its hydrogens, as V2000 text. `deuterium` makes one
/// methylene hydrogen 2H; `methyl_z` lifts the methyl out of the drawing plane.
fn drawn_propene(deuterium: bool, methyl_z: f64) -> String {
    let atoms = [
        ("C", 0.0, 0.0, 0.0),
        ("C", 1.33, 0.0, 0.0),
        ("C", 2.0, 1.2, methyl_z),
        ("H", -0.55, 0.95, 0.0),
        ("H", -0.55, -0.95, 0.0),
        ("H", 1.9, -0.95, 0.0),
    ];
    let mut source = "propene\n  kekule\n\n  6  5  0  0  0  0            999 V2000\n".to_owned();
    for (symbol, x, y, z) in atoms {
        source.push_str(&format!(
            "{x:10.4}{y:10.4}{z:10.4} {symbol:<3} 0  0  0  0  0  0\n"
        ));
    }
    source.push_str("  1  2  2  0\n  2  3  1  0\n  1  4  1  0\n  1  5  1  0\n  2  6  1  0\n");
    if deuterium {
        source.push_str("M  ISO  1   4   2\n");
    }
    source + "M  END\n"
}

#[test]
fn molfile_coordinates_specify_e_z_only_at_locally_eligible_double_bonds() {
    // RDKit 2026.03.3 assigns no E/Z to either propene and Z to the
    // 3D isotopologue, whose 2H and methyl share a side. A flat drawing, like
    // a conformation, gives E/Z only to a bond that can have it.
    let together = DoubleBondStereo {
        bond: BondId::new(0),
        left: AtomId::new(0),
        right: AtomId::new(1),
        left_carrier: StereoCarrier::Atom(AtomId::new(3)),
        right_carrier: StereoCarrier::Atom(AtomId::new(2)),
        orientation: Some(DoubleBondOrientation::Together),
    };
    for (deuterium, methyl_z, expected) in [
        (false, 0.1, vec![]),
        (false, 0.0, vec![]),
        (true, 0.1, vec![together.clone()]),
        (true, 0.0, vec![together.clone()]),
    ] {
        let molecule = read_molfile(&drawn_propene(deuterium, methyl_z)).unwrap();
        let double_bonds = molecule
            .stereo_elements()
            .map(|(_, element)| match &element.kind {
                StereoElementKind::DoubleBond(stereo) => stereo.clone(),
                other => panic!("expected double-bond stereo, found {other:?}"),
            })
            .collect::<Vec<_>>();
        assert_eq!(
            double_bonds, expected,
            "deuterium {deuterium}, z {methyl_z}"
        );
    }
}

#[test]
fn molfile_writes_no_e_z_at_ineligible_double_bonds() {
    // Coordinates, flat or not, neither invent an unknown mark for the
    // methylene nor carry an E/Z assertion there, which they cannot express.
    for methyl_z in [0.1, 0.0] {
        let interpretation =
            molfile::parse_str(&drawn_propene(false, methyl_z), Default::default())
                .unwrap()
                .interpret(Default::default())
                .unwrap();
        for version in [
            molfile::MolfileWriteVersion::V2000,
            molfile::MolfileWriteVersion::V3000,
        ] {
            let written = molfile::write(
                interpretation.structure(),
                molfile::MolfileWriteOptions::default().with_version(version),
            )
            .unwrap()
            .0;
            assert!(
                read_molfile(&written)
                    .unwrap()
                    .stereo_elements()
                    .next()
                    .is_none(),
                "z {methyl_z}: {written}"
            );
        }

        let mut asserted = interpretation.molecules().next().unwrap().clone();
        let mut editor = asserted.to_editor();
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond: BondId::new(0),
                    left: AtomId::new(0),
                    right: AtomId::new(1),
                    left_carrier: StereoCarrier::Atom(AtomId::new(3)),
                    right_carrier: StereoCarrier::Atom(AtomId::new(2)),
                    orientation: Some(DoubleBondOrientation::Together),
                },
            )))
            .unwrap();
        asserted = editor.finish().unwrap();
        let structure =
            Structure::from_molecule(asserted, interpretation.structure().positions()).unwrap();
        let error =
            molfile::write(&structure, molfile::MolfileWriteOptions::default()).unwrap_err();
        assert_eq!(
            error.kind(),
            crate::diagnostics::DiagnosticKind::Unsupported
        );
        assert_eq!(
            error.message(),
            "Cannot encode the specified stereo of bond 0. The bond is aromatic, or an endpoint has identical terminal ligands."
        );
    }
}

#[test]
fn molfile_drawings_of_double_bonds_without_e_z_round_trip_unmarked() {
    // 2-methylbut-2-ene: the drawn C(CH3)2=CH bond has no configuration to
    // assert, so it reads without E/Z and writes without a crossed bond.
    let drawing = "\n  kekule\n\n  5  4  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.3300    0.0000    0.0000 C   0  0  0  0  0  0\n   -0.7000    1.2000    0.0000 C   0  0  0  0  0  0\n   -0.7000   -1.2000    0.0000 C   0  0  0  0  0  0\n    2.0000    1.2000    0.0000 C   0  0  0  0  0  0\n  1  2  2  0\n  1  3  1  0\n  1  4  1  0\n  2  5  1  0\nM  END\n";
    let interpretation = molfile::parse_str(drawing, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert!(interpretation
        .molecules()
        .next()
        .unwrap()
        .stereo_elements()
        .next()
        .is_none());
    let written = molfile::write(interpretation.structure(), Default::default())
        .unwrap()
        .0;
    let document = molfile::parse_str(&written, Default::default()).unwrap();
    assert!(
        document.bonds().iter().all(|bond| bond.stereo.is_none()),
        "{written}"
    );
}

/// 3D positions in which `molecule` has the configurations its tetrahedral
/// stereo asserts: the atoms on a circle, each stereocenter lifted above or
/// below it, in the first pattern of lifts the coordinates do not contradict.
fn lifted_conformation(molecule: &Molecule) -> Positions {
    let centers = molecule
        .stereo_elements()
        .filter_map(|(_, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
            _ => None,
        })
        .collect::<Vec<_>>();
    let count = molecule.atom_count() as f64;
    for lifts in 0..1_u32 << centers.len() {
        let positions = test_positions(
            molecule
                .atom_ids()
                .enumerate()
                .map(|(index, atom)| {
                    let angle = std::f64::consts::TAU * index as f64 / count;
                    let z = centers
                        .iter()
                        .position(|center| *center == atom)
                        .map_or(0.0, |bit| if lifts >> bit & 1 == 1 { 0.8 } else { -0.8 });
                    Point3::new(4.0 * angle.cos(), 4.0 * angle.sin(), z)
                })
                .collect(),
        );
        let inferred = stereo_api::coordinates::infer_coordinate_stereo(
            molecule,
            &positions,
            Default::default(),
        )
        .unwrap();
        if inferred.disagreements().is_empty() {
            return positions;
        }
    }
    panic!("no lifts give the asserted configurations");
}

#[test]
fn sdf_conformations_of_smiles_with_e_z_marks_at_bonds_without_e_z_round_trip() {
    // GEOM-drugs SMILES that mark the C(CH3)2=C bond. Interpretation omits
    // that E/Z, so writing a conformation meets no assertion it cannot encode.
    for source in [
        "C/C(C)=C\\CN1CCN(CC#Cc2ccccc2)C[C@H]1CCO",
        "C/C(C)=C/[C@H]1[C@H](C(=O)O)C1(C)C",
    ] {
        let mut molecule = read_smiles(source).unwrap();
        assert!(
            molecule
                .stereo_elements()
                .all(|(_, element)| matches!(element.kind, StereoElementKind::Tetrahedral(_))),
            "{source}"
        );
        let structure =
            Structure::from_molecule(molecule.clone(), &lifted_conformation(&molecule)).unwrap();
        let (text, report) = sdf::write([&structure], Default::default()).unwrap();
        assert!(report.is_empty(), "{source}");
        let document = sdf::parse_str(&text, Default::default()).unwrap();
        let record = document.records()[0].interpret(Default::default()).unwrap();
        // V2000 keeps four decimal places of angstroms.
        let angstroms = |positions: &Positions| {
            (0..positions.len())
                .map(|index| {
                    positions
                        .get(index)
                        .unwrap()
                        .value_in(crate::units::ANGSTROM)
                        .unwrap()
                })
                .collect::<Vec<_>>()
        };
        for (read, written) in angstroms(record.structure().positions())
            .into_iter()
            .zip(angstroms(structure.positions()))
        {
            assert!(
                (read - written).norm() < 1e-4,
                "{source}: {read:?} {written:?}"
            );
        }
        let mut reread = record.molecule().clone();
        assert_eq!(
            reread
                .stereo_elements()
                .map(|(_, element)| std::mem::discriminant(&element.kind))
                .collect::<Vec<_>>(),
            molecule
                .stereo_elements()
                .map(|(_, element)| std::mem::discriminant(&element.kind))
                .collect::<Vec<_>>(),
            "{source}"
        );
        perceive(&mut molecule).unwrap();
        perceive(&mut reread).unwrap();
        let expected = stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default())
            .unwrap()
            .assigned;
        assert_eq!(expected.len(), reread.stereo_elements().count(), "{source}");
        assert_eq!(
            stereo_api::cip::assign_cip_descriptors(&mut reread, Default::default())
                .unwrap()
                .assigned,
            expected,
            "{source}"
        );
    }
}

#[test]
fn molfile_structure_e_z_preserves_explicit_carrier_pairs_and_explicit_hydrogen() {
    for smiles in ["F/C(Cl)=C(Br)/I", "[H]/C(F)=C(Cl)/Br"] {
        let mut molecule = read_smiles(smiles).unwrap();
        perceive(&mut molecule).unwrap();
        let expected = stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default())
            .unwrap()
            .assigned;
        let structure = Structure::from_molecule(
            molecule.clone(),
            &test_positions(vec![
                Point3::new(-1.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
                Point3::new(2.0, -1.0, 0.0),
            ]),
        )
        .unwrap();
        for output in [
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V2000),
            )
            .unwrap()
            .0,
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V3000),
            )
            .unwrap()
            .0,
        ] {
            let mut reread = read_molfile(&output).unwrap();
            perceive(&mut reread).unwrap();
            assert_eq!(
                stereo_api::cip::assign_cip_descriptors(&mut reread, Default::default())
                    .unwrap()
                    .assigned,
                expected
            );
        }
    }
}

#[test]
fn mol_v3000_parses_raw_atoms_bonds_coordinates_and_metadata() {
    let input = "\
charged radical
kekule benchmark
metadata fixture
  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0
M  V30 BEGIN ATOM
M  V30 1 N 0.1000 0.2000 0.3000 7 CHG=1 RAD=2
M  V30 2 C 1.4000 0.0000 0.0000 0 MASS=13
M  V30 3 O 2.5000 0.0000 0.0000 0 CHG=-1
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 3
M  V30 END BOND
M  V30 END CTAB
M  END
";

    let (small, report) = read_molfile_with_report(input).expect("V3000 should parse");
    let [issue] = report.issues() else {
        panic!("one issue: {:?}", report.issues());
    };
    assert_eq!(issue.severity(), crate::diagnostics::Severity::Warning);
    assert!(
        issue
            .message()
            .ends_with("No stereo is read from the coordinates."),
        "{issue}"
    );
    assert!(small.stereo_elements().next().is_none());
    assert!(small.perception().valence().is_none());
    let mol = small;

    assert_eq!(mol.atom_count(), 3);
    assert_eq!(mol.bond_count(), 2);
    assert!(mol
        .properties()
        .owner()
        .get(&PropertyKey::new("sdf.title").unwrap())
        .is_none());
    let atom0 = mol.atom(AtomId::new(0)).expect("atom exists");
    let atom1 = mol.atom(AtomId::new(1)).expect("atom exists");
    let atom2 = mol.atom(AtomId::new(2)).expect("atom exists");
    assert_eq!(atom0.element.symbol(), "N");
    assert_eq!(atom0.formal_charge, 1);
    assert_eq!(atom0.radical, AtomRadical::new(1, Some(2)));
    assert_eq!(atom0.atom_map, NonZeroU32::new(7));
    assert_eq!(atom1.isotope, NonZeroU16::new(13));
    assert_eq!(atom2.formal_charge, -1);
    let bond0 = mol.bond(BondId::new(0)).expect("bond exists");
    let bond1 = mol.bond(BondId::new(1)).expect("bond exists");
    assert_eq!(bond0.order, BondOrder::Single);
    assert_eq!(bond1.order, BondOrder::Double);
    assert_eq!(mol.atom_count(), 3);
}

#[test]
fn sdf_v3000_record_interpretation_retains_structure_geometry() {
    let input = "\
v3000 geometry
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1.2500 -2.5000 3.7500 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$
";
    let document = sdf::parse_str(input, Default::default()).expect("V3000 SDF parses");
    let interpretation = document.records()[0]
        .interpret(Default::default())
        .expect("V3000 SDF interprets");
    assert_eq!(interpretation.molecules().count(), 1);
    assert_eq!(interpretation.report().molfile_components().len(), 1);
    let point = interpretation.structure().positions().values().value()[0];
    assert!((point.x - 0.125).abs() < 1.0e-15);
    assert!((point.y + 0.25).abs() < 1.0e-15);
    assert!((point.z - 0.375).abs() < 1.0e-15);
    assert!(interpretation
        .topology()
        .same_layout(interpretation.structure().topology()));
}

#[test]
fn v3000_preserves_source_declared_tetrahedral_hydrogen_carrier() {
    for (cfg, expected_specified) in [(1, true), (3, true), (2, false)] {
        let input = format!(
            "\
stereo hydrogen
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 3 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 VAL=4
M  V30 2 F 1 0 0 0
M  V30 3 Cl -1 0 0 0
M  V30 4 Br 0 1 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2 CFG={cfg}
M  V30 2 1 1 3
M  V30 3 1 1 4
M  V30 END BOND
M  V30 END CTAB
M  END
"
        );

        let (parsed, report) = read_molfile_with_report(&input).expect("V3000 should interpret");

        assert_eq!(
            parsed
                .atom(AtomId::new(0))
                .expect("stereo center")
                .hydrogens,
            ImplicitHydrogens::Fixed(1)
        );
        assert!(parsed.perception().valence().is_none());
        assert_eq!(report.created_stereo_elements().len(), 1);
        assert_eq!(parsed.stereo_elements().count(), 1);
        assert_eq!(
            parsed
                .stereo_elements()
                .next()
                .expect("canonical stereo element")
                .1
                .is_specified(),
            expected_specified
        );

        let document = molfile::parse_str(&input, Default::default()).unwrap();
        let interpreted = document.interpret(Default::default()).unwrap();
        let written = molfile::write(
            interpreted.structure(),
            molfile::MolfileWriteOptions::default()
                .with_version(molfile::MolfileWriteVersion::V3000),
        )
        .expect("canonical stereo should project with its drawing")
        .0;
        let (reparsed, report) =
            read_molfile_with_report(&written).expect("projected V3000 stereo should re-interpret");
        assert_eq!(report.created_stereo_elements().len(), 1);
        assert_eq!(reparsed.stereo_elements().count(), 1);
        assert_eq!(
            reparsed
                .stereo_elements()
                .next()
                .expect("reparsed canonical stereo element")
                .1
                .is_specified(),
            expected_specified
        );
    }
}

#[test]
fn v3000_either_double_bond_publishes_unknown_canonical_stereo() {
    let input = "\
unknown double bond
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 3 0 0 0
M  V30 BEGIN ATOM
M  V30 1 F 0 0 0 0
M  V30 2 C 1 0 0 0
M  V30 3 C 2 0 0 0
M  V30 4 Cl 3 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 3 CFG=2
M  V30 3 1 3 4
M  V30 END BOND
M  V30 END CTAB
M  END
";

    let (molecule, report) =
        read_molfile_with_report(input).expect("V3000 either bond should interpret");
    assert_eq!(report.created_stereo_elements().len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements()[0])
        .expect("canonical double-bond stereo element");
    assert!(element.is_explicitly_unknown());
    assert!(matches!(
        &element.kind,
        StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_none()
    ));

    let written = molfile::write(
        &molecule,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .expect("unknown stereo should project")
    .0;
    assert!(written.contains("CFG=2"));
    let reparsed = read_molfile(&written).expect("projected unknown stereo should interpret");
    assert!(reparsed.stereo_elements().any(|(_, element)| matches!(
        &element.kind,
        StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_none()
    )));
}

#[test]
fn v3000_valence_is_source_semantics_but_unsupported_chemistry_is_interpretation_owned() {
    let valence = "\
declared valence
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 VAL=4
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 END CTAB
M  END
";
    let document =
        molfile::parse_str(valence, Default::default()).expect("VAL is valid V3000 syntax");
    let molecule = document
        .interpret(Default::default())
        .expect("VAL can be interpreted from source semantics")
        .into_molecule();
    let carbon = molecule.atom(AtomId::new(0)).expect("carbon");
    assert_eq!(carbon.hydrogens, ImplicitHydrogens::Fixed(4));
    assert!(molecule.perception().valence().is_none());

    let zero_declarations = valence.replace("VAL=4", "VAL=-1");
    let document = molfile::parse_str(&zero_declarations, Default::default())
        .expect("zero-count sentinels are valid syntax");
    let molecule = document
        .interpret(Default::default())
        .expect("zero-count sentinels have exact source semantics")
        .into_molecule();
    let carbon = molecule.atom(AtomId::new(0)).expect("carbon");
    assert_eq!(carbon.hydrogens, ImplicitHydrogens::Fixed(0));

    let undeclared = valence.replace(" VAL=4", "");
    let document = molfile::parse_str(&undeclared, Default::default())
        .expect("undeclared atom is valid syntax");
    let molecule = document
        .interpret(Default::default())
        .expect("undeclared hydrogen policy interprets")
        .into_molecule();
    assert_eq!(
        molecule.atom(AtomId::new(0)).expect("carbon").hydrogens,
        ImplicitHydrogens::Inferred
    );

    let unsupported = valence.replace("1 C 0 0 0 0 VAL=4", "1 Xx 0 0 0 0");
    let document = molfile::parse_str(&unsupported, Default::default())
        .expect("unknown symbol remains valid syntax");
    assert!(document
        .interpret(Default::default())
        .expect_err("core element support belongs to interpretation")
        .message()
        .contains("is unknown"));
}

#[test]
fn mol_v3000_line_continuations_and_aromatic_bonds_localize_without_perception() {
    let input = "\
benzene-ish
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 -
M  V30 0
M  V30 2 C 1.4 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 4 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
";

    let small = read_molfile(input).expect("V3000 should parse");
    let mol = small;

    assert_eq!(
        mol.bond(BondId::new(0)).expect("bond").order,
        BondOrder::Double
    );
    assert_all_stale(&mol);
}

#[test]
fn malformed_mol_v3000_fails_with_structured_kinds_and_lines() {
    let cases = [
        (
            "bad counts",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS nope 0 0 0 0\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
        ),
        (
            "count mismatch",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Inconsistent, Some(6)),
        ),
        (
            "non-finite coordinates",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 1e999 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(8)),
        ),
        (
            "bad endpoint",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::InvalidReference, Some(11)),
        ),
        (
            "unsupported bond type",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 8 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Unsupported, Some(12)),
        ),
        (
            "incomplete counts",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
        ),
        (
            "zero atom index",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 0 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::InvalidValue, Some(8)),
        ),
        (
            "duplicate bond index",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 3 2 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 3 C 2 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 1 1 2 3\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Inconsistent, Some(14)),
        ),
        (
            "duplicate counts",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(7)),
        ),
        (
            "counts after atom section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
        ),
        (
            "duplicate atom section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 BEGIN ATOM\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
        (
            "duplicate bond section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
        (
            "record outside CTAB",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 NOTE=outside\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(5)),
        ),
        (
            "malformed atom option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 BROKEN\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(8)),
        ),
        (
            "duplicate atom option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 CHG=1 CHG=2\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(8)),
        ),
        (
            "unsupported bond option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2 TOPO=1\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Interpret, DiagnosticKind::Unsupported, Some(12)),
        ),
        (
            "declared bonds without a BOND section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
        (
            "BOND section after COLLECTION",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/HILITE ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(13)),
        ),
        (
            "duplicate bond option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2 CFG=1 CFG=1\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
    ];

    for (name, input, expected) in cases {
        let failure = std::panic::catch_unwind(|| molfile_failure(input))
            .unwrap_or_else(|_| panic!("{name} panicked"));
        assert_eq!(failure, expected, "{name}");
    }
}

#[test]
fn mol_v3000_bond_block_is_optional_without_declared_bonds() {
    // RDKit 2026.03.6 `MolToV3KMolBlock` writes the first two inputs byte for
    // byte, omitting the BOND section of a CTAB without bonds, and
    // `MolFromMolBlock` reads them back. It rejects declared bonds without one.
    let ions = "\n     RDKit          2D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 Na 0.000000 0.000000 0.000000 0 CHG=1 VAL=-1\nM  V30 2 Cl 1.000000 0.000000 0.000000 0 CHG=-1\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let methane = "\n     RDKit          2D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.000000 0.000000 0.000000 0\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let highlighted = methane.replace(
        "M  V30 END CTAB",
        "M  V30 BEGIN COLLECTION\nM  V30 MDLV30/HILITE ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 END CTAB",
    );
    let hilite = molfile::MolfileUnsupported::new(
        molfile::MolfileUnsupportedContent::Collection("MDLV30/HILITE".to_owned()),
        SourceLocation::at_line(11),
    );
    for (input, charges, unsupported) in [
        (ions, vec![1, -1], vec![]),
        (methane, vec![0], vec![]),
        (highlighted.as_str(), vec![0], vec![hilite]),
    ] {
        let document = molfile::parse_str(input, Default::default()).unwrap();
        assert!(document.bonds().is_empty(), "{input}");
        assert_eq!(
            document
                .atoms()
                .iter()
                .map(|atom| atom.formal_charge)
                .collect::<Vec<_>>(),
            charges
        );
        assert_eq!(document.unsupported(), unsupported);
        let structure = document
            .interpret(
                molfile::MolfileInterpretOptions::default()
                    .with_unsupported(UnsupportedContent::Report),
            )
            .unwrap()
            .into_structure();
        assert_eq!(structure.topology().instance_count(), charges.len());
        assert_eq!(structure.topology().bond_count(), 0);
    }
}

#[test]
fn mol_v3000_parse_options_bound_input_counts_and_logical_lines() {
    let input = "\
bounded
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 END CTAB
M  END
";

    let input_error = molfile::parse_str(
        input,
        molfile::MolfileParseOptions::default().with_max_input_bytes(input.len() - 1),
    )
    .expect_err("Molfile input limit should apply");
    assert!(input_error.message().contains("input"));

    let atom_error = molfile::parse_str(
        input,
        molfile::MolfileParseOptions::default().with_max_v3000_atoms(0),
    )
    .expect_err("V3000 atom limit should apply");
    assert!(atom_error.message().contains("atom limit"));

    let line_error = molfile::parse_str(
        input,
        molfile::MolfileParseOptions::default().with_max_v3000_logical_line_bytes(4),
    )
    .expect_err("V3000 logical line limit should apply");
    assert!(line_error
        .message()
        .contains("V3000 line exceeds its record size limit"));
}

#[test]
fn mol_v3000_writer_round_trips_supported_metadata() {
    let mut molecule = crate::molecule::MoleculeEditor::new();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.title").unwrap(),
            PropertyValue::String("metadata title".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.program").unwrap(),
            PropertyValue::String("metadata program".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.comment").unwrap(),
            PropertyValue::String("metadata comment".to_owned()),
        )
        .unwrap();

    let mut nitrogen = Atom::new(Element::from_symbol("N").expect("N"));
    nitrogen.formal_charge = 1;
    nitrogen.radical = AtomRadical::new(1, Some(2));
    nitrogen.atom_map = NonZeroU32::new(42);
    let n = molecule
        .add_atom(nitrogen)
        .expect("atom identifier capacity");

    let mut carbon = carbon();
    carbon.isotope = NonZeroU16::new(13);
    let c = molecule.add_atom(carbon).expect("atom identifier capacity");

    let mut oxygen = oxygen();
    oxygen.formal_charge = -1;
    let o = molecule.add_atom(oxygen).expect("atom identifier capacity");

    molecule
        .add_bond(n, c, BondOrder::Single)
        .expect("single bond");
    molecule
        .add_bond(c, o, BondOrder::Double)
        .expect("double bond");

    let molecule = molecule.into_unchecked();
    let written = molfile::write(
        &molecule,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .expect("V3000 should write")
    .0;
    assert_eq!(written.lines().nth(1), Some("  kekule            2D"));
    assert!(written.contains("V3000"));
    assert!(written.contains("CHG=1"));
    assert!(written.contains("MASS=13"));
    assert!(written.contains("RAD=2"));

    let reparsed = read_molfile(&written).expect("written V3000 should parse");
    assert!(reparsed
        .properties()
        .owner()
        .get(&PropertyKey::new("sdf.title").unwrap())
        .is_none());
    assert_eq!(
        reparsed.atom(AtomId::new(0)).expect("atom").formal_charge,
        1
    );
    assert_eq!(
        reparsed.atom(AtomId::new(0)).expect("atom").radical,
        AtomRadical::new(1, Some(2))
    );
    assert_eq!(
        reparsed.atom(AtomId::new(0)).expect("atom").atom_map,
        NonZeroU32::new(42)
    );
    assert_eq!(
        reparsed.atom(AtomId::new(1)).expect("atom").isotope,
        NonZeroU16::new(13)
    );
    assert_eq!(reparsed.atom_count(), 3);
}

#[test]
fn mol_writers_reject_radical_states_that_require_guessing_or_losing_spin() {
    for radical in [
        AtomRadical::new(2, None).unwrap(),
        AtomRadical::new(4, Some(3)).unwrap(),
        AtomRadical::new(3, Some(4)).unwrap(),
    ] {
        let mut atom = carbon();
        atom.radical = Some(radical);
        atom.hydrogens = ImplicitHydrogens::Fixed(0);
        let mut editor = MoleculeEditor::new();
        editor.add_atom(atom).unwrap();
        let molecule = editor.finish().unwrap();
        for result in [
            molfile::write(
                &molecule,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V2000),
            ),
            molfile::write(
                &molecule,
                molfile::MolfileWriteOptions::default()
                    .with_version(molfile::MolfileWriteVersion::V3000),
            ),
        ] {
            assert!(result
                .unwrap_err()
                .message()
                .contains("other than a singlet, doublet or triplet"));
        }
        assert_eq!(molecule.atoms().next().unwrap().1.radical, Some(radical));
    }
}

/// A monoradical is a doublet, which both Molfile versions encode as radical
/// code 2 (`M  RAD` value 2 in V2000, `RAD=2` in V3000), as the MDL CTfile
/// specification defines; SMILES writes it back as the bracket atom it came from,
/// with the redundant CX radical annotation.
#[test]
fn mol_writers_encode_single_electron_radicals_as_doublets() {
    let molecule = read_smiles("[CH3]").unwrap();
    let doublet = AtomRadical::new(1, Some(2));
    assert_eq!(molecule.atoms().next().unwrap().1.radical, doublet);
    let v2000 = molfile::write(
        &molecule,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V2000),
    )
    .unwrap()
    .0;
    assert!(
        v2000.lines().any(|line| line == "M  RAD  1   1   2"),
        "{v2000}"
    );
    let v3000 = molfile::write(
        &molecule,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .unwrap()
    .0;
    assert!(v3000.contains(" RAD=2"), "{v3000}");
    for text in [v2000, v3000] {
        let reread = molfile::parse_str(&text, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap()
            .into_molecule();
        assert_eq!(reread.atoms().next().unwrap().1.radical, doublet);
        assert_eq!(
            smiles_api::write(&reread, smiles_api::SmilesWriteOptions::default())
                .map(|(text, _)| text)
                .unwrap(),
            "[CH3] |^1:0|"
        );
    }
}

#[test]
fn v3000_explicit_zero_radical_matches_the_default() {
    let molecule = read_smiles("CC").unwrap();
    let source = molfile::write(
        &molecule,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000),
    )
    .unwrap()
    .0;
    let explicit = source.replace("M  V30 1 C 0 0 0 0", "M  V30 1 C 0 0 0 0 RAD=0");
    assert_ne!(source, explicit, "fixture must contain an explicit RAD=0");
    let parsed = read_molfile(&explicit).expect("RAD=0 is a supported nonradical atom");
    assert!(parsed.atoms().all(|(_, atom)| atom.radical.is_none()));
    assert_eq!(
        molfile::write(
            &parsed,
            molfile::MolfileWriteOptions::default()
                .with_version(molfile::MolfileWriteVersion::V3000)
        )
        .unwrap()
        .0,
        source
    );
}

#[test]
fn mol_v3000_writer_rejects_unsupported_stereo_and_bonds() {
    let mut molecule = crate::molecule::MoleculeEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    molecule
        .graph_mut()
        .push_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center: a,
                carriers: [StereoCarrier::ImplicitHydrogen; 4],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )));
    let molecule = molecule.into_unchecked();
    assert!(molfile::write(
        &molecule,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000)
    )
    .expect_err("invalid stereo element should be rejected")
    .message()
    .contains("needs coordinates"));

    let mut molecule = crate::molecule::MoleculeEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let b = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let bond = molecule.add_bond(a, b, BondOrder::Double).expect("bond");
    let left_carrier = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let right_carrier = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    molecule
        .add_bond(a, left_carrier, BondOrder::Single)
        .expect("bond");
    molecule
        .add_bond(b, right_carrier, BondOrder::Single)
        .expect("bond");
    molecule
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond,
                left: a,
                right: b,
                left_carrier: StereoCarrier::Atom(left_carrier),
                right_carrier: StereoCarrier::Atom(right_carrier),
                orientation: Some(DoubleBondOrientation::Together),
            },
        )))
        .expect("double-bond stereo");
    assert!(molfile::write(
        &molecule.snapshot().0,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000)
    )
    .expect_err("specified double-bond stereo should be rejected")
    .message()
    .contains("specified stereo"));

    let element = molecule
        .stereo_element_ids()
        .next()
        .expect("stereo element");
    molecule
        .remove_stereo_element(element)
        .expect("remove stereo element");
    molecule
        .bond_mut(bond)
        .expect("bond")
        .set_order(BondOrder::Quadruple);
    assert!(molfile::write(
        &molecule.snapshot().0,
        molfile::MolfileWriteOptions::default().with_version(molfile::MolfileWriteVersion::V3000)
    )
    .expect_err("quadruple should be rejected")
    .message()
    .contains("quadruple"));
}
