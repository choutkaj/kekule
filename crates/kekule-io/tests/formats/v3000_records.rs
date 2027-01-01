//! V3000 molfile records.

use kekule_core::math::Point3;
use kekule_core::molecule::{AtomRadical, ImplicitHydrogens};
use kekule_core::stereo::{StereoDescriptor, StereoElementKind};
use kekule_core::structure::Structure;
use kekule_core::topology::{Topology, TopologyEditor};
use kekule_io::molfile;

use crate::support::{
    carbon, perceive, read_molfile, read_molfile_with_report, read_smiles, test_positions,
};

#[test]
fn v3000_fixed_hydrogens_use_molecular_valence_not_query_constraints() {
    for source in ["[CH4]", "[NH4+]", "[nH]1cccc1", "F[C@H](Cl)Br"] {
        let original = read_smiles(source).unwrap();
        let written = if source == "F[C@H](Cl)Br" {
            let structure = Structure::new(
                original.clone(),
                test_positions(vec![
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::origin(),
                    Point3::new(-1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                ]),
            )
            .unwrap();
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0
        } else {
            molfile::write_with(
                &original,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0
        };
        assert!(!written.contains("HCOUNT="), "{written}");
        assert!(written.contains("VAL="), "{written}");
        let actual = read_molfile(&written).unwrap();
        let hydrogens = |molecule: &Topology| {
            molecule
                .atoms()
                .map(|(_, atom)| atom.hydrogens())
                .collect::<Vec<_>>()
        };
        assert_eq!(hydrogens(&actual), hydrogens(&original), "{source}");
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
        let (molecule, report) = read_molfile_with_report(&source(cfg)).unwrap();
        match report.issues.as_slice() {
            [] => assert!(!contradicted, "CFG={cfg}"),
            [issue] => {
                assert!(contradicted, "CFG={cfg}");
                assert_eq!(issue.severity(), kekule_core::diagnostics::Severity::Note);
                assert!(issue.message().contains("contradicts its 3D coordinates"));
                assert_eq!(
                    issue.location(),
                    Some(kekule_core::diagnostics::SourceLocation::at_line(8))
                );
                assert_eq!(issue.atoms(), [kekule_core::topology::AtomIndex::new(0)]);
            }
            issues => panic!("CFG={cfg}: {issues:?}"),
        }
        let mut perception = perceive(&molecule).unwrap();
        let assigned =
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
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
        let molecule = read_molfile(&reordered).unwrap();
        let mut perception = perceive(&molecule).unwrap();
        assert_eq!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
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
        let structure = Structure::new(molecule.clone(), test_positions(points.clone())).unwrap();
        let original = structure.clone();
        for output in [
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
        ] {
            let reread = read_molfile(&output).unwrap();
            assert_eq!(reread.stereo_elements().count(), 1);
            let mut reread_perception = perceive(&reread).unwrap();
            assert_eq!(
                kekule_chem::stereo::cip::assign_cip_descriptors(&reread, &mut reread_perception)
                    .unwrap()
                    .assigned[0]
                    .descriptor,
                expected
            );
        }
        assert_eq!(structure, original);
        for output in [
            molfile::write_with(
                &molecule,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            ),
            molfile::write_with(
                &molecule,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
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
                Structure::new(molecule.clone(), test_positions(invalid_points)).unwrap();
            for output in [
                molfile::write_with(
                    &structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V2000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                ),
                molfile::write_with(
                    &structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V3000,
                        ..molfile::MolfileWriteOptions::default()
                    },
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
    let structure = Structure::new(molecule.clone(), test_positions(points)).unwrap();
    for output in [
        molfile::write_with(
            &structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0,
        molfile::write_with(
            &structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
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
    let structure = Structure::new(
        molecule.clone(),
        test_positions(vec![
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, -1.0, 0.0),
        ]),
    )
    .unwrap();
    let source = molfile::write_with(
        &structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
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
    let structure = Structure::new(
        molecule.clone(),
        test_positions(vec![
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, -1.0, 0.0),
        ]),
    )
    .unwrap();
    for output in [
        molfile::write_with(
            &structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0,
        molfile::write_with(
            &structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0,
    ] {
        let reread = read_molfile(&output).unwrap();
        assert_eq!(reread.stereo_elements().count(), 1);
        assert!(reread
            .stereo_elements()
            .next()
            .unwrap()
            .1
            .is_explicitly_unknown());
        let mut reread_perception = perceive(&reread).unwrap();
        assert!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&reread, &mut reread_perception)
                .unwrap()
                .assigned
                .is_empty()
        );
    }
    assert_eq!(molecule.stereo_elements().count(), 0);
}

#[test]
fn molfile_structure_e_z_preserves_explicit_carrier_pairs_and_explicit_hydrogen() {
    for smiles in ["F/C(Cl)=C(Br)/I", "[H]/C(F)=C(Cl)/Br"] {
        let molecule = read_smiles(smiles).unwrap();
        let mut perception = perceive(&molecule).unwrap();
        let expected = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
            .unwrap()
            .assigned;
        let structure = Structure::new(
            molecule.clone(),
            test_positions(vec![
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
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
        ] {
            let reread = read_molfile(&output).unwrap();
            let mut reread_perception = perceive(&reread).unwrap();
            assert_eq!(
                kekule_chem::stereo::cip::assign_cip_descriptors(&reread, &mut reread_perception)
                    .unwrap()
                    .assigned,
                expected
            );
        }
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
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("canonical double-bond stereo element");
    assert!(element.is_explicitly_unknown());
    assert!(matches!(
        &element.kind,
        StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_none()
    ));

    let written = molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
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
fn mol_writers_reject_radical_states_that_require_guessing_or_losing_spin() {
    for radical in [
        AtomRadical::new(2, None).unwrap(),
        AtomRadical::new(4, Some(3)).unwrap(),
        AtomRadical::new(3, Some(4)).unwrap(),
    ] {
        let mut atom = carbon();
        atom = atom.with_radical(Some(radical));
        atom = atom.with_hydrogens(ImplicitHydrogens::Fixed(0));
        let mut editor = TopologyEditor::new();
        editor.add_atom(atom).unwrap();
        let molecule = editor.finish().unwrap().0;
        for result in [
            molfile::write_with(
                &molecule,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            ),
            molfile::write_with(
                &molecule,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            ),
        ] {
            assert!(result
                .unwrap_err()
                .message()
                .contains("other than a singlet, doublet or triplet"));
        }
        assert_eq!(molecule.atoms().next().unwrap().1.radical(), Some(radical));
    }
}

#[test]
fn v3000_explicit_zero_radical_matches_the_default() {
    let molecule = read_smiles("CC").unwrap();
    let source = molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    let explicit = source.replace("M  V30 1 C 0 0 0 0", "M  V30 1 C 0 0 0 0 RAD=0");
    assert_ne!(source, explicit, "fixture must contain an explicit RAD=0");
    let parsed = read_molfile(&explicit).expect("RAD=0 is a supported nonradical atom");
    assert!(parsed.atoms().all(|(_, atom)| atom.radical().is_none()));
    assert_eq!(
        molfile::write_with(
            &parsed,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .unwrap()
        .0,
        source
    );
}
