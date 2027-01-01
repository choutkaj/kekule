//! Molfile stereo that survives writing and reading back: wedges at
//! nitrogen, sulfur and atropisomeric axes, and V3000 stereo groups.

use std::sync::Arc;

use kekule_chem::perception::Perception;
use kekule_core::diagnostics::{Issue, SourceLocation};
use kekule_core::math::Point3;
use kekule_core::stereo::{StereoCarrier, StereoDescriptor, StereoElementKind, StereoGroupKind};
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_io::molfile;

use crate::support::{positions as test_positions, rdkit_rp6306_atrop_molblock, read_smiles};

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

/// The one molecule of a Molfile.
fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input)?.shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

/// The one molecule of a Molfile and the read it came from.
fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, molfile::MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read_record(input)?;
    let topology = exactly_one(read.structure.topology().clone(), "molfile")?;
    Ok((topology, read))
}

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

/// A V2000 tetrahedron of `symbol` with V2000 charge code `charge_code`,
/// wedged from the center to fluorine, with the chiral flag unset.
fn wedged_tetrahedron(symbol: &str, charge_code: u8, mirror: bool) -> String {
    let y = if mirror { -1.0 } else { 1.0 };
    format!(
        "stereo drawing\nkekule\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 {symbol:<3} 0  {charge_code}  0  0  0  0\n    1.0000    0.0000    0.0000 F   0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0\n    0.0000{y:10.4}    0.0000 Br  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n"
    )
}

/// Checks that a conflict `issue` names the atoms of `axis` and its bond
/// line, given the source line of every bond.
fn assert_conflict_names_axis(
    issue: &Issue,
    molecule: &Topology,
    axis: BondIndex,
    bond_lines: &[SourceLocation],
) {
    let bond = molecule.bond(axis).expect("the axis is a bond");
    let mut ends = [bond.a().raw(), bond.b().raw()];
    ends.sort_unstable();
    assert_eq!(
        issue
            .atoms()
            .iter()
            .map(|atom| atom.raw())
            .collect::<Vec<_>>(),
        ends
    );
    let line = bond_lines.get(axis.index()).copied();
    assert_eq!(issue.location(), line);
}

#[test]
fn molfile_wedges_decode_and_write_stereogenic_nitrogen_lone_pairs() {
    // RDKit 2026.03.3 drew CC[N@]1C[C@H]1C with its wedge rooted at the ring
    // nitrogen. RDKit AssignCIPLabels gives R at N3 and C5 of that drawing,
    // and S at both after reflection.
    let atoms = [
        ("C", 2.3326, -0.9304),
        ("C", 1.6888, 0.4244),
        ("N", 0.1936, 0.5443),
        ("C", -1.0413, 1.3957),
        ("C", -1.1612, -0.0995),
        ("C", -2.0126, -1.3345),
    ];
    for (mirror, expected) in [(1.0, StereoDescriptor::R), (-1.0, StereoDescriptor::S)] {
        let mut source =
            "aziridine\n     RDKit          2D\n\n  6  6  0  0  0  0  0  0  0  0999 V2000\n"
                .to_owned();
        for (symbol, x, y) in atoms {
            source.push_str(&format!(
                "{:10.4}{y:10.4}    0.0000 {symbol}   0  0  0  0  0  0  0  0  0  0  0  0\n",
                mirror * x
            ));
        }
        source.push_str("  1  2  1  0\n  3  2  1  1\n  3  4  1  0\n  4  5  1  0\n  5  6  1  6\n  5  3  1  0\nM  END\n");
        let molecule = read_molfile(&source).expect("wedged aziridine interprets");
        let mut perception = perceive(&molecule).unwrap();
        let assigned =
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
        let mut descriptors = assigned
            .assigned
            .iter()
            .map(
                |assignment| match &molecule.stereo_element(assignment.element).unwrap().kind {
                    StereoElementKind::Tetrahedral(stereo) => {
                        (stereo.center, assignment.descriptor)
                    }
                    other => panic!("expected tetrahedral stereo, found {other:?}"),
                },
            )
            .collect::<Vec<_>>();
        descriptors.sort_by_key(|(center, _)| *center);
        assert_eq!(
            descriptors,
            [(AtomIndex::new(2), expected), (AtomIndex::new(4), expected)]
        );

        let interpretation = molfile::read_record(&source).unwrap();
        let original = interpretation
            .structure
            .topology()
            .stereo_elements()
            .map(|(_, element)| element.kind.clone())
            .collect::<Vec<_>>();
        for version in [
            molfile::MolfileWriteVersion::V2000,
            molfile::MolfileWriteVersion::V3000,
        ] {
            let written = molfile::write_with(
                &interpretation.structure,
                &molfile::MolfileWriteOptions {
                    version,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .expect("nitrogen wedge writes")
            .0;
            let reread = read_molfile(&written).expect("written drawing interprets");
            assert_eq!(
                reread
                    .stereo_elements()
                    .map(|(_, element)| element.kind.clone())
                    .collect::<Vec<_>>(),
                original,
                "{written}"
            );
        }
    }
}

#[test]
fn molfile_structure_writing_preserves_tetrahedral_drawing_orientation() {
    for (symbol, charge_code) in [("C", 0), ("S", 3), ("P", 0)] {
        for mirror in [false, true] {
            let interpreted =
                molfile::read_record(&wedged_tetrahedron(symbol, charge_code, mirror))
                    .expect("interpreted drawing");
            let original = interpreted.structure.topology();
            for written in [
                molfile::write_with(
                    &interpreted.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V2000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .expect("V2000 structure writes")
                .0,
                molfile::write_with(
                    &interpreted.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V3000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .expect("V3000 structure writes")
                .0,
            ] {
                let reparsed = read_molfile(&written).expect("written drawing interprets");
                assert_eq!(
                    original
                        .stereo_elements()
                        .map(|(_, element)| &element.kind)
                        .collect::<Vec<_>>(),
                    reparsed
                        .stereo_elements()
                        .map(|(_, element)| &element.kind)
                        .collect::<Vec<_>>(),
                    "{written}"
                );
            }
        }
    }
}

#[test]
fn v3000_round_trips_absolute_or_and_stereo_groups_and_promotes_auto_output() {
    let interpreted = molfile::read_record(&wedged_tetrahedron("C", 0, false)).unwrap();
    let source = molfile::write_with(
        &interpreted.structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    for (group, expected) in [
        ("MDLV30/STEABS", StereoGroupKind::Absolute),
        ("MDLV30/STEREL1", StereoGroupKind::Or),
        ("MDLV30/STERAC1", StereoGroupKind::And),
    ] {
        let grouped = source.replace(
            "M  V30 END CTAB",
            &format!("M  V30 BEGIN COLLECTION\nM  V30 {group} ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 END CTAB"),
        );
        let interpreted = molfile::read_record(&grouped).expect("group semantics are represented");
        let group = interpreted
            .structure
            .topology()
            .stereo_groups()
            .next()
            .unwrap()
            .1;
        assert_eq!(group.kind, expected);
        assert_eq!(group.members.len(), 1);
        let molecule = interpreted.structure.topology().clone();
        let perception = perceive(&molecule).unwrap();
        let cx = kekule_chem::smiles::write_with(
            (&molecule, &perception),
            &kekule_chem::smiles::SmilesWriteOptions::canonical(),
        )
        .unwrap();
        let restored = kekule_chem::smiles::read(&cx).unwrap();
        let restored_perception = perceive(&restored).unwrap();
        assert_eq!(restored.stereo_groups().next().unwrap().1.kind, expected);
        assert_eq!(
            kekule_chem::smiles::write_with(
                (&restored, &restored_perception),
                &kekule_chem::smiles::SmilesWriteOptions::canonical()
            )
            .unwrap(),
            cx
        );
        let lenient = molfile::MolfileReadOptions {
            lenient: true,
            ..Default::default()
        };
        assert!(molfile::read_record_with(&grouped, &lenient)
            .unwrap()
            .omitted
            .is_empty());
        let written = molfile::write(&interpreted.structure).unwrap().0;
        assert!(written.contains("V3000"));
        let reparsed = molfile::read_record(&written).unwrap();
        assert_eq!(
            reparsed
                .structure
                .topology()
                .stereo_groups()
                .next()
                .unwrap()
                .1,
            group
        );
        assert!(molfile::write_with(
            &interpreted.structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .unwrap_err()
        .message()
        .contains("cannot hold stereo groups"));
    }
}

#[test]
fn v3000_round_trips_atropisomeric_bond_group_members() {
    let interpreted = molfile::read_record(rdkit_rp6306_atrop_molblock()).unwrap();
    let source = molfile::write_with(
        &interpreted.structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    // RDKit represents enhanced axis membership using either endpoint atom,
    // and collapses a pair of endpoint references to one bond member.
    for (name, kind) in [
        ("STEABS", StereoGroupKind::Absolute),
        ("STERAC1", StereoGroupKind::And),
        ("STEREL1", StereoGroupKind::Or),
    ] {
        for atoms in ["1 3", "1 9", "2 3 9"] {
            let grouped = source.replace("M  V30 END CTAB", &format!("M  V30 BEGIN COLLECTION\nM  V30 MDLV30/{name} ATOMS=({atoms})\nM  V30 END COLLECTION\nM  V30 END CTAB"));
            let interpretation = molfile::read_record(&grouped).unwrap();
            let molecule = interpretation.structure.topology();
            let group = molecule.stereo_groups().next().unwrap().1;
            assert_eq!(group.kind, kind);
            assert_eq!(group.members.len(), 1);
            assert!(
                matches!(&molecule.stereo_element(group.members[0]).unwrap().kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(3))
            );
            let output = molfile::write_with(
                &interpretation.structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0;
            assert!(!output.contains("BONDS="));
            assert!(output.contains("ATOMS=(1 3)"));
            let reread = molfile::read_record(&output).unwrap();
            assert_eq!(
                reread
                    .structure
                    .topology()
                    .stereo_groups()
                    .next()
                    .unwrap()
                    .1,
                group
            );
        }
    }
}

#[test]
fn molfile_wedges_respect_pyramidal_lone_pair_endpoints() {
    // A focused aryl sulfoxide drawing reproduces the competing axis/tetrahedral
    // interpretations in supplied PubChem 146091, 461502 and 461520.
    for symbol in ["S", "Se"] {
        let mut descriptors = Vec::new();
        for cfg in [1, 3] {
            let source = format!(
                "pyramidal endpoint\nkekule\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\nM  V30 COUNTS 9 9 0 0 0\nM  V30 BEGIN ATOM\n\
M  V30 1 {symbol} 0 0 0 0\nM  V30 2 O 0 1 0 0\nM  V30 3 C -1 -1 0 0\n\
M  V30 4 C 1 0 0 0\nM  V30 5 C 1.5 0.866 0 0\nM  V30 6 C 2.5 0.866 0 0\n\
M  V30 7 C 3 0 0 0\nM  V30 8 C 2.5 -0.866 0 0\nM  V30 9 C 1.5 -0.866 0 0\n\
M  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 2 1 2\nM  V30 2 1 1 3 CFG={cfg}\n\
M  V30 3 1 1 4\nM  V30 4 2 4 5\nM  V30 5 1 5 6\nM  V30 6 2 6 7\n\
M  V30 7 1 7 8\nM  V30 8 2 8 9\nM  V30 9 1 9 4\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n"
            );
            let molecule = read_molfile(&source).unwrap();
            let elements = molecule.stereo_elements().collect::<Vec<_>>();
            assert_eq!(elements.len(), 1);
            assert!(
                matches!(&elements[0].1.kind, StereoElementKind::Tetrahedral(stereo)
                if stereo.center == AtomIndex::new(0)
                    && stereo.carriers.contains(&StereoCarrier::ImplicitLonePair))
            );
            let mut perception = perceive(&molecule).unwrap();
            let assigned =
                kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                    .unwrap();
            assert_eq!(assigned.assigned.len(), 1);
            descriptors.push(assigned.assigned[0].descriptor);
            let interpretation = molfile::read_record(&source).unwrap();
            for output in [
                molfile::write_with(
                    &interpretation.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V2000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .unwrap()
                .0,
                molfile::write_with(
                    &interpretation.structure,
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
                let assigned = kekule_chem::stereo::cip::assign_cip_descriptors(
                    &reread,
                    &mut reread_perception,
                )
                .unwrap();
                assert_eq!(assigned.assigned.len(), 1);
                assert_eq!(
                    assigned.assigned[0].descriptor,
                    *descriptors.last().unwrap()
                );
            }
        }
        assert_ne!(descriptors[0], descriptors[1]);
    }
}

#[test]
fn molfile_atropisomeric_wedges_validate_all_marks_and_preserve_unknown_stereo() {
    let source = rdkit_rp6306_atrop_molblock().replace("  9 12  1  6", "  9 12  1  0");
    let unmarked = read_molfile(&source).unwrap();
    let marked = |left, right| {
        source
            .replace("  3  7  1  0", &format!("  3  7  1  {left}"))
            .replace("  3 10  1  0", &format!("  3 10  1  {right}"))
    };
    // Opposite directions at one end specify an axis. Two wedges or two
    // hashes conflict: preserve the structure without guessing a configuration.
    for (left, right, expected) in [(1, 6, StereoDescriptor::M), (6, 1, StereoDescriptor::P)] {
        let molecule = read_molfile(&marked(left, right)).unwrap();
        let mut perception = perceive(&molecule).unwrap();
        let assigned =
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
        assert_eq!(assigned.assigned.len(), 1);
        assert_eq!(assigned.assigned[0].descriptor, expected);
    }
    for direction in [1, 6] {
        let source = marked(direction, direction);
        let (molecule, report) = read_molfile_with_report(&source).unwrap();
        assert_eq!(molecule, unmarked);
        assert!(molecule.stereo_elements().next().is_none());
        assert!(report.created_stereo_elements.is_empty());
        let [issue] = report.issues.as_slice() else {
            panic!("missing conflict diagnostic")
        };
        assert!(issue.message().contains("has 2 conflicting"), "{issue}");
        assert_conflict_names_axis(issue, &molecule, BondIndex::new(3), &report.bond_lines);
    }
    let interpreted = molfile::read_record(&source).unwrap();
    let v3000 = molfile::write_with(
        &interpreted.structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    let unmarked_v3000 = read_molfile(&v3000).unwrap();
    for cfg in [1, 3] {
        let conflicting = v3000
            .lines()
            .map(|line| {
                if line.starts_with("M  V30 ")
                    && (line.ends_with(" 1 3 7") || line.ends_with(" 1 3 10"))
                {
                    format!("{line} CFG={cfg}\n")
                } else {
                    format!("{line}\n")
                }
            })
            .collect::<String>();
        let interpretation = molfile::read_record(&conflicting).unwrap();
        assert_eq!(interpretation.structure.topology(), &unmarked_v3000);
        let [issue] = interpretation.issues.as_slice() else {
            panic!("missing V3000 conflict diagnostic")
        };
        assert!(issue.message().contains("has 2 conflicting"), "{issue}");
        let molecule = interpretation.structure.topology();
        let [a, b] = issue.atoms() else {
            panic!("the conflict names the axis atoms: {issue:?}")
        };
        let axis = molecule
            .bond_between(AtomIndex::new(a.raw()), AtomIndex::new(b.raw()))
            .expect("the axis atoms are bonded");
        assert_conflict_names_axis(issue, molecule, axis, &interpretation.bond_lines);
    }
    for (left, right) in [(4, 0), (4, 1), (4, 6), (1, 4), (6, 4), (4, 4)] {
        let molecule = read_molfile(&marked(left, right)).unwrap();
        let elements = molecule
            .stereo_elements()
            .map(|(_, element)| element)
            .collect::<Vec<_>>();
        assert_eq!(elements.len(), 1);
        assert!(matches!(&elements[0].kind, StereoElementKind::Axis(stereo)
            if stereo.axis == BondIndex::new(3) && stereo.orientation.is_none()));
        let mut perception = perceive(&molecule).unwrap();
        assert!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                .unwrap()
                .assigned
                .is_empty()
        );
        assert!(molfile::write_with(
            &molecule,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .unwrap_err()
        .message()
        .contains("unknown configuration"));
    }
}

#[test]
fn v3000_stereo_groups_validate_members_and_preserve_source_ids_and_continuations() {
    let interpreted = molfile::read_record(&wedged_tetrahedron("C", 0, false)).unwrap();
    let source = molfile::write_with(
        &interpreted.structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0
    .replace("M  V30 1 C", "M  V30 101 C")
    .replace("M  V30 1 1 1 2", "M  V30 1 1 101 2")
    .replace("M  V30 2 1 1 3", "M  V30 2 1 101 3")
    .replace("M  V30 3 1 1 4", "M  V30 3 1 101 4");
    let collection = |row: &str| {
        source.replace(
            "M  V30 END CTAB",
            &format!(
                "M  V30 BEGIN COLLECTION\nM  V30 {row}\nM  V30 END COLLECTION\nM  V30 END CTAB"
            ),
        )
    };
    let continued = collection("MDLV30/STEREL1 ATOMS=(1 -\nM  V30 101)");
    let interpreted = molfile::read_record(&continued).unwrap();
    let group = interpreted
        .structure
        .topology()
        .stereo_groups()
        .next()
        .unwrap()
        .1;
    assert_eq!(group.kind, StereoGroupKind::Or);
    assert_eq!(group.members.len(), 1);
    let lenient = molfile::MolfileReadOptions {
        lenient: true,
        ..Default::default()
    };
    assert!(molfile::read_record_with(&continued, &lenient)
        .unwrap()
        .omitted
        .is_empty());

    for row in [
        "MDLV30/STEREL0 ATOMS=(1 101)",
        "MDLV30/STEREL1 ATOMS=(2 101)",
        "MDLV30/STEREL1 ATOMS=(0)",
        "MDLV30/STEREL1 ATOMS=(1 999)",
        "MDLV30/STEREL1 ATOMS=(2 101 101)",
        "MDLV30/STEREL1 ATOMS=(1 2)",
        "MDLV30/STEREL1 ATOMS=(1 101) ATOMS=(1 101)",
        "MDLV30/STEREL1 BONDS=(1 1)",
    ] {
        let grouped = collection(row);
        assert!(molfile::read_record(&grouped).is_err(), "{row}");
    }
}

#[test]
fn v3000_repeated_group_ids_preserve_one_relation() {
    let molecule = read_smiles("F[C@H](Cl)[C@H](Br)I").unwrap();
    let structure = Structure::new(
        molecule.clone(),
        test_positions(vec![
            Point3::new(-1.0, 1.0, 0.0),
            Point3::origin(),
            Point3::new(-1.0, -1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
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
    for kind in ["STEREL", "STERAC"] {
        for number in ["1", "01"] {
            let grouped = source.replace("M  V30 END CTAB", &format!("M  V30 BEGIN COLLECTION\nM  V30 MDLV30/{kind}1 ATOMS=(1 2)\nM  V30 MDLV30/{kind}{number} ATOMS=(1 4)\nM  V30 END COLLECTION\nM  V30 END CTAB"));
            let interpreted = molfile::read_record(&grouped).unwrap();
            let molecule = interpreted.structure.topology();
            assert_eq!(molecule.stereo_groups().count(), 1);
            assert_eq!(molecule.stereo_groups().next().unwrap().1.members.len(), 2);
            let lenient = molfile::MolfileReadOptions {
                lenient: true,
                ..Default::default()
            };
            assert!(molfile::read_record_with(&grouped, &lenient)
                .unwrap()
                .omitted
                .is_empty());
        }
    }
}

#[test]
fn stereo_read_from_coordinates_writes_where_hydrogens_are_inferred() {
    use kekule_chem::stereo::coordinates::{
        materialize_coordinate_stereo, CoordinateStereoOptions,
    };

    // A structure source states no hydrogens, so its stereocenter keeps an
    // inferred count after its configuration is read from the coordinates.
    let points = [
        Point3::new(0.14, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.05),
        Point3::new(-0.07, 0.12, 0.0),
        Point3::new(-0.07, -0.12, 0.0),
    ];
    let source = Structure::new(
        read_smiles("NC(C)O").unwrap(),
        kekule_core::structure::Positions::from_nm(points).unwrap(),
    )
    .unwrap();
    let rewrite = materialize_coordinate_stereo(
        source.topology(),
        source.positions(),
        &CoordinateStereoOptions::default(),
    )
    .unwrap();
    let stereo = source
        .edited(rewrite.topology, &rewrite.edit_map, &[])
        .unwrap();
    let center = stereo.topology().atom(AtomIndex::new(1)).unwrap();
    assert!(center.hydrogens().is_inferred());
    assert_eq!(stereo.topology().stereo_elements().count(), 1);

    let (written, _) = molfile::write(&stereo).expect("the center is written");
    let read = read_molfile(&written).unwrap();
    let (_, expected) = stereo.topology().stereo_elements().next().unwrap();
    let (_, actual) = read
        .stereo_elements()
        .next()
        .expect("the stereo is read back");
    assert_eq!(actual.kind, expected.kind);
}
