//! Stereo that Molfile and SDF reads assemble from wedges, 3D tetrahedra and
//! atropisomeric axes, and what the Molfile writers project from it.

use kekule_chem::smiles as smiles_api;
use kekule_core::math::Point3;
use kekule_core::stereo::{
    AxisOrientation, StereoCarrier, StereoElementKind, TetrahedralOrientation,
};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_io::molfile::MolfileRead;
use kekule_io::sdf::{SdfRead, SdfReadOptions};
use kekule_io::{molfile, sdf};

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

fn implicit_h_wedge_geometry_molblock() -> &'static str {
    "\
implicit H geometry wedge
kekule

  4  3  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  6  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
M  END
"
}

fn rdkit_macrocycle8_ortho_hash_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/macrocycle-8-ortho-hash.mol"
    )
}

fn rdkit_macrocycle8_ortho_wedge_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/macrocycle-8-ortho-wedge.mol"
    )
}

fn rdkit_rp6306_atrop3_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop3.mol"
    )
}

fn rdkit_rp6306_atrop_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop1.mol"
    )
}

/// The one molecule of a Molfile and the read it came from.
fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read(input, &Default::default())?;
    let topology = exactly_one(read.structure.topology().clone(), "molfile")?;
    Ok((topology, read))
}

fn read_sdf_molecules(input: &str) -> Result<Vec<Topology>, Box<dyn std::error::Error>> {
    read_sdf_records(input)?
        .into_iter()
        .map(|record| exactly_one(record.molfile.structure.topology().clone(), "SDF record"))
        .collect::<Result<Vec<_>, _>>()
}

fn read_sdf_records(input: &str) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    read_sdf_records_with_options(input, SdfReadOptions::default())
}

fn read_sdf_records_with_options(
    input: &str,
    options: SdfReadOptions,
) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    Ok(sdf::records(input.as_bytes(), &options).collect::<Result<_, _>>()?)
}

fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    Ok(smiles_api::read(input, &Default::default())?.topology)
}

fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
}

fn test_structure(topology: &Topology) -> Structure {
    let positions = test_positions(vec![Point3::default(); topology.atom_count()]);
    Structure::new(topology.clone(), positions).expect("test structure builds")
}

fn coordinate_tetrahedron(v3000: bool, points: &[[f64; 3]], mark: u8) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = if v3000 {
        format!("coordinate stereo\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1)
    } else {
        format!(
            "coordinate stereo\nkekule\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
            points.len(),
            points.len() - 1
        )
    };
    for (index, [x, y, z]) in points.iter().enumerate() {
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} {z} 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}{z:10.4} {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        let mark = if index == 1 { mark } else { 0 };
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if mark == 0 {
                    String::new()
                } else {
                    format!(" CFG={mark}")
                }
            );
        } else {
            source += &format!("  1{:3}  1{mark:3}  0  0  0\n", index + 1);
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

fn wedge_drawing(points: &[[f64; 2]], scale: f64, mirror: f64, v3000: bool) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = format!(
        "drawing\nkekule\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
        points.len(),
        points.len() - 1
    );
    if v3000 {
        source = format!("drawing\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1);
    }
    for (index, [x, y]) in points.iter().enumerate() {
        let (x, y) = (scale * (x + 3.0), scale * (mirror * y - 2.0));
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} 0 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}    0.0000 {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if index == 1 { " CFG=1" } else { "" }
            );
        } else {
            source += &format!(
                "  1{:3}  1{:3}  0  0  0\n",
                index + 1,
                usize::from(index == 1)
            );
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

#[test]
fn interpretation_assembles_molfile_wedge_into_tetrahedral_element() {
    let input = "\
wedge
kekule

  5  4  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0
   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0
    0.0000    1.0000    0.0000 Br  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 I   0  0  0  0  0  0
  1  2  1  1  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
";
    let (molecule, report) =
        read_molfile_with_report(input).expect("wedge molfile should interpret");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created stereo element");
    assert!(element.is_specified());
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assert_eq!(stereo.center, AtomIndex::new(0));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(1)),
                    StereoCarrier::Atom(AtomIndex::new(2)),
                    StereoCarrier::Atom(AtomIndex::new(3)),
                    StereoCarrier::Atom(AtomIndex::new(4)),
                ]
            );
            assert_eq!(
                stereo.orientation,
                Some(TetrahedralOrientation::CounterClockwise)
            );
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn interpretation_uses_source_declared_h_for_molfile_wedge_geometry() {
    let (molecule, report) = read_molfile_with_report(implicit_h_wedge_geometry_molblock())
        .expect("implicit-H wedge molfile should interpret");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created stereo element");
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assert_eq!(stereo.center, AtomIndex::new(0));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(1)),
                    StereoCarrier::Atom(AtomIndex::new(2)),
                    StereoCarrier::Atom(AtomIndex::new(3)),
                    StereoCarrier::ImplicitHydrogen,
                ]
            );
            assert_eq!(
                stereo.orientation,
                Some(TetrahedralOrientation::CounterClockwise)
            );
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn interpretation_assembles_molfile_atropisomeric_axis() {
    let (molecule, report) = read_molfile_with_report(rdkit_rp6306_atrop_molblock())
        .expect("RDKit atropisomer fixture interprets");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created axis element");
    match &element.kind {
        StereoElementKind::Axis(stereo) => {
            assert_eq!(stereo.axis, BondIndex::new(3));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(6)),
                    StereoCarrier::Atom(AtomIndex::new(11)),
                ]
            );
            assert_eq!(stereo.orientation, Some(AxisOrientation::Clockwise));
        }
        other => panic!("expected axis stereo, found {other:?}"),
    }
}

#[test]
fn interpretation_prefers_exocyclic_molfile_atropisomeric_axis() {
    let (molecule, report) = read_molfile_with_report(rdkit_rp6306_atrop3_molblock())
        .expect("RDKit alternate atropisomer fixture interprets");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created axis element");
    match &element.kind {
        StereoElementKind::Axis(stereo) => {
            assert_eq!(stereo.axis, BondIndex::new(3));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(6)),
                    StereoCarrier::Atom(AtomIndex::new(11)),
                ]
            );
            assert_eq!(stereo.orientation, Some(AxisOrientation::Clockwise));
        }
        other => panic!("expected axis stereo, found {other:?}"),
    }
}

#[test]
fn interpretation_assembles_ring_internal_molfile_atrop_axis() {
    for fixture in [
        rdkit_macrocycle8_ortho_wedge_molblock(),
        rdkit_macrocycle8_ortho_hash_molblock(),
    ] {
        let (molecule, report) = read_molfile_with_report(fixture)
            .expect("RDKit macrocyclic atropisomer fixture interprets");
        assert_eq!(report.created_stereo_elements.len(), 1);
        assert!(molecule.stereo_elements().any(|(_, element)| {
            matches!(&element.kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(15))
        }));
    }
}

#[test]
fn molfile_3d_inference_preserves_unknown_and_rejects_degenerate_or_symmetric_sites() {
    for v3000 in [false, true] {
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let unknown = coordinate_tetrahedron(v3000, &points, if v3000 { 2 } else { 4 });
        let (molecule, _) = read_molfile_with_report(&unknown).unwrap();
        assert_eq!(molecule.stereo_elements().count(), 1);
        assert!(molecule
            .stereo_elements()
            .all(|(_, element)| !element.is_specified()));
        let source = coordinate_tetrahedron(v3000, &points, 0);
        let symmetric = source.replace("Cl", "F ");
        assert!(read_molfile_with_report(&symmetric)
            .unwrap()
            .0
            .stereo_elements()
            .next()
            .is_none());
        let flat = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [-1.0, -1.0, -2.0],
        ];
        let source = coordinate_tetrahedron(v3000, &flat, 0);
        assert!(read_molfile_with_report(&source)
            .unwrap()
            .0
            .stereo_elements()
            .next()
            .is_none());
    }
}

#[test]
fn molfile_writers_preserve_unasserted_3d_tetrahedra_as_unknown() {
    let points = [
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(-1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, 1.5),
    ];
    // The aziridine nitrogen's lone pair is its fourth carrier; its ring
    // carbon has two methyls and no stereo.
    for smiles in ["C(F)(Cl)Br", "C(F)(Cl)(Br)I", "N1(F)CC1(C)C"] {
        let molecule = read_smiles(smiles).unwrap();
        let positions = test_positions(points[..molecule.atom_count()].to_vec());
        let structure = Structure::new(molecule.clone(), positions).unwrap();
        let before = structure.clone();
        for source in [
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
        ] {
            let (parsed, _) = read_molfile_with_report(&source).unwrap();
            let unknown = parsed
                .stereo_elements()
                .map(|(_, element)| match &element.kind {
                    StereoElementKind::Tetrahedral(stereo) => (stereo.center, stereo.orientation),
                    other => panic!("expected tetrahedral stereo, found {other:?}"),
                })
                .collect::<Vec<_>>();
            assert_eq!(unknown, [(AtomIndex::new(0), None)], "{smiles}");
        }
        assert_eq!(structure, before);
    }
}

#[test]
fn molfile_ambiguous_wedge_geometry_never_invents_a_configuration() {
    for points in [
        // Coincident and almost coincident unmarked directions, even with
        // different bond lengths, do not establish a drawing order.
        vec![[0.0, 0.0], [1.0, 0.0], [-1.0, 1.0], [-2.0, 2.0]],
        vec![[0.0, 0.0], [1.0, 0.0], [-1.0, 1.0], [-2.0, 2.01]],
        vec![[0.0, 0.0], [1.0, 0.0], [0.0, 0.0], [0.0, 1.0]],
        vec![[0.0, 0.0]; 4],
        vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [-1.0, 0.0],
            [-2.0, 0.0],
            [-3.0, 0.0],
        ],
    ] {
        for v3000 in [false, true] {
            for scale in [0.1, 1.0, 10.0] {
                for mirror in [-1.0, 1.0] {
                    let source = wedge_drawing(&points, scale, mirror, v3000);
                    let (molecule, report) = read_molfile_with_report(&source).unwrap();
                    assert!(molecule.stereo_elements().next().is_none(), "{source}");
                    assert_eq!(report.issues.len(), 1, "{source}");
                    assert!(report.created_stereo_elements.is_empty());
                }
            }
        }
    }
}

#[test]
fn molfile_specified_tetrahedral_export_requires_a_drawing() {
    let molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    for result in [
        molfile::write(
            &molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
        molfile::write(
            &molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
    ] {
        assert!(
            result.is_err(),
            "zero coordinates cannot encode a wedge configuration"
        );
    }
    let structure = test_structure(&molecule);
    for result in [
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
    ] {
        assert!(
            result.is_err(),
            "a degenerate drawing cannot preserve specified stereo"
        );
    }
}

#[test]
fn molfile_wedge_assembles_tetrahedral_p_with_a_double_bond() {
    let input = r#"tetrahedral phosphorus
  kekule

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 P   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  1  0  0  0
  1  3  2  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
$$$$
"#;
    let molecule = read_sdf_molecules(input)
        .expect("compact phosphorus regression parses")
        .into_iter()
        .next()
        .expect("one molecule");

    assert_eq!(molecule.stereo_elements().count(), 1);
    let element = molecule
        .stereo_elements()
        .next()
        .expect("created tetrahedral element")
        .1;
    assert!(matches!(
        &element.kind,
        StereoElementKind::Tetrahedral(stereo) if stereo.center == AtomIndex::new(0)
    ));
}

#[test]
fn molfile_wedge_assembles_pyramidal_s_with_a_lone_pair() {
    let input = r#"pyramidal sulfur
  kekule

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  1  0  0  0
  1  3  2  0  0  0  0
  1  4  1  0  0  0  0
M  END
$$$$
"#;
    let molecule = read_sdf_molecules(input)
        .expect("compact sulfur regression parses")
        .into_iter()
        .next()
        .expect("one molecule");

    assert_eq!(molecule.stereo_elements().count(), 1);
    let element = molecule
        .stereo_elements()
        .next()
        .expect("created tetrahedral element")
        .1;
    assert!(matches!(
        &element.kind,
        StereoElementKind::Tetrahedral(stereo)
            if stereo.center == AtomIndex::new(0)
                && stereo.carriers.contains(&StereoCarrier::ImplicitLonePair)
    ));
}
