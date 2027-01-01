//! V3000 Molfiles: atom configurations, drawn double bonds, declared
//! hydrogens, read limits, raw atoms and bonds, and radicals and metadata
//! through write and read.

use std::num::{NonZeroU16, NonZeroU32};
use std::sync::Arc;

use kekule_chem::perception::Perception;
use kekule_chem::smiles as smiles_api;
use kekule_core::diagnostics::{
    DiagnosticKind, FormatErrorDetail, GeometryField, UnrepresentablePolicy, WriteOmission,
};
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::PropertyValue;
use kekule_core::stereo::{
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
    TetrahedralOrientation, TetrahedralStereo,
};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_core::units::Length;
use kekule_io::sdf::SdfRead;
use kekule_io::{molfile, sdf};

use crate::support::{molfile_failure, positions as test_positions, read_smiles, FailureStage};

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

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
}

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

trait SdfRecordTestExt {
    fn molecule(&self) -> &Topology;
}

impl SdfRecordTestExt for SdfRead {
    fn molecule(&self) -> &Topology {
        let topology = self.molfile.structure.topology();
        assert_eq!(
            topology.molecule_count(),
            1,
            "test record must have one molecule"
        );
        topology
    }
}

#[test]
fn v3000_stereo_projection_uses_unrounded_coordinates() {
    let source = "small drawing\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 4 3 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 F -0.00001 0.00001 0 0\nM  V30 2 C 0 0 0 0\nM  V30 3 C 0.00001 0 0 0\nM  V30 4 F 0.00002 -0.00001 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 2 2 3\nM  V30 3 1 3 4\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
    let interpreted = molfile::read_record(source).unwrap();
    let molecule = interpreted.structure.topology();
    let expected = &molecule.stereo_elements().next().unwrap().1.kind;
    assert!(
        matches!(expected, StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_some())
    );
    // Four-place rounding collapses the drawing and cannot preserve its E/Z.
    assert!(molfile::write_with(
        &interpreted.structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .is_err());
    for version in [
        molfile::MolfileWriteVersion::V3000,
        molfile::MolfileWriteVersion::Auto,
    ] {
        let text = molfile::write_with(
            &interpreted.structure,
            &molfile::MolfileWriteOptions {
                version,
                ..molfile::MolfileWriteOptions::default()
            },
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
fn v3000_atom_cfg_checks_redundant_wedges_and_unknown_precedence() {
    let source = atom_cfg_tetrahedron(1, None);
    let molecule = read_molfile(&source).unwrap();
    let interpreted = molfile::read_record(&source).unwrap();
    let wedged = molfile::write_with(
        &interpreted.structure,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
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
fn molfile_writes_no_e_z_at_ineligible_double_bonds() {
    // Coordinates, flat or not, neither invent an unknown mark for the
    // methylene nor carry an E/Z assertion there, which they cannot express.
    for methyl_z in [0.1, 0.0] {
        let interpretation = molfile::read_record(&drawn_propene(false, methyl_z)).unwrap();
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

        let mut editor = interpretation.structure.topology().edit();
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond: BondIndex::new(0),
                    left: AtomIndex::new(0),
                    right: AtomIndex::new(1),
                    left_carrier: StereoCarrier::Atom(AtomIndex::new(3)),
                    right_carrier: StereoCarrier::Atom(AtomIndex::new(2)),
                    orientation: Some(DoubleBondOrientation::Together),
                },
            )))
            .unwrap();
        let asserted = editor.finish().unwrap().0;
        let structure =
            Structure::new(asserted, interpretation.structure.positions().clone()).unwrap();
        let error = molfile::write(&structure).unwrap_err();
        assert_eq!(
            error.kind(),
            kekule_core::diagnostics::DiagnosticKind::Unsupported
        );
        assert_eq!(
            error.message(),
            "Cannot encode the specified stereo of bond 0. The bond is aromatic, or an endpoint has identical terminal ligands."
        );
    }
}

/// 3D positions in which `molecule` has the configurations its tetrahedral
/// stereo asserts: the atoms on a circle, each stereocenter lifted above or
/// below it, in the first pattern of lifts the coordinates do not contradict.
fn lifted_conformation(molecule: &Topology) -> Positions {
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
                .atom_indices()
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
        let inferred = kekule_chem::stereo::coordinates::infer_coordinate_stereo(
            molecule,
            &positions,
            &Default::default(),
        )
        .unwrap();
        if inferred.disagreements.is_empty() {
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
        let molecule = read_smiles(source).unwrap();
        assert!(
            molecule
                .stereo_elements()
                .all(|(_, element)| matches!(element.kind, StereoElementKind::Tetrahedral(_))),
            "{source}"
        );
        let structure = Structure::new(molecule.clone(), lifted_conformation(&molecule)).unwrap();
        let (text, report) = sdf::write([&structure]).unwrap();
        assert!(report.is_empty(), "{source}");
        let record = sdf::read_record(&text).unwrap();
        // V2000 keeps four decimal places of angstroms.
        let angstroms = |positions: &Positions| {
            (0..positions.len())
                .map(|index| {
                    positions
                        .get(index)
                        .unwrap()
                        .scaled(Length::from_nm(1.0).as_angstrom())
                })
                .collect::<Vec<_>>()
        };
        for (read, written) in angstroms(record.molfile.structure.positions())
            .into_iter()
            .zip(angstroms(structure.positions()))
        {
            assert!(
                (read - written).norm() < 1e-4,
                "{source}: {read:?} {written:?}"
            );
        }
        let reread = record.molecule().clone();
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
        let mut perception = perceive(&molecule).unwrap();
        let mut reread_perception = perceive(&reread).unwrap();
        let expected = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
            .unwrap()
            .assigned;
        assert_eq!(expected.len(), reread.stereo_elements().count(), "{source}");
        assert_eq!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&reread, &mut reread_perception)
                .unwrap()
                .assigned,
            expected,
            "{source}"
        );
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

    let input_error = molfile::read_record_with(
        input,
        &molfile::MolfileReadOptions {
            max_input_bytes: input.len() - 1,
            ..molfile::MolfileReadOptions::default()
        },
    )
    .expect_err("Molfile input limit should apply");
    assert!(input_error.message().contains("input"));

    let atom_error = molfile::read_record_with(
        input,
        &molfile::MolfileReadOptions {
            max_v3000_atoms: 0,
            ..molfile::MolfileReadOptions::default()
        },
    )
    .expect_err("V3000 atom limit should apply");
    assert!(atom_error.message().contains("atom limit"));

    let line_error = molfile::read_record_with(
        input,
        &molfile::MolfileReadOptions {
            max_v3000_logical_line_bytes: 4,
            ..molfile::MolfileReadOptions::default()
        },
    )
    .expect_err("V3000 logical line limit should apply");
    assert!(line_error
        .message()
        .contains("V3000 line exceeds its record size limit"));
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
                .atom(AtomIndex::new(0))
                .expect("stereo center")
                .hydrogens(),
            ImplicitHydrogens::Fixed(1)
        );
        assert_eq!(report.created_stereo_elements.len(), 1);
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

        let interpreted = molfile::read_record(&input).unwrap();
        let written = molfile::write_with(
            &interpreted.structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("canonical stereo should project with its drawing")
        .0;
        let (reparsed, report) =
            read_molfile_with_report(&written).expect("projected V3000 stereo should re-interpret");
        assert_eq!(report.created_stereo_elements.len(), 1);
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

/// A monoradical is a doublet, which both Molfile versions encode as radical
/// code 2 (`M  RAD` value 2 in V2000, `RAD=2` in V3000), as the MDL CTfile
/// specification defines; SMILES writes it back as the bracket atom it came from,
/// with the redundant CX radical annotation.
#[test]
fn mol_writers_encode_single_electron_radicals_as_doublets() {
    let molecule = read_smiles("[CH3]").unwrap();
    let doublet = AtomRadical::new(1, Some(2));
    assert_eq!(molecule.atoms().next().unwrap().1.radical(), doublet);
    let v2000 = molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    assert!(
        v2000.lines().any(|line| line == "M  RAD  1   1   2"),
        "{v2000}"
    );
    let v3000 = molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    assert!(v3000.contains(" RAD=2"), "{v3000}");
    for text in [v2000, v3000] {
        let reread = read_molfile(&text).unwrap();
        assert_eq!(reread.atoms().next().unwrap().1.radical(), doublet);
        assert_eq!(
            smiles_api::write_with(&reread, &smiles_api::SmilesWriteOptions::ordinary()).unwrap(),
            "[CH3] |^1:0|"
        );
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
    let [issue] = report.issues.as_slice() else {
        panic!("one issue: {:?}", report.issues);
    };
    assert_eq!(
        issue.severity(),
        kekule_core::diagnostics::Severity::Warning
    );
    assert!(
        issue
            .message()
            .ends_with("No stereo is read from the coordinates."),
        "{issue}"
    );
    assert!(small.stereo_elements().next().is_none());
    let mol = small;

    assert_eq!(mol.atom_count(), 3);
    assert_eq!(mol.bond_count(), 2);
    assert!(mol
        .properties()
        .owner()
        .get(&String::from("sdf.title"))
        .is_none());
    let atom0 = mol.atom(AtomIndex::new(0)).expect("atom exists");
    let atom1 = mol.atom(AtomIndex::new(1)).expect("atom exists");
    let atom2 = mol.atom(AtomIndex::new(2)).expect("atom exists");
    assert_eq!(atom0.element().symbol(), "N");
    assert_eq!(atom0.formal_charge(), 1);
    assert_eq!(atom0.radical(), AtomRadical::new(1, Some(2)));
    assert_eq!(atom0.atom_map(), NonZeroU32::new(7));
    assert_eq!(atom1.isotope(), NonZeroU16::new(13));
    assert_eq!(atom2.formal_charge(), -1);
    let bond0 = mol.bond(BondIndex::new(0)).expect("bond exists");
    let bond1 = mol.bond(BondIndex::new(1)).expect("bond exists");
    assert_eq!(bond0.order(), BondOrder::Single);
    assert_eq!(bond1.order(), BondOrder::Double);
    assert_eq!(mol.atom_count(), 3);
}

#[test]
fn mol_v3000_writer_round_trips_supported_metadata() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("sdf.title"),
            PropertyValue::String("metadata title".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("sdf.program"),
            PropertyValue::String("metadata program".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("sdf.comment"),
            PropertyValue::String("metadata comment".to_owned()),
        )
        .unwrap();

    let mut nitrogen = Atom::new(Element::from_symbol("N").expect("N"));
    nitrogen = nitrogen.with_formal_charge(1);
    nitrogen = nitrogen.with_radical(AtomRadical::new(1, Some(2)));
    nitrogen = nitrogen.with_atom_map(NonZeroU32::new(42));
    let n = molecule
        .add_atom(nitrogen)
        .expect("atom identifier capacity");

    let mut carbon = carbon();
    carbon = carbon.with_isotope(NonZeroU16::new(13));
    let c = molecule.add_atom(carbon).expect("atom identifier capacity");

    let mut oxygen = oxygen();
    oxygen = oxygen.with_formal_charge(-1);
    let o = molecule.add_atom(oxygen).expect("atom identifier capacity");

    molecule
        .add_bond(n, c, BondOrder::Single)
        .expect("single bond");
    molecule
        .add_bond(c, o, BondOrder::Double)
        .expect("double bond");

    let molecule = molecule.into_unchecked();
    // The topology's properties are no header lines: refused by default,
    // and left out and reported when omitted.
    let v3000 = molfile::MolfileWriteOptions {
        version: molfile::MolfileWriteVersion::V3000,
        ..molfile::MolfileWriteOptions::default()
    };
    assert_eq!(
        molfile::write_with(&molecule, &v3000).unwrap_err().detail(),
        Some(&FormatErrorDetail::UnrepresentableState(
            GeometryField::TopologyProperties
        ))
    );
    let (written, report) = molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            properties: UnrepresentablePolicy::Omit,
            ..v3000
        },
    )
    .expect("V3000 should write");
    assert_eq!(
        report.omissions,
        [WriteOmission::GeometryState {
            field: GeometryField::TopologyProperties,
            geometries: 1
        }]
    );
    assert_eq!(written.lines().nth(1), Some("  kekule            2D"));
    assert!(written.contains("V3000"));
    assert!(written.contains("CHG=1"));
    assert!(written.contains("MASS=13"));
    assert!(written.contains("RAD=2"));

    let reparsed = read_molfile(&written).expect("written V3000 should parse");
    assert!(reparsed
        .properties()
        .owner()
        .get(&String::from("sdf.title"))
        .is_none());
    assert_eq!(
        reparsed
            .atom(AtomIndex::new(0))
            .expect("atom")
            .formal_charge(),
        1
    );
    assert_eq!(
        reparsed.atom(AtomIndex::new(0)).expect("atom").radical(),
        AtomRadical::new(1, Some(2))
    );
    assert_eq!(
        reparsed.atom(AtomIndex::new(0)).expect("atom").atom_map(),
        NonZeroU32::new(42)
    );
    assert_eq!(
        reparsed.atom(AtomIndex::new(1)).expect("atom").isotope(),
        NonZeroU16::new(13)
    );
    assert_eq!(reparsed.atom_count(), 3);
}

#[test]
fn molfile_coordinates_specify_e_z_only_at_locally_eligible_double_bonds() {
    // RDKit 2026.03.3 assigns no E/Z to either propene and Z to the
    // 3D isotopologue, whose 2H and methyl share a side. A flat drawing, like
    // a conformation, gives E/Z only to a bond that can have it.
    let together = DoubleBondStereo {
        bond: BondIndex::new(0),
        left: AtomIndex::new(0),
        right: AtomIndex::new(1),
        left_carrier: StereoCarrier::Atom(AtomIndex::new(3)),
        right_carrier: StereoCarrier::Atom(AtomIndex::new(2)),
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
        mol.bond(BondIndex::new(0)).expect("bond").order(),
        BondOrder::Double
    );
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
fn mol_v3000_writer_rejects_unsupported_stereo_and_bonds() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    molecule.push_stereo_element_unchecked(StereoElement::new(StereoElementKind::Tetrahedral(
        TetrahedralStereo {
            center: a,
            carriers: [StereoCarrier::ImplicitHydrogen; 4],
            orientation: Some(TetrahedralOrientation::Clockwise),
        },
    )));
    let molecule = molecule.into_unchecked();
    assert!(molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("invalid stereo element should be rejected")
    .message()
    .contains("needs coordinates"));

    let mut molecule = kekule_core::topology::TopologyEditor::new();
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
    assert!(molfile::write_with(
        &molecule.snapshot().0,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        }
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
        .set_order_unsettled(bond, BondOrder::Quadruple)
        .expect("bond");
    assert!(molfile::write_with(
        &molecule.snapshot().0,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("quadruple should be rejected")
    .message()
    .contains("quadruple"));
}
