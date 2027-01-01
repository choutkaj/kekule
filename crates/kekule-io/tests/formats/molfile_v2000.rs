//! V2000 Molfile fields: coordinates, atom and bond lines, charge codes, and
//! header and data-field metadata through write and read.

use std::num::{NonZeroU16, NonZeroU32};
use std::sync::Arc;

use kekule_core::diagnostics::{
    DiagnosticKind, GeometryField, SourceLocation, UnrepresentablePolicy, WriteOmission,
};
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::PropertyValue;
use kekule_core::stereo::{
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::units::Length;
use kekule_io::sdf::{SdfDataField, SdfRead, SdfRecordSource};
use kekule_io::{molfile, sdf};

use crate::support::{molfile_failure, read_sdf_molecules, FailureStage};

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

fn read_sdf_records(input: &str) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    Ok(sdf::records(input.as_bytes()).collect::<Result<_, _>>()?)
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

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

/// `topology` with every atom at the origin.
fn test_structure(topology: &Topology) -> Structure {
    let positions = Positions::from_angstrom(vec![Point3::default(); topology.atom_count()])
        .expect("finite test positions");
    Structure::new(topology.clone(), positions).expect("test structure builds")
}

/// A V2000 CTAB of the given atom lines (symbol and fields after the
/// coordinates), bond lines and property lines.
fn v2000_ctab(atoms: &[&str], bonds: &[&str], properties: &[&str]) -> String {
    let mut source = format!(
        "audit\nkekule\n\n{:>3}{:>3}  0  0  0  0            999 V2000\n",
        atoms.len(),
        bonds.len()
    );
    for atom in atoms {
        source.push_str(&format!("    0.0000    0.0000    0.0000 {atom}\n"));
    }
    for line in bonds.iter().chain(properties) {
        source.push_str(line);
        source.push('\n');
    }
    source + "M  END\n"
}

#[test]
fn molfile_document_parser_validates_declared_atom_and_bond_records() {
    let invalid_atom =
        "Bad\nprogram\ncomment\n  1  0  0  0  0  0            999 V2000\natom record\nM  END\n";
    let error =
        molfile::read_record(invalid_atom).expect_err("invalid atom syntax must fail parsing");
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert_eq!(error.location(), Some(SourceLocation::at_line(5)));
    assert_eq!(error.message(), "The line of atom 1 is malformed.");

    let invalid_bond = "Bad\nprogram\ncomment\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0\nbond record\nM  END\n";
    let error =
        molfile::read_record(invalid_bond).expect_err("invalid bond syntax must fail parsing");
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert_eq!(error.location(), Some(SourceLocation::at_line(7)));
    assert_eq!(error.message(), "The line of bond 1 is malformed.");
}

#[test]
fn v2000_present_numeric_fields_must_be_numbers() {
    for (atoms, bonds, line, message) in [
        (
            ["C   0  0  0  X  0  0  0  0  0  0  0  0"].as_slice(),
            [].as_slice(),
            5,
            "The hydrogen-count code field of atom 1 is not a number.",
        ),
        (
            &["C   0  0  0  0  0  X  0  0  0  0  0  0"],
            &[],
            5,
            "The valence code field of atom 1 is not a number.",
        ),
        (
            &["C   0  X  0  0  0  0  0  0  0  0  0  0"],
            &[],
            5,
            "The charge code field of atom 1 is not a number.",
        ),
        (
            &["C   0  0  0  0  0  0  0  0  0 1x  0  0"],
            &[],
            5,
            "The atom map field of atom 1 is not a number.",
        ),
        (
            &["C   0  0", "C   0  0"],
            &["  1  2  1  X  0  0  0"],
            7,
            "The stereo field of bond 1 is not a number.",
        ),
    ] {
        let error = molfile::read_record(&v2000_ctab(atoms, bonds, &[])).unwrap_err();
        assert_eq!(
            (error.kind(), error.location(), error.message()),
            (
                DiagnosticKind::Syntax,
                Some(SourceLocation::at_line(line)),
                message
            )
        );
    }
}

#[test]
fn v2000_touching_coordinates_preserve_precision_and_atom_fields() {
    // The larger z occupies the separator column, as in the externally
    // supplied RDKit BMS-986142_3d_chiral drawing.
    for z in [-1535.5894, -15355.5894] {
        let source = format!(
            "coordinates\nkekule\n\n  1  0  0  0  0  0            999 V2000\n   -1.1945   -2.2790{z:10.4} F   0  5  0  0  0 15  0  0  0 17  0  0\nM  END\n"
        );
        let interpreted = molfile::read_record(&source).unwrap();
        let point = interpreted
            .structure
            .positions()
            .get(0)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
        assert!((point.x + 1.1945).abs() < 1.0e-12);
        assert!((point.y + 2.2790).abs() < 1.0e-12);
        assert!((point.z - z).abs() < 1.0e-10);
        let molecule = interpreted.structure.topology();
        let (_, atom) = molecule.atoms().next().unwrap();
        assert_eq!(atom.formal_charge(), -1);
        assert_eq!(atom.atom_map(), NonZeroU32::new(17));
        assert_eq!(atom.hydrogens(), ImplicitHydrogens::Fixed(0));
    }
}

#[test]
fn v2000_charge_codes_and_chunked_metadata_round_trip_semantically() {
    for (charge_code, expected_charge) in
        [(1, 3), (2, 2), (3, 1), (0, 0), (5, -1), (6, -2), (7, -3)]
    {
        let input = format!(
                "charge\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 N   0  {charge_code}  0  0  0  0\nM  END\n"
            );
        let parsed = read_molfile(&input).expect("charge code should parse");
        assert_eq!(
            parsed
                .atom(AtomIndex::new(0))
                .expect("atom")
                .formal_charge(),
            expected_charge
        );
        let written = molfile::write_with(
            &parsed,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("charge should write")
        .0;
        let reparsed = read_molfile(&written).expect("charge should reparse");
        assert_eq!(
            reparsed
                .atom(AtomIndex::new(0))
                .expect("atom")
                .formal_charge(),
            expected_charge
        );
    }

    let mut graph_builder = kekule_core::topology::TopologyEditor::new();
    let mut atom_ids = Vec::new();
    for index in 0..9u32 {
        let mut atom = carbon();
        atom = atom.with_formal_charge(1);
        atom = atom.with_isotope(NonZeroU16::new(13 + index as u16));
        atom = atom.with_radical(AtomRadical::new(1, Some(2)));
        atom = atom.with_atom_map(NonZeroU32::new(index + 1));
        let atom_id = graph_builder
            .add_atom(atom)
            .expect("atom identifier capacity");
        if let Some(previous) = atom_ids.last().copied() {
            graph_builder
                .add_bond(previous, atom_id, BondOrder::Single)
                .expect("chain bond");
        }
        atom_ids.push(atom_id);
    }
    let mut molecule = graph_builder
        .finish()
        .expect("metadata fixture should be connected")
        .0;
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
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("sdf.field.NOTES"),
            PropertyValue::String("line one\nline two".to_owned()),
        )
        .unwrap();
    // A Molfile cannot carry the topology's property; it is left out and
    // reported.
    let v2000 = molfile::MolfileWriteOptions {
        version: molfile::MolfileWriteVersion::V2000,
        properties: UnrepresentablePolicy::Omit,
        ..molfile::MolfileWriteOptions::default()
    };
    let topology_properties = [WriteOmission::GeometryState {
        field: GeometryField::TopologyProperties,
        geometries: 1,
    }];
    let (mol_text, report) =
        molfile::write_with(&molecule, &v2000).expect("metadata molecule should write");
    assert_eq!(report.omissions, topology_properties);
    assert_eq!(mol_text.lines().nth(1), Some("  kekule            2D"));
    assert_eq!(mol_text.matches("M  CHG").count(), 2);
    assert_eq!(mol_text.matches("M  ISO").count(), 2);
    assert_eq!(mol_text.matches("M  RAD").count(), 2);

    let fields = [SdfDataField::new("NOTES", "line one\nline two")];
    let structure = test_structure(&molecule);
    let record = SdfRecordSource {
        title: "metadata title",
        data_fields: &fields,
        ..SdfRecordSource::structure(&structure)
    };
    let (sdf_text, report) = sdf::write_with([record, record], &sdf::SdfWriteOptions::from(v2000))
        .expect("two records should write");
    assert_eq!(
        report.omissions,
        [WriteOmission::GeometryState {
            field: GeometryField::TopologyProperties,
            geometries: 2,
        }]
    );
    assert_eq!(sdf_text.lines().nth(1), Some("  kekule            2D"));
    let records = read_sdf_records(&sdf_text).expect("written records should parse");
    assert_eq!(records.len(), 2);
    for record in records {
        assert_eq!(record.molfile.title, "metadata title");
        assert_eq!(record.data_fields[0].name(), "NOTES");
        assert_eq!(record.data_fields[0].value(), "line one\nline two");
        for index in 0..9u32 {
            let atom = record.molecule().atom(AtomIndex::new(index)).expect("atom");
            assert_eq!(atom.formal_charge(), 1);
            assert_eq!(atom.isotope(), NonZeroU16::new(13 + index as u16));
            assert_eq!(atom.radical(), AtomRadical::new(1, Some(2)));
            assert_eq!(atom.atom_map(), NonZeroU32::new(index + 1));
        }
    }
}

#[test]
fn sdf_v2000_rejects_v3000_and_bad_endpoints() {
    let v3000 = "\
V3000
  kekule

  0  0  0  0  0  0            999 V3000
M  END
$$$$
";
    let err = read_sdf_molecules(v3000).expect_err("V3000 should fail");
    assert!(!err.to_string().is_empty());

    let bad_endpoint = "\
Bad
  kekule

  1  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
$$$$
";
    let err = read_sdf_molecules(bad_endpoint).expect_err("bad endpoint should fail");
    assert!(err.to_string().contains("but the atom block has"));
}

#[test]
fn v2000_malformed_structural_fields_fail_with_structured_kinds_and_lines() {
    let cases = [
            (
                "zero endpoint",
                "Bad\nkekule\n\n  1  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n  0  1  1  0  0  0  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::InvalidReference, Some(6)),
            ),
            (
                "non-ASCII counts",
                "Bad\nkekule\n\né  1  0  0  0  0            999 V2000\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(4)),
            ),
            (
                "non-ASCII atom",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Cé  0  0  0  0  0  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(5)),
            ),
            (
                "truncated atom",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n0.0 C\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(5)),
            ),
            (
                "non-ASCII bond",
                "Bad\nkekule\n\n  1  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n  1  é  1  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
            ),
            (
                "count over format limit",
                "Bad\nkekule\n\n1000 0 V2000\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::InvalidValue, Some(4)),
            ),
            (
                "inconsistent counts",
                "Bad\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
            ),
            (
                "truncated M record",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  CHG  2   1   1\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
            ),
            (
                "zero M-record atom",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  CHG  1   0   1\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::InvalidReference, Some(6)),
            ),
        ];

    for (name, input, expected) in cases {
        let failure = std::panic::catch_unwind(|| molfile_failure(input))
            .unwrap_or_else(|_| panic!("{name} panicked"));
        assert_eq!(failure, expected, "{name}");
    }
}

#[test]
fn sdf_v2000_aromatic_source_is_localized_without_perception() {
    let input = "\
Benzene-ish
  kekule

  2  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0
  1  2  4  0  0  0  0
M  END
$$$$
";

    let molecules = read_sdf_molecules(input).expect("record should parse");
    let mol = &molecules[0];

    assert_eq!(
        mol.bond(BondIndex::new(0)).expect("bond exists").order(),
        BondOrder::Double
    );
}

#[test]
fn mol_v2000_preserves_coordinates_charges_isotopes_radicals_and_atom_maps() {
    let input = "\
charged radical
kekule benchmark
metadata fixture
  2  1  0  0  0  0            999 V2000
    0.1000    0.2000    0.3000 N   0  0  0  0  0  0  0  0  0  7  0  0
    1.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  CHG  1   1   1
M  ISO  1   2  13
M  RAD  1   1   2
M  END
";

    let small = read_molfile(input).expect("mol should parse");
    let atom0 = small.atom(AtomIndex::new(0)).expect("atom exists");
    let atom1 = small.atom(AtomIndex::new(1)).expect("atom exists");
    assert_eq!(atom0.formal_charge(), 1);
    assert_eq!(atom0.radical(), AtomRadical::new(1, Some(2)));
    assert_eq!(atom0.atom_map(), NonZeroU32::new(7));
    assert_eq!(atom1.isotope(), NonZeroU16::new(13));
    assert_eq!(small.atom_count(), 2);
}

#[test]
fn v2000_atom_block_charge_code_four_preserves_a_doublet_radical() {
    let input = "\
doublet
kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  4  0  0  0  0  0  0  0  0  0  0
M  END
";

    let molecule = read_molfile(input).expect("atom-block doublet radical should parse");
    let atom = molecule.atom(AtomIndex::new(0)).expect("radical atom");
    assert_eq!(atom.formal_charge(), 0);
    assert_eq!(atom.radical(), AtomRadical::new(1, Some(2)));
}

#[test]
fn v2000_charge_and_radical_properties_replace_all_legacy_values() {
    let prefix = "precedence\nkekule\n\n  3  2  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  3  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  5  0  0  0  0\n    2.0000    0.0000    0.0000 C   0  4  0  0  0  0\n  1  2  1  0\n  2  3  1  0\n";
    for (properties, expected) in [
        ("M  CHG  1   1  -1\n", [(-1, None), (0, None), (0, None)]),
        (
            "M  RAD  1   1   1\n",
            [(0, AtomRadical::new(2, Some(1))), (0, None), (0, None)],
        ),
        ("M  RAD  1   3   0\n", [(0, None); 3]),
    ] {
        let molecule = read_molfile(&format!("{prefix}{properties}M  END\n")).unwrap();
        let observed = molecule
            .atoms()
            .map(|(_, atom)| (atom.formal_charge(), atom.radical()))
            .collect::<Vec<_>>();
        assert_eq!(observed, expected, "{properties}");
    }

    let entries = [
        "M  CHG  1   1   1",
        "M  CHG  1   2  -1",
        "M  RAD  1   1   2",
        "M  RAD  1   3   3",
    ];
    for order in [[0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]] {
        let properties = order.map(|i| entries[i]).join("\n");
        let molecule = read_molfile(&format!("{prefix}{properties}\nM  END\n")).unwrap();
        let observed = molecule
            .atoms()
            .map(|(_, atom)| (atom.formal_charge(), atom.radical()))
            .collect::<Vec<_>>();
        assert_eq!(
            observed,
            [
                (1, AtomRadical::new(1, Some(2))),
                (-1, None),
                (0, AtomRadical::new(2, Some(3)))
            ],
            "{properties}"
        );
    }
}

#[test]
fn v2000_rejects_unsupported_stereo_and_bond_representations() {
    for bond_line in ["  1  2  1  3  0  0  0", "  1  2  2  4  0  0  0"] {
        let input = format!(
                "bad stereo\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0\n{bond_line}\nM  END\n"
            );
        assert!(read_molfile(&input).is_err());
    }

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
                orientation: Some(DoubleBondOrientation::Opposite),
            },
        )))
        .expect("double-bond stereo");
    let mut molecule = molecule.into_unchecked();
    assert!(molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("specified double-bond stereo should be rejected")
    .message()
    .contains("Molfile stereo needs coordinates"));

    let element = molecule
        .stereo_element_ids()
        .next()
        .expect("stereo element");
    edit(&mut molecule, |editor| {
        editor
            .remove_stereo_element(element)
            .expect("remove stereo element");
    });
    edit(&mut molecule, |editor| {
        editor
            .set_order_unsettled(bond, BondOrder::Quadruple)
            .expect("bond");
    });
    assert!(molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("quadruple bond should be rejected")
    .message()
    .contains("quadruple"));
}

/// Applies a structural edit to a published test topology in place, without
/// publication's checks.
fn edit<R>(molecule: &mut Topology, edit: impl FnOnce(&mut TopologyEditor) -> R) -> R {
    let mut editor = molecule.clone().into_editor();
    let result = edit(&mut editor);
    *molecule = editor.into_unchecked();
    result
}

#[test]
fn v2000_element_symbols_read_in_any_case_and_as_hydrogen_isotopes() {
    // The wwPDB ligand files write symbols in capitals, as `CL` and `FE`.
    let input = v2000_ctab(
        &[
            "CL  0  0  0  0  0  0",
            "FE  0  0  0  0  0  0",
            "D   0  0  0  0  0  0",
            "C   0  0  0  0  0  0",
        ],
        &["  1  4  1  0", "  3  4  1  0"],
        &["M  CHG  1   2   2"],
    );
    let read = molfile::read_record(&input).expect("capital symbols read");
    let topology = read.structure.topology();
    let elements = topology
        .atoms()
        .map(|(_, atom)| atom.element().symbol())
        .collect::<Vec<_>>();
    assert_eq!(elements, ["Cl", "Fe", "H", "C"]);
    let deuterium = topology.atom(AtomIndex::new(2)).unwrap();
    assert_eq!(deuterium.isotope(), NonZeroU16::new(2));
    let notes = read
        .issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(
        notes,
        [
            "The atom at line 5 states the element symbol \"CL\", which is read as \"Cl\".",
            "The atom at line 6 states the element symbol \"FE\", which is read as \"Fe\".",
            "The atom at line 7 states the element symbol \"D\", which is read as \"H\".",
        ]
    );
    // A stated mass number still wins over the one the symbol implies.
    let tritium = v2000_ctab(&["D   0  0  0  0  0  0"], &[], &["M  ISO  1   1   3"]);
    let atom = read_molfile(&tritium).unwrap();
    assert_eq!(
        atom.atom(AtomIndex::new(0)).unwrap().isotope(),
        NonZeroU16::new(3)
    );
    // Writing states the IUPAC symbol.
    let (written, _) = molfile::write(&read.structure).expect("the record writes");
    assert!(written.contains(" Cl  ") && written.contains(" Fe  "));
    // A symbol that is no element in any case is still refused.
    let error = molfile::read(&v2000_ctab(&["XX  0  0  0  0  0  0"], &[], &[])).unwrap_err();
    assert_eq!(error.message(), "Element symbol \"XX\" is unknown.");
}
