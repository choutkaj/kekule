//! V2000 Molfile fields: coordinates, atom and bond lines, charge codes, and
//! header and data-field metadata through write and read.

use std::num::{NonZeroU16, NonZeroU32};
use std::sync::Arc;

use kekule_core::diagnostics::{DiagnosticKind, SourceLocation};
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::Length;
use kekule_io::sdf::{SdfDataField, SdfRead, SdfRecordSource};
use kekule_io::{molfile, sdf};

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
    let topology = molfile::read(input, &Default::default())?
        .structure
        .shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

fn read_sdf_records(input: &str) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    Ok(sdf::records(input.as_bytes(), &Default::default()).collect::<Result<_, _>>()?)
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
    let error = molfile::read(invalid_atom, &Default::default())
        .expect_err("invalid atom syntax must fail parsing");
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert_eq!(error.location(), Some(SourceLocation::at_line(5)));
    assert_eq!(error.message(), "The line of atom 1 is malformed.");

    let invalid_bond = "Bad\nprogram\ncomment\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0\nbond record\nM  END\n";
    let error = molfile::read(invalid_bond, &Default::default())
        .expect_err("invalid bond syntax must fail parsing");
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
        let error = molfile::read(&v2000_ctab(atoms, bonds, &[]), &Default::default()).unwrap_err();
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
        let interpreted = molfile::read(&source, &Default::default()).unwrap();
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
        let written = molfile::write(
            &parsed,
            molfile::MolfileWriteOptions {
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
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.field.NOTES").unwrap(),
            PropertyValue::String("line one\nline two".to_owned()),
        )
        .unwrap();
    let mol_text = molfile::write(
        &molecule,
        molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .expect("metadata molecule should write")
    .0;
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
    let sdf_text = sdf::write(
        [record, record],
        sdf::SdfWriteOptions::from(molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }),
    )
    .expect("two records should write")
    .0;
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
