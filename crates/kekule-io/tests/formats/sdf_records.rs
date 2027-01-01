//! SDF records: their delimiters, data fields, limits and source lines.

use kekule_core::diagnostics::{FormatError, SourceLocation};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_io::sdf::{SdfDataField, SdfRead, SdfReadOptions, SdfRecordSource};
use kekule_io::{molfile, sdf};

use crate::support::read_smiles;

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

fn read_sdf_records(input: &str) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    read_sdf_records_with_options(input, SdfReadOptions::default())
}

fn read_sdf_records_with_options(
    input: &str,
    options: SdfReadOptions,
) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    Ok(sdf::records_with(input.as_bytes(), &options).collect::<Result<_, _>>()?)
}

fn read_sdf_molecules_with_options(
    input: &str,
    options: SdfReadOptions,
) -> Result<Vec<Topology>, Box<dyn std::error::Error>> {
    read_sdf_records_with_options(input, options)?
        .into_iter()
        .map(|record| exactly_one(record.molfile.structure.topology().clone(), "SDF record"))
        .collect::<Result<Vec<_>, _>>()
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

/// `topology` with every atom at the origin.
fn test_structure(topology: &Topology) -> Structure {
    let positions = Positions::from_angstrom(vec![Point3::default(); topology.atom_count()])
        .expect("finite test positions");
    Structure::new(topology.clone(), positions).expect("test structure builds")
}

/// The format error inside a boxed fixture error.
fn format_error<'a>(error: &'a (dyn std::error::Error + 'static)) -> &'a FormatError {
    error
        .downcast_ref()
        .expect("the fixture fails with a format error")
}

#[test]
fn sdf_v2000_can_allow_missing_final_delimiter() {
    let input = "\
Methane
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
M  END
";

    let molecules = read_sdf_molecules_with_options(
        input,
        SdfReadOptions {
            lenient: true,
            ..SdfReadOptions::default()
        },
    )
    .expect("record should parse");

    assert_eq!(molecules.len(), 1);
    assert_eq!(molecules[0].atom_count(), 1);
}

#[test]
fn sdf_v2000_requires_the_final_record_delimiter_by_default() {
    let complete = "\
One
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
M  END
$$$$
";
    let unterminated = "\
Two
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0
M  END
";
    let input = format!("{complete}{unterminated}");

    let error = read_sdf_records(&input)
        .expect_err("a previous delimiter must not waive the final delimiter");
    let error = format_error(&*error);
    assert_eq!(error.record(), Some(2));
    assert!(error.message().contains("does not end with"));

    let records = read_sdf_records_with_options(
        &input,
        SdfReadOptions {
            lenient: true,
            ..SdfReadOptions::default()
        },
    )
    .expect("the explicit permissive option accepts the final record");
    assert_eq!(records.len(), 2);
}

#[test]
fn sdf_v2000_rejects_unstructured_post_ctab_text_and_truly_unterminated_fields() {
    let molfile = "\
One
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
M  END
";
    let stray = format!("{molfile}orphan text\n$$$$\n");
    let error =
        sdf::read_record(&stray).expect_err("unstructured post-CTAB content must not be discarded");
    assert!(error.message().contains("outside a data field"));

    let delimited_field = format!("{molfile}>  <FIELD>\nvalue\n$$$$\n");
    let record = sdf::read_record(&delimited_field)
        .expect("the record delimiter unambiguously terminates the final field");
    assert_eq!(record.data_fields[0].value(), "value");

    let unterminated_field = format!("{molfile}>  <FIELD>\nvalue\n");
    let error = sdf::read_record_with(
        &unterminated_field,
        &SdfReadOptions {
            lenient: true,
            ..SdfReadOptions::default()
        },
    )
    .expect_err("a field at bare end-of-input still requires a blank terminator");
    assert!(error.message().contains("does not end with a blank line"));
}

#[test]
fn sdf_v2000_parse_limits_bound_input_records_and_record_size() {
    let record = "\
One
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
M  END
$$$$
";
    let two_records = format!("{record}{record}");

    let record_count_error = sdf::records_with(
        two_records.as_bytes(),
        &SdfReadOptions {
            max_records: 1,
            ..SdfReadOptions::default()
        },
    )
    .collect::<Result<Vec<_>, _>>()
    .expect_err("record count limit should reject the second record");
    assert_eq!(record_count_error.record(), Some(2));
    assert!(record_count_error.message().contains("record limit"));

    let record_size_error = sdf::read_record_with(
        record,
        &SdfReadOptions {
            max_record_bytes: 1,
            ..SdfReadOptions::default()
        },
    )
    .expect_err("record byte limit should apply while scanning");
    assert_eq!(record_size_error.record(), Some(1));
    assert!(record_size_error.message().contains("record size limit"));
}

#[test]
fn sdf_v2000_fields_round_trip_leading_greater_than_lines_and_reject_unsafe_metadata() {
    let molecule = read_smiles("C").expect("methane parses");
    let structure = test_structure(&molecule);
    let fields = [SdfDataField::new("NOTES", "> leading marker\nsecond line")];
    let record = SdfRecordSource {
        title: "safe title",
        data_fields: &fields,
        ..SdfRecordSource::structure(&structure)
    };
    let written = sdf::write_with(
        [record],
        &sdf::SdfWriteOptions::from(molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }),
    )
    .expect("representable field should write")
    .0;
    let reparsed = read_sdf_records(&written).expect("written field should parse");
    assert_eq!(
        reparsed[0].data_fields[0].value(),
        "> leading marker\nsecond line"
    );

    for (title, field, expected) in [
        (
            "unsafe\ntitle",
            SdfDataField::new("FIELD", "value"),
            "title contains a line break",
        ),
        ("safe", SdfDataField::new(" BAD ", "value"), "field name"),
        (
            "safe",
            SdfDataField::new("FIELD", "first\n\nthird"),
            "blank line",
        ),
        (
            "safe",
            SdfDataField::new("FIELD", "first\n$$$$\nthird"),
            "\"$$$$\" line",
        ),
    ] {
        let fields = [field];
        let record = SdfRecordSource {
            title,
            data_fields: &fields,
            ..SdfRecordSource::structure(&structure)
        };
        let error = sdf::write_with(
            [record],
            &sdf::SdfWriteOptions::from(molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            }),
        )
        .expect_err("unrepresentable SDF metadata must fail");
        assert!(error.to_string().contains(expected), "{expected}: {error}");
    }
}

#[test]
fn record_locations_count_lines_of_the_original_input() {
    let unknown = "unknown\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 Xx  0  0  0  0  0  0\n  1  2  1  0  0  0  0\nM  END\n";
    let first = "first\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n$$$$\n";
    let lf = format!("{first}{unknown}$$$$\n");
    // The unknown element of the second record fails at its atom line; the
    // same record with a known element reads with its atom and bond lines.
    let known = lf.replace("Xx", "O ");
    for (unknown, known) in [
        (lf.clone(), known.clone()),
        (lf.replace('\n', "\r\n"), known.replace('\n', "\r\n")),
        (lf.replace('\n', "\r"), known.replace('\n', "\r")),
    ] {
        let reads = kekule_io::sdf::records(unknown.as_bytes()).collect::<Vec<_>>();
        let [Ok(_), Err(error)] = reads.as_slice() else {
            panic!("the first record reads and the second fails: {reads:?}");
        };
        assert_eq!(error.record(), Some(2));
        assert_eq!(error.location(), Some(SourceLocation::at_line(13)));
        let reads = kekule_io::sdf::records(known.as_bytes())
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        let record = &reads[1].molfile;
        assert_eq!(record.atom_lines[1], SourceLocation::at_line(13));
        assert_eq!(record.bond_lines[0], SourceLocation::at_line(14));
    }
}

#[test]
fn sdf_v2000_parses_single_record_atoms_bonds_and_fields() {
    let input = "\
Water
  kekule
comment
  2  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0
    1.0000    0.0000    0.0000 H   0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
>  <NAME>
water

$$$$
";

    let records = read_sdf_records(input).expect("record should parse");
    let mol = records[0].molecule();

    assert_eq!(records.len(), 1);
    assert_eq!(mol.atom_count(), 2);
    assert_eq!(mol.bond_count(), 1);
    assert_eq!(
        mol.atom(AtomIndex::new(0))
            .expect("atom exists")
            .element()
            .symbol(),
        "O"
    );
    assert_eq!(
        mol.bond(BondIndex::new(0)).expect("bond exists").order(),
        BondOrder::Single
    );
    assert_eq!(records[0].data_fields[0].value(), "water");
}

#[test]
fn sdf_v2000_parses_multiple_records_in_order() {
    let input = "\
One
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
M  END
$$$$
Two
  kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0
M  END
$$$$
";

    let records = read_sdf_records(input).expect("records should parse");

    assert_eq!(records.len(), 2);
    assert_eq!(records[0].molfile.title, "One");
    assert_eq!(records[1].molfile.title, "Two");
    assert_eq!(
        records[1]
            .molecule()
            .atom(AtomIndex::new(0))
            .expect("atom exists")
            .element()
            .symbol(),
        "O"
    );
}

#[test]
fn mol_and_sdf_v2000_writers_round_trip_metadata_and_fields() {
    let input = "\
ammonium_acetate_like
kekule benchmark
M CHG and M ISO fixture
  4  3  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    1.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.6000    0.7000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.6000   -0.7000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  2  0  0  0  0
  2  4  1  0  0  0  0
M  CHG  2   1   1   4  -1
M  ISO  1   2  13
M  END
>  <fixture_id>
charged_isotope_records

$$$$
";

    let records = read_sdf_records(input).expect("sdf should parse");
    let sdf = sdf::write_with(
        &records,
        &sdf::SdfWriteOptions::from(molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }),
    )
    .expect("sdf should write")
    .0;
    let reparsed = read_sdf_records(&sdf).expect("written sdf parses");

    assert_eq!(reparsed.len(), 1);
    assert_eq!(
        reparsed[0]
            .molecule()
            .atom(AtomIndex::new(0))
            .expect("atom")
            .formal_charge(),
        1
    );
    assert_eq!(
        reparsed[0].data_fields[0].value(),
        "charged_isotope_records"
    );
}

#[test]
fn record_fields_read_set_and_remove_by_name() {
    let text = "ligand\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n> <ID>\nL1\n\n> <note>\nfirst\n\n> <note>\nsecond\n\n$$$$\n";
    let mut record = sdf::read_record(text).unwrap();
    assert_eq!(record.field("ID"), Some("L1"));
    assert_eq!(record.field("note"), Some("first"));
    assert_eq!(record.field("id"), None);
    // Setting replaces the first field of the name and drops its duplicates.
    record.set_field("note", "only");
    assert_eq!(
        record
            .data_fields
            .iter()
            .map(|field| (field.name(), field.value()))
            .collect::<Vec<_>>(),
        [("ID", "L1"), ("note", "only")]
    );
    record.set_field("score", "7.5");
    assert_eq!(record.data_fields.last().unwrap().name(), "score");
    assert_eq!(record.remove_field("ID"), Some("L1".to_owned()));
    assert_eq!(record.remove_field("ID"), None);
    // The record writes with its new fields and reads back with them.
    let (written, _) = sdf::write(&record).unwrap();
    let back = sdf::read_record(&written).unwrap();
    assert_eq!(back.field("note"), Some("only"));
    assert_eq!(back.field("score"), Some("7.5"));
    assert_eq!(back.field("ID"), None);
}
