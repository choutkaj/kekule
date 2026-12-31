use kekule_chem::smiles;
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatStage, SourceLocation};
use kekule_core::math::Point3;
use kekule_core::molecule::Element;
use kekule_core::properties::PropertyKey;
use kekule_core::topology::{AtomIndex, Molecule, Topology};
use kekule_core::units::Length;
use kekule_io::{molfile, sdf};

const DISCONNECTED_MOLFILE: &str = "salt-like\nkekule\n\n  2  0  0  0  0  0            999 V2000\n    1.2500    2.5000    3.7500 Na  0  3  0  0  0  0  0  0  0  0  0  0\n   -4.0000    5.5000   -6.2500 Cl  0  5  0  0  0  0  0  0  0  0  0  0\nM  END\n";

const INTERLEAVED_COMPONENT_MOLFILE: &str = "interleaved\nkekule\n\n  4  1  0  0  0  0            999 V2000\n   10.0000   11.0000   12.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   20.0000   21.0000   22.0000 Na  0  3  0  0  0  0  0  0  0  0  0  0\n   30.0000   31.0000   32.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n   40.0000   41.0000   42.0000 Cl  0  5  0  0  0  0  0  0  0  0  0  0\n  1  3  1  0  0  0  0\nM  END\n";

#[test]
fn molfile_reads_locate_each_atom_by_its_source_line() {
    let read = molfile::read(INTERLEAVED_COMPONENT_MOLFILE, &Default::default()).unwrap();
    assert!(read.omitted.is_empty());
    let lines = |atom: AtomIndex| read.atom_lines[atom.index()].line();
    assert_eq!(
        read.atom_lines
            .iter()
            .map(|location| location.line())
            .collect::<Vec<_>>(),
        [5, 6, 7, 8]
    );
    // Each molecule's atoms keep their own source lines.
    assert_eq!(
        read.structure
            .topology()
            .molecules()
            .map(|molecule| molecule.atoms().iter().map(|&atom| lines(atom)).collect())
            .collect::<Vec<Vec<_>>>(),
        [vec![5, 7], vec![6], vec![8]]
    );
}

#[test]
fn empty_molfile_interprets_to_an_empty_topology() {
    let source = "empty\nkekule\n\n  0  0  0  0  0  0            999 V2000\nM  END\n";
    let assert_empty = |topology: &Topology| {
        assert_eq!(topology.atom_count(), 0);
        assert_eq!(topology.bond_count(), 0);
        assert_eq!(topology.molecule_count(), 0);
        // Molecules alone get synthetic residues, so none is added.
        assert_eq!((topology.chain_count(), topology.residue_count()), (0, 0));
    };
    let read = molfile::read(source, &Default::default()).unwrap();
    assert_empty(read.structure.topology());
    assert!(read.atom_lines.is_empty());
    assert!(read.issues.is_empty());
    assert_eq!(read.structure.atom_count(), 0);
    let record = sdf::read(&format!("{source}$$$$\n"), &Default::default()).unwrap();
    assert_eq!(record.record, 1);
    assert_empty(record.molfile.structure.topology());
}

/// What a Molfile read states: its structure's topology and positions, and
/// everything else it holds. Structures of separate reads differ in layout
/// identity alone.
fn molfile_content(read: &molfile::MolfileRead) -> impl PartialEq + std::fmt::Debug + '_ {
    (
        read.structure.topology(),
        read.structure.positions(),
        read.version,
        (&read.title, &read.program, &read.comment, read.chiral_flag),
        &read.data_fields,
        (&read.atom_lines, &read.bond_lines),
        &read.created_stereo_elements,
        &read.omitted,
        &read.issues,
    )
}

/// What an SDF read states, as [`molfile_content`] compares its Molfile.
fn sdf_content(read: &sdf::SdfRead) -> impl PartialEq + std::fmt::Debug + '_ {
    (
        read.record,
        read.location,
        molfile_content(&read.molfile),
        &read.data_fields,
    )
}

fn element(molecule: Molecule<'_>) -> Element {
    let [atom] = molecule.atoms() else {
        panic!("one-atom molecule");
    };
    molecule.topology().atom(*atom).unwrap().element()
}

fn molecule(topology: &Topology, index: usize) -> Molecule<'_> {
    topology.molecule(index).expect("the molecule exists")
}

fn assert_point_close(actual: Point3, expected: Point3) {
    assert!((actual.x - expected.x).abs() < 1.0e-15);
    assert!((actual.y - expected.y).abs() < 1.0e-15);
    assert!((actual.z - expected.z).abs() < 1.0e-15);
}

fn assert_points_close(actual: &[Point3], expected: &[Point3]) {
    assert_eq!(actual.len(), expected.len());
    for (&actual, &expected) in actual.iter().zip(expected) {
        assert_point_close(actual, expected);
    }
}

#[test]
fn smiles_read_keeps_components_in_source_order() {
    let topology = smiles::read("[Na+].[Cl-]", &Default::default())
        .expect("SMILES reads")
        .topology;

    assert_eq!(topology.molecule_count(), 2);
    assert_eq!(element(molecule(&topology, 0)).symbol(), "Na");
    assert_eq!(element(molecule(&topology, 1)).symbol(), "Cl");
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
}

#[test]
fn molfile_read_structure_retains_published_component_geometry() {
    let read = molfile::read(DISCONNECTED_MOLFILE, &Default::default()).expect("Molfile reads");
    let explicit = molfile::read(
        DISCONNECTED_MOLFILE,
        &molfile::MolfileReadOptions::default(),
    )
    .expect("explicit default Molfile read");
    assert_eq!(molfile_content(&read), molfile_content(&explicit));
    let expected = [
        Point3::new(0.125, 0.25, 0.375),
        Point3::new(-0.4, 0.55, -0.625),
    ];
    for (molecule, expected) in read.structure.topology().molecules().zip(expected) {
        let atom = molecule.atoms()[0];
        assert_point_close(
            read.structure
                .positions()
                .get(atom.index())
                .expect("mapped source coordinate"),
            expected,
        );
    }
    let structure = read.structure;
    let topology = structure.shared_topology();

    assert_eq!(topology.molecule_count(), 2);
    assert_eq!(structure.topology().molecule_count(), 2);
    assert_eq!(structure.atom_count(), 2);
    assert_eq!(topology.as_ref(), structure.topology());
    assert_points_close(
        structure.positions().values(),
        &[
            Point3::new(0.125, 0.25, 0.375),
            Point3::new(-0.4, 0.55, -0.625),
        ],
    );
    assert_eq!(element(molecule(structure.topology(), 0)).symbol(), "Na");
    assert_eq!(element(molecule(structure.topology(), 1)).symbol(), "Cl");
    let chain = structure
        .topology()
        .chains()
        .next()
        .expect("synthetic chain");
    assert_eq!(chain.label_id(), "A");
    assert_eq!(chain.author_id(), None);
    assert_eq!(chain.residues().len(), 2);
    for (index, residue) in chain.residues().enumerate() {
        assert_eq!(residue.name(), "UNL");
        assert_eq!(residue.label_seq_id(), Some((index + 1) as i32));
        assert_eq!(
            residue.author_seq_id(),
            Some((index + 1).to_string().as_str())
        );
        assert_eq!(residue.atoms().len(), 1);
    }
}

#[test]
fn molfile_structure_keeps_interleaved_source_atom_order() {
    let structure = molfile::read(INTERLEAVED_COMPONENT_MOLFILE, &Default::default())
        .expect("Molfile structure builds")
        .structure;
    let topology = structure.topology();

    assert_eq!(topology.molecule_count(), 3);
    assert_eq!(
        molecule(topology, 0)
            .atoms()
            .iter()
            .map(|&atom| topology.atom(atom).unwrap().element().symbol())
            .collect::<Vec<_>>(),
        ["C", "O"]
    );
    assert_eq!(element(molecule(topology, 1)).symbol(), "Na");
    assert_eq!(element(molecule(topology, 2)).symbol(), "Cl");
    // Atom order is the atom-block order even though components interleave,
    // so a coordinate file in this order addresses the same atoms.
    assert_eq!(
        topology
            .atoms()
            .map(|(_, atom)| atom.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "Na", "O", "Cl"]
    );
    let molecules = topology
        .atom_ids()
        .map(|atom| topology.molecule_of(atom).unwrap().index())
        .collect::<Vec<_>>();
    assert_eq!(molecules, [0, 1, 0, 2]);
    assert_points_close(
        structure.positions().values(),
        &[
            Point3::new(1.0, 1.1, 1.2),
            Point3::new(2.0, 2.1, 2.2),
            Point3::new(3.0, 3.1, 3.2),
            Point3::new(4.0, 4.1, 4.2),
        ],
    );
}

#[test]
fn sdf_records_read_independently() {
    let input = format!(
        "{DISCONNECTED_MOLFILE}>  <ROLE>\nions\n\n$$$$\nsecond\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    9.0000    8.0000    7.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n$$$$\n"
    );
    let records = sdf::records(input.as_bytes(), &Default::default())
        .collect::<Result<Vec<_>, _>>()
        .expect("every record reads on its own");
    let explicit = sdf::records(input.as_bytes(), &sdf::SdfReadOptions::default())
        .collect::<Result<Vec<_>, _>>()
        .expect("explicit default SDF read");
    assert_eq!(
        records.iter().map(sdf_content).collect::<Vec<_>>(),
        explicit.iter().map(sdf_content).collect::<Vec<_>>()
    );

    assert_eq!(records.len(), 2);
    assert_eq!(records[0].record, 1);
    assert_eq!(records[1].record, 2);
    assert_eq!(records[0].location, SourceLocation::at_line(1));
    assert_eq!(records[1].location, SourceLocation::at_line(12));
    assert_eq!(records[0].data_fields[0].value(), "ions");

    let first = &records[0];
    assert_eq!(first.molfile.title, "salt-like");
    assert_eq!(first.molfile.atom_lines.len(), 2);
    let first_structure = &first.molfile.structure;
    assert_eq!(first_structure.topology().molecule_count(), 2);
    assert_eq!(first_structure.topology().chains().len(), 1);
    assert_eq!(first_structure.topology().residues().len(), 2);
    assert_points_close(
        first_structure.positions().values(),
        &[
            Point3::new(0.125, 0.25, 0.375),
            Point3::new(-0.4, 0.55, -0.625),
        ],
    );

    let second_structure = &records[1].molfile.structure;
    assert_eq!(second_structure.topology().molecule_count(), 1);
    assert_points_close(
        second_structure.positions().values(),
        &[Point3::new(0.9, 0.8, 0.7)],
    );

    let written = sdf::write(
        [&records[1]],
        sdf::SdfWriteOptions::from(molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }),
    )
    .expect("single-component read record writes")
    .0;
    let round_trip = sdf::read(&written, &Default::default()).expect("written record reads");
    assert_eq!(round_trip.molfile.title, "second");
    assert_points_close(
        round_trip.molfile.structure.positions().values(),
        &[Point3::new(0.9, 0.8, 0.7)],
    );
}

#[test]
fn smiles_read_preserves_cardinality_and_matches_record_streaming() {
    let ethanol = smiles::read("CCO", &Default::default())
        .expect("ethanol reads")
        .topology;
    assert_eq!(ethanol.molecule_count(), 1);

    let salt = smiles::read("[Na+].[Cl-]", &Default::default())
        .expect("salt reads")
        .topology;
    assert_eq!(salt.molecule_count(), 2);

    let streamed = smiles::records("[Na+].[Cl-]".as_bytes(), &Default::default())
        .next()
        .expect("one record")
        .expect("salt reads as a record")
        .topology;
    assert_eq!(salt, streamed);
}

#[test]
fn read_types_are_nameable_through_format_facades() {
    let smiles_read: smiles::SmilesRead =
        smiles::read("CC.O", &Default::default()).expect("SMILES reads");
    assert_eq!(smiles_read.atom_spans.len(), 3);
    assert_eq!(smiles_read.topology.molecule_count(), 2);

    let molfile_source = "two components\nkekule\n\n  2  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 O   0  0  0  0  0  0\nM  END\n";
    let molfile_read: molfile::MolfileRead =
        kekule_io::molfile::read(molfile_source, &Default::default()).expect("Molfile reads");
    assert_eq!(molfile_read.atom_lines.len(), 2);
    assert_eq!(molfile_read.structure.atom_count(), 2);
    assert_eq!(molfile_read.structure.topology().molecule_count(), 2);
}

#[test]
fn sdf_interpretation_errors_carry_record_kind_and_input_location() {
    let valid = "valid\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n$$$$\n";
    let unknown = "unknown element\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Xx  0  0  0  0  0  0\nM  END\n$$$$\n";
    let error = sdf::records(format!("{valid}{unknown}").as_bytes(), &Default::default())
        .nth(1)
        .expect("a second record")
        .expect_err("unsupported element fails Molfile interpretation");

    assert_eq!(error.record(), Some(2));
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    // The atom line of the second record, counted in the SDF input.
    assert_eq!(error.location(), Some(SourceLocation::at_line(12)));
    assert_eq!(error.message(), "Element symbol \"Xx\" is unknown.");
    assert_eq!(
        error.to_string(),
        "Cannot interpret the SDF input in record 2 at line 12. Element symbol \"Xx\" is unknown."
    );
    // The Molfile failure is reported as the SDF record's own failure.
    assert_eq!(
        (error.format(), error.stage()),
        (Format::Sdf, FormatStage::Interpret)
    );
    assert!(std::error::Error::source(&error).is_none());
}

#[test]
fn smiles_default_options_and_topology_projection_are_consistent() {
    let default_read = smiles::read("CCO.[Na+]", &Default::default()).expect("default read");
    let explicit_read = smiles::read("CCO.[Na+]", &smiles::SmilesReadOptions::default())
        .expect("explicit default read");
    assert_eq!(default_read, explicit_read);

    assert_eq!(default_read.topology.molecule_count(), 2);

    let topology = default_read.topology;
    assert_eq!(topology.molecule_count(), 2);
    assert_eq!(topology.atom_count(), 4);
    assert_eq!(
        topology
            .molecules()
            .map(|molecule| molecule.atom_count())
            .collect::<Vec<_>>(),
        vec![3, 1]
    );
    assert_eq!((topology.chains().len(), topology.residues().len()), (0, 0));

    let concise = smiles::read("CCO.[Na+]", &Default::default())
        .expect("concise topology builds")
        .topology;
    assert_eq!(concise, topology);
    assert_eq!(
        smiles::read("CCO", &Default::default())
            .expect("connected topology")
            .topology
            .molecule_count(),
        1
    );
}

#[test]
fn many_smiles_components_preserve_source_mappings_and_stereo() {
    // Branches interleave disconnected atoms and ring closures reconnect
    // source fragments. Components cannot be obtained by merely splitting '.'.
    let block = "C1(O.F)CC1.N[C@@H](C)C(=O)O.F/C=C/Cl.c1ccncc1";
    let expected = smiles::read(block, &Default::default()).unwrap();
    let source = vec![block; 256].join(".");
    let actual = smiles::read(&source, &Default::default()).unwrap();
    let (expected_topology, actual_topology) = (&expected.topology, &actual.topology);
    let molecules = expected_topology.molecule_count();
    assert_eq!(actual_topology.molecule_count(), 256 * molecules);
    for (index, molecule) in actual_topology.molecules().enumerate() {
        let baseline = expected_topology.molecule(index % molecules).unwrap();
        assert_eq!(molecule.to_topology().0, baseline.to_topology().0);
    }
    let (atoms, bonds) = (
        expected_topology.atom_count(),
        expected_topology.bond_count(),
    );
    assert_eq!(actual.atom_spans.len(), 256 * atoms);
    assert_eq!(actual.bond_offsets.len(), 256 * bonds);
    assert_eq!(
        actual.created_stereo_elements.len(),
        256 * expected.created_stereo_elements.len()
    );
    for copy in 0..256 {
        let offset = copy * (block.len() + 1);
        for (span, expected) in actual.atom_spans[copy * atoms..]
            .iter()
            .zip(&expected.atom_spans)
        {
            assert_eq!(*span, expected.start + offset..expected.end + offset);
        }
        for (bond_offset, expected) in actual.bond_offsets[copy * bonds..]
            .iter()
            .zip(&expected.bond_offsets)
        {
            assert_eq!(*bond_offset, expected + offset);
        }
    }
}

fn v2000_with_properties(properties: &str) -> String {
    format!(
        "properties\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.2000    0.0000    0.0000 O   0  0  0  0  0  0\n  1  2  1  0  0  0  0\n{properties}M  END\n"
    )
}

fn v3000_with(atom_options: &str, bond_options: &str, blocks: &str) -> String {
    format!(
        "v3000\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0{atom_options}\nM  V30 2 O 1.2 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2{bond_options}\nM  V30 END BOND\n{blocks}M  V30 END CTAB\nM  END\n"
    )
}

#[test]
fn molfile_unsupported_content_is_rejected_by_default_and_reported_on_request() {
    use molfile::MolfileUnsupportedContent as Content;

    // Record syntax follows the BIOVIA CTfile Formats specification (2020).
    let cases = [
        (
            v2000_with_properties("M  STY  1   1 SUP\n"),
            Content::PropertyRecord("STY".to_owned()),
            8,
        ),
        (
            // An atom alias continues on the next line; both form one record.
            v2000_with_properties("A    1\nHO\n"),
            Content::Record("A".to_owned()),
            8,
        ),
        (
            v2000_with_properties("V    1 note\n"),
            Content::Record("V".to_owned()),
            8,
        ),
        (
            format!("{}trailing\n", v2000_with_properties("")),
            Content::TrailingContent,
            9,
        ),
        (
            // HCOUNT is a query constraint: n > 0 is "at least n" and -1 is
            // "none", never a fixed molecular hydrogen count.
            v3000_with(" HCOUNT=2", "", ""),
            Content::AtomOption {
                atom: 0,
                key: "HCOUNT".to_owned(),
            },
            8,
        ),
        (
            v3000_with(" HCOUNT=-1", "", ""),
            Content::AtomOption {
                atom: 0,
                key: "HCOUNT".to_owned(),
            },
            8,
        ),
        (
            v3000_with(" RGROUPS=(1 1)", "", ""),
            Content::AtomOption {
                atom: 0,
                key: "RGROUPS".to_owned(),
            },
            8,
        ),
        (
            v3000_with("", " TOPO=1", ""),
            Content::BondOption {
                bond: 0,
                key: "TOPO".to_owned(),
            },
            12,
        ),
        (
            v3000_with(
                "",
                "",
                "M  V30 BEGIN COLLECTION\nM  V30 MDLV30/HILITE ATOMS=(1 1)\nM  V30 END COLLECTION\n",
            ),
            Content::Collection("MDLV30/HILITE".to_owned()),
            15,
        ),
        (
            v3000_with(
                "",
                "",
                "M  V30 BEGIN SGROUP\nM  V30 1 SUP 0 ATOMS=(1 2) LABEL=CO\nM  V30 END SGROUP\n",
            ),
            Content::Block("SGROUP".to_owned()),
            14,
        ),
        (
            v3000_with("", "", "M  V30 LINKNODE 1 2 2 1 2 1 2\n"),
            Content::Record("LINKNODE".to_owned()),
            14,
        ),
    ];
    let lenient = molfile::MolfileReadOptions {
        lenient: true,
        ..molfile::MolfileReadOptions::default()
    };
    for (input, content, line) in cases {
        let expected = [molfile::MolfileUnsupported {
            content: content.clone(),
            location: SourceLocation::at_line(line),
        }];
        let error = molfile::read(&input, &Default::default()).expect_err("rejected by default");
        assert_eq!(error.kind(), DiagnosticKind::Unsupported, "{content}");
        assert_eq!(error.location(), Some(SourceLocation::at_line(line)));
        assert_eq!(error.message(), format!("The {content} is not supported."));

        let read = molfile::read(&input, &lenient).expect("reported on request");
        assert_eq!(read.omitted, expected, "{content}");
        assert_eq!(
            expected[0].to_string(),
            format!("The {content} at line {line} is not read.")
        );
        assert_eq!(read.structure.atom_count(), 2, "{content}");
        assert_eq!(read.structure.topology().molecule_count(), 1, "{content}");
    }
}

#[test]
fn molfile_keeps_sdf_data_items_after_m_end() {
    // ChEMBL's API appends data items to its molfiles and ends the last
    // value without a blank line or a final newline.
    let input = format!(
        "{}> <chembl_id>\nCHEMBL108821\n\n> <synonyms>  (1)\nfirst\nsecond\n\n> <chembl_pref_name>\nundefined",
        v2000_with_properties("")
    );
    let read =
        molfile::read(&input, &Default::default()).expect("data items are not unsupported content");
    let fields = read
        .data_fields
        .iter()
        .map(|field| (field.name(), field.value(), field.location()))
        .collect::<Vec<_>>();
    assert_eq!(
        fields,
        [
            (
                "chembl_id",
                "CHEMBL108821",
                Some(SourceLocation::at_line(9))
            ),
            (
                "synonyms",
                "first\nsecond",
                Some(SourceLocation::at_line(12))
            ),
            (
                "chembl_pref_name",
                "undefined",
                Some(SourceLocation::at_line(16))
            ),
        ]
    );
    assert!(read.omitted.is_empty());
    assert_eq!(read.structure.atom_count(), 2);

    // In an SDF record the same items belong to the record, not its Molfile.
    let record =
        sdf::read(&format!("{input}\n\n$$$$\n"), &Default::default()).expect("one SDF record");
    assert_eq!(record.data_fields, read.data_fields);
    assert!(record.molfile.data_fields.is_empty());
}

#[test]
fn molfile_rejects_content_after_m_end_that_is_not_a_data_item() {
    let item = "> <chembl_id>\nCHEMBL108821\n";
    let cases = [
        // A second record: the delimiter and everything after it.
        (
            format!("{item}\n$$$$\n{}", v2000_with_properties("")),
            1,
            12,
        ),
        // A value cut off by a delimiter is not an item.
        (format!("{item}$$$$\n"), 0, 9),
        (format!("{item}\n> no name\nvalue\n"), 1, 12),
        (format!("{item}\nloose text\n"), 1, 12),
    ];
    let lenient = molfile::MolfileReadOptions {
        lenient: true,
        ..molfile::MolfileReadOptions::default()
    };
    for (tail, fields, line) in cases {
        let input = format!("{}{tail}", v2000_with_properties(""));
        let read = molfile::read(&input, &lenient).expect("reads leniently");
        assert_eq!(read.data_fields.len(), fields, "{tail:?}");
        assert_eq!(
            read.omitted[0],
            molfile::MolfileUnsupported {
                content: molfile::MolfileUnsupportedContent::TrailingContent,
                location: SourceLocation::at_line(line)
            },
            "{tail:?}"
        );
        let error =
            molfile::read(&input, &Default::default()).expect_err("trailing content is rejected");
        assert_eq!(error.kind(), DiagnosticKind::Unsupported);
        assert_eq!(error.location(), Some(SourceLocation::at_line(line)));
        assert_eq!(
            error.to_string(),
            format!(
                "Cannot interpret the Molfile input at line {line}. The content after \"M  END\" is not supported."
            )
        );
    }
}

fn carbon_record(title: &str) -> String {
    format!(
        "{title}\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n$$$$\n"
    )
}

type StreamItem = Result<(usize, usize, String), (usize, DiagnosticKind, usize)>;

fn stream(records: sdf::SdfRecords<&[u8]>) -> Vec<StreamItem> {
    records
        .map(|record| match record {
            Ok(record) => Ok((record.record, record.location.line(), record.molfile.title)),
            Err(error) => Err((
                error.record().unwrap(),
                error.kind(),
                error.location().unwrap().line(),
            )),
        })
        .collect()
}

#[test]
fn sdf_record_stream_isolates_malformed_records_and_resumes() {
    let malformed =
        "second\nkekule\n\n  1  0  0  0  0  0            999 V2000\natom record\nM  END\n$$$$\n";
    let mut input = carbon_record("first").into_bytes();
    input.extend_from_slice(malformed.as_bytes());
    input.extend_from_slice(b"th\xffird\n");
    input.extend_from_slice(carbon_record("").as_bytes()[1..].as_ref());
    input.extend_from_slice(carbon_record("fourth").as_bytes());

    // Each record occupies seven lines.
    assert_eq!(
        stream(sdf::records(input.as_slice(), &Default::default())),
        [
            Ok((1, 1, "first".to_owned())),
            Err((2, DiagnosticKind::Syntax, 12)),
            Err((3, DiagnosticKind::Io, 15)),
            Ok((4, 22, "fourth".to_owned())),
        ]
    );

    // An oversized record is skipped to its delimiter.
    let long_title = "x".repeat(200);
    let input = format!(
        "{}{}{}",
        carbon_record("first"),
        carbon_record(&long_title),
        carbon_record("third")
    );
    let options = sdf::SdfReadOptions {
        max_record_bytes: 150,
        ..sdf::SdfReadOptions::default()
    };
    assert_eq!(
        stream(sdf::records(input.as_bytes(), &options)),
        [
            Ok((1, 1, "first".to_owned())),
            Err((2, DiagnosticKind::Limit, 8)),
            Ok((3, 15, "third".to_owned())),
        ]
    );

    // Exceeding the record count ends the stream.
    let options = sdf::SdfReadOptions {
        max_records: 1,
        ..sdf::SdfReadOptions::default()
    };
    assert_eq!(
        stream(sdf::records(input.as_bytes(), &options)),
        [
            Ok((1, 1, "first".to_owned())),
            Err((2, DiagnosticKind::Limit, 8)),
        ]
    );

    // Collecting the records fails on the first malformed record.
    let error = sdf::records(
        format!("{}{malformed}", carbon_record("first")).as_bytes(),
        &Default::default(),
    )
    .collect::<Result<Vec<_>, _>>()
    .unwrap_err();
    assert_eq!(
        (error.record(), error.kind(), error.location()),
        (
            Some(2),
            DiagnosticKind::Syntax,
            Some(SourceLocation::at_line(12))
        )
    );
}

#[test]
fn sdf_and_molfile_locations_count_lines_of_the_original_input() {
    let unknown = "unknown\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 Xx  0  0  0  0  0  0\n  1  2  1  0  0  0  0\nM  END\n>  <NAME>\nvalue\n\n$$$$\n";
    let lf = format!("{}{unknown}", carbon_record("first"));
    for input in [lf.clone(), lf.replace('\n', "\r\n"), lf.replace('\n', "\r")] {
        let records = sdf::records(input.as_bytes(), &Default::default()).collect::<Vec<_>>();
        assert_eq!(records.len(), 2);
        assert!(records[0].is_ok());
        let error = records[1].as_ref().unwrap_err();
        assert_eq!(error.record(), Some(2));
        assert_eq!(error.location(), Some(SourceLocation::at_line(13)));

        // The same record with a known element reads, located in the input.
        let known = input.replace("Xx", "O ");
        let records = sdf::records(known.as_bytes(), &Default::default())
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        let record = &records[1];
        assert_eq!(record.location, SourceLocation::at_line(8));
        assert_eq!(
            record.data_fields[0].location(),
            Some(SourceLocation::at_line(16))
        );
    }

    let molfile = "lone CR\rkekule\r\r  1  0  0  0  0  0            999 V2000\r    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\rM  END\r";
    let read = molfile::read(molfile, &Default::default()).unwrap();
    assert_eq!(read.atom_lines[0], SourceLocation::at_line(5));
}

#[test]
fn format_records_match_reads_and_enforce_limits() {
    let smiles_text = "CC(=O)O acetic acid";
    assert_eq!(
        smiles::records(smiles_text.as_bytes(), &Default::default())
            .next()
            .unwrap()
            .unwrap(),
        smiles::read(smiles_text, &Default::default()).unwrap()
    );
    let limited = smiles::SmilesReadOptions {
        max_input_bytes: smiles_text.len() - 1,
        ..smiles::SmilesReadOptions::default()
    };
    let error = smiles::read(smiles_text, &limited).unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Limit, Some(SourceLocation::at_column(1, 1)))
    );
    let error = smiles::records(smiles_text.as_bytes(), &limited)
        .next()
        .unwrap()
        .unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Limit, Some(SourceLocation::at_column(1, 1)))
    );
    let error = smiles::records(b"\xff\xfe".as_slice(), &Default::default())
        .next()
        .unwrap()
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);

    let molfile = "reader\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n";
    let limited = molfile::MolfileReadOptions {
        max_input_bytes: molfile.len() - 1,
        ..molfile::MolfileReadOptions::default()
    };
    let error = molfile::read(molfile, &limited).unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Limit, Some(SourceLocation::at_line(1)))
    );

    let sdf_text = format!("{molfile}$$$$\n");
    let streamed = sdf::records(sdf_text.as_bytes(), &Default::default())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    let read = sdf::read(&sdf_text, &Default::default()).unwrap();
    assert_eq!(
        streamed.iter().map(sdf_content).collect::<Vec<_>>(),
        [sdf_content(&read)]
    );
    let limited = sdf::SdfReadOptions {
        max_record_bytes: molfile.len() - 1,
        ..sdf::SdfReadOptions::default()
    };
    for error in [
        sdf::read(&sdf_text, &limited).unwrap_err(),
        sdf::records(sdf_text.as_bytes(), &limited)
            .next()
            .unwrap()
            .unwrap_err(),
    ] {
        // SDF has no input-wide byte limit any more: the record limit names
        // the line that crosses it, as it always has.
        assert_eq!(
            (error.record(), error.kind(), error.location()),
            (
                Some(1),
                DiagnosticKind::Limit,
                Some(SourceLocation::at_line(6))
            )
        );
    }
}

#[test]
fn molfile_reads_keep_the_three_header_lines() {
    let program = "  kekule  01012600003D";
    let text = format!(
        "water\n{program}\nfrom a drawing\n  0  0  0  0  0  0            999 V2000\nM  END\n"
    );
    for text in [text.clone(), text.replace('\n', "\r\n")] {
        let read = molfile::read(&text, &Default::default()).unwrap();
        assert_eq!(read.title, "water");
        assert_eq!(read.program, program);
        assert_eq!(read.program.get(20..22), Some("3D"));
        assert_eq!(read.comment, "from a drawing");
    }
    let blank = "\n\n\n  0  0  0  0  0  0            999 V2000\nM  END\n";
    let read = molfile::read(blank, &Default::default()).unwrap();
    assert_eq!(
        [
            read.title.as_str(),
            read.program.as_str(),
            read.comment.as_str()
        ],
        [""; 3]
    );
}

#[test]
fn molfile_and_sdf_reads_keep_record_metadata_out_of_properties() {
    let molfile_text = "Header title\nprogram line\ncomment line\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nX  UNSUPPORTED\nM  END\n";
    let unsupported = [molfile::MolfileUnsupported {
        content: molfile::MolfileUnsupportedContent::Record("X".to_owned()),
        location: SourceLocation::at_line(6),
    }];
    let lenient = molfile::MolfileReadOptions {
        lenient: true,
        ..molfile::MolfileReadOptions::default()
    };
    let read = molfile::read(molfile_text, &lenient).expect("Molfile reads");
    assert_eq!(read.title, "Header title");
    assert_eq!(read.structure.topology().molecule_count(), 1);
    assert!(read
        .structure
        .topology()
        .properties()
        .owner()
        .get(&PropertyKey::new("sdf.title").unwrap())
        .is_none());
    assert_eq!(read.atom_lines.len(), 1);
    assert_eq!(read.omitted, unsupported);

    let sdf_text = format!("{molfile_text}>  <FIELD>\nvalue\n\n$$$$\n");
    let lenient = sdf::SdfReadOptions {
        lenient: true,
        ..sdf::SdfReadOptions::default()
    };
    let record = sdf::read(&sdf_text, &lenient).expect("SDF reads");
    let field = &record.data_fields[0];
    assert_eq!(field.value(), "value");
    assert_eq!(field.location(), Some(SourceLocation::at_line(8)));
    assert_eq!(record.molfile.title, "Header title");
    assert_eq!(field.name(), "FIELD");
    assert_eq!(record.molfile.structure.topology().molecule_count(), 1);
    assert!(record
        .molfile
        .structure
        .topology()
        .properties()
        .owner()
        .get(&PropertyKey::new("sdf.field.FIELD").unwrap())
        .is_none());
    assert_eq!(record.molfile.omitted, unsupported);
}

#[test]
fn v3000_structure_writers_preserve_free_format_coordinate_precision() {
    let source = "precision\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.709510123456789 -0.242001234567891 0.000000123456789 1000\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
    let read = molfile::read(source, &Default::default()).unwrap();
    let structure = &read.structure;
    let expected = structure
        .position(AtomIndex::new(0))
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom());
    let check = |actual: &kekule_core::structure::Structure| {
        let point = actual
            .position(AtomIndex::new(0))
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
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
        molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .is_err());
    let direct = molfile::write(
        structure,
        molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    check(
        &molfile::read(&direct, &Default::default())
            .unwrap()
            .structure,
    );
    for version in [
        molfile::MolfileWriteVersion::V3000,
        molfile::MolfileWriteVersion::Auto,
    ] {
        let options = molfile::MolfileWriteOptions {
            version,
            ..molfile::MolfileWriteOptions::default()
        };
        let text = molfile::write(structure, options).unwrap().0;
        assert!(text.lines().nth(3).unwrap().ends_with("V3000"));
        let mut sink = Vec::new();
        molfile::write_to(&mut sink, structure, options).unwrap();
        assert_eq!(sink, text.as_bytes());
        check(&molfile::read(&text, &Default::default()).unwrap().structure);
        let text = sdf::write(
            [structure],
            sdf::SdfWriteOptions::from(molfile::MolfileWriteOptions {
                version,
                ..molfile::MolfileWriteOptions::default()
            }),
        )
        .unwrap()
        .0;
        check(
            &sdf::read(&text, &Default::default())
                .unwrap()
                .molfile
                .structure,
        );
    }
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
    let read = sdf::read(input, &Default::default()).expect("V3000 SDF reads");
    let structure = &read.molfile.structure;
    assert_eq!(structure.topology().molecule_count(), 1);
    assert_eq!(read.molfile.atom_lines.len(), 1);
    let point = structure.positions().values()[0];
    assert!((point.x - 0.125).abs() < 1.0e-15);
    assert!((point.y + 0.25).abs() < 1.0e-15);
    assert!((point.z - 0.375).abs() < 1.0e-15);
}
