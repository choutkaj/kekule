//! SMILES record parsing: fields, byte spans, components and ring labels.

use kekule_chem::smiles::{self, SmilesReadOptions};
use kekule_core::diagnostics::{DiagnosticKind, FormatError, SourceLocation};
use kekule_core::topology::AtomIndex;

use crate::support::read_smiles;

fn byte_offset(error: &FormatError) -> usize {
    error
        .location()
        .and_then(|location| location.column())
        .expect("SMILES failures carry a byte column")
        - 1
}

#[test]
fn smiles_record_preserves_name_extension_and_original_byte_spans() {
    let source = " \t[Na+].[Cl-]\t|$ion&#124;label;$,unknown:0|  sůl | sample\t ";
    let extension = "|$ion&#124;label;$,unknown:0|";
    let extension_start = source.find(extension).unwrap();
    let error = smiles::read(source, &Default::default()).unwrap_err();
    assert_eq!(byte_offset(&error), extension_start + 1);
    assert!(error.message().contains("CXSMILES"));

    let lenient = smiles::SmilesReadOptions {
        lenient: true,
        ..Default::default()
    };
    let read = smiles::read(source, &lenient).unwrap();
    assert_eq!(read, smiles::read(source, &lenient).unwrap());
    assert_eq!(read.name.as_deref(), Some("sůl | sample"));
    assert_eq!(read.cx_extension.as_deref(), Some(extension));
    assert_eq!(
        read.omitted_cx_fields
            .iter()
            .map(|span| &source[span.clone()])
            .collect::<Vec<_>>(),
        ["$ion&#124;label;$", "unknown:0"]
    );
    let topology = &read.topology;
    assert_eq!(topology.molecule_count(), 2);
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
    // The base SMILES `[Na+].[Cl-]` spans bytes 2..13.
    assert_eq!(read.atom_spans, [2..7, 8..13]);
    for (index, span) in read.atom_spans.iter().enumerate() {
        assert_eq!(&source[span.clone()], ["[Na+]", "[Cl-]"][index]);
    }
}

#[test]
fn smiles_document_keeps_dot_separated_components_before_interpretation() {
    let input = "[Na+].[Cl-]";
    let interpretation = smiles::read(input, &Default::default()).expect("document reads");
    let topology = &interpretation.topology;
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.bond_count(), 0);
    assert_eq!(topology.molecule_count(), 2);
    assert!(topology
        .molecules()
        .all(|molecule| molecule.atom_count() == 1));
    assert_eq!(interpretation.atom_spans.len(), 2);
    assert!(interpretation.bond_offsets.is_empty());
}

#[test]
fn smiles_percent_ring_labels_consume_exactly_two_digits() {
    // `%123` is label 12 then label 3: atom 0 closes rings to atoms 5 and 8.
    let source = "C%123CCCCC%12CCC3";
    let molecule = smiles::read(source, &Default::default()).unwrap().topology;
    assert_eq!(molecule.atom_count(), 9);
    assert_eq!(molecule.bond_count(), 10);
    let atom = AtomIndex::new;
    assert!(molecule.bond_between(atom(0), atom(5)).is_some());
    assert!(molecule.bond_between(atom(0), atom(8)).is_some());
}

#[test]
fn dot_smiles_interprets_as_connected_molecules() {
    let interpretation = smiles::read("CC(=O)[O-].[Na+]", &Default::default()).expect("read salt");
    let topology = &interpretation.topology;
    assert_eq!(topology.molecule_count(), 2);
    let atoms = topology
        .molecules()
        .map(|molecule| molecule.atoms().to_vec())
        .collect::<Vec<_>>();
    assert_eq!(
        atoms,
        [
            (0..4).map(AtomIndex::new).collect::<Vec<_>>(),
            vec![AtomIndex::new(4)],
        ]
    );
    let spans = &interpretation.atom_spans;
    assert_eq!(spans[0], 0..1);
    assert_eq!(spans[4], 11..16);
}

#[test]
fn atom_mappings_retain_document_offsets() {
    let interpretation = smiles::read("C.[Na+]", &Default::default()).expect("read components");
    assert_eq!(interpretation.topology.atom_count(), 2);
    assert_eq!(interpretation.atom_spans[1], 2..7);
}

#[test]
fn dot_smiles_reads_as_one_topology() {
    let topology = smiles::read("C.O", &Default::default())
        .expect("read components")
        .topology;
    assert_eq!(topology.atom_count(), 2);
    assert_eq!(topology.molecule_count(), 2);
}

#[test]
fn smiles_parse_options_bound_input_atoms_and_bonds() {
    let input_error = smiles::read(
        "CC",
        &SmilesReadOptions {
            max_input_bytes: 1,
            ..SmilesReadOptions::default()
        },
    )
    .expect_err("SMILES input byte limit should apply");
    assert!(input_error.message().contains("input"));

    let atom_error = smiles::read(
        "CC",
        &SmilesReadOptions {
            max_atoms: 1,
            ..SmilesReadOptions::default()
        },
    )
    .expect_err("SMILES atom limit should apply");
    assert!(atom_error.message().contains("atom limit"));

    let bond_error = smiles::read(
        "CC",
        &SmilesReadOptions {
            max_bonds: 0,
            ..SmilesReadOptions::default()
        },
    )
    .expect_err("SMILES bond limit should apply");
    assert!(bond_error.message().contains("bond limit"));
}

#[test]
fn smiles_record_metadata_does_not_change_source_atom_order_or_connectivity() {
    for (base, indices) in [
        ("C(.O)N", vec![vec![0, 2], vec![1]]),
        ("C1.C1", vec![vec![0, 1]]),
    ] {
        let source = format!("\t{base}  molécula\twith a name ");
        let interpreted = smiles::read(&source, &Default::default()).unwrap();
        assert_eq!(interpreted.name.as_deref(), Some("molécula\twith a name"));
        assert_eq!(interpreted.cx_extension, None);
        assert!(interpreted.omitted_cx_fields.is_empty());
        let bare = smiles::read(base, &Default::default()).unwrap();
        assert_eq!(interpreted.topology, bare.topology);
        assert_eq!(
            interpreted
                .topology
                .molecules()
                .map(|molecule| molecule
                    .atoms()
                    .iter()
                    .map(|atom| atom.index())
                    .collect::<Vec<_>>())
                .collect::<Vec<_>>(),
            indices
        );
        let spans = &interpreted.atom_spans;
        assert_eq!(spans.len(), interpreted.topology.atom_count());
        assert_eq!(spans.len(), bare.atom_spans.len());
        for (span, original) in spans.iter().zip(&bare.atom_spans) {
            assert_eq!(span, &(original.start + 1..original.end + 1));
        }
    }
}

#[test]
fn smiles_record_stream_locates_records_and_isolates_malformed_lines() {
    let input = b"CCO ethanol\r\n\r\nC1CC bad ring\nc1ccccc1 benzene\rO\xff water\n[Na+].[Cl-] |^1:9| salt\n";
    let records = smiles::records(input.as_slice(), &Default::default())
        .map(|record| match record {
            Ok(read) => Ok((read.line, read.name)),
            Err(error) => Err((error.kind(), error.location())),
        })
        .collect::<Vec<_>>();
    // Interpretation failures are located at the record's input line.
    assert_eq!(
        records,
        [
            Ok((1, Some("ethanol".to_owned()))),
            Err((
                DiagnosticKind::Syntax,
                Some(SourceLocation::at_column(3, 5))
            )),
            Ok((4, Some("benzene".to_owned()))),
            Err((DiagnosticKind::Io, Some(SourceLocation::at_column(5, 2)))),
            Err((
                DiagnosticKind::InvalidReference,
                Some(SourceLocation::at_column(6, 14))
            )),
        ]
    );

    let options = SmilesReadOptions {
        max_input_bytes: 8,
        ..SmilesReadOptions::default()
    };
    let limited = smiles::records(b"CCO\nCCCCCCCCCCCC\nO\n".as_slice(), &options)
        .map(|record| record.map(|read| read.topology))
        .map(|record| record.map_err(|error| (error.kind(), error.location())))
        .collect::<Vec<_>>();
    assert_eq!(
        limited,
        [
            Ok(read_smiles("CCO").unwrap()),
            Err((DiagnosticKind::Limit, Some(SourceLocation::at_column(2, 1)))),
            Ok(read_smiles("O").unwrap()),
        ]
    );
}

#[test]
fn smiles_record_rejects_malformed_framing_and_multiple_records() {
    for (source, offset) in [
        ("C |r", 2),
        ("C |r|name", 5),
        ("C ||||", 4),
        (" \t", 2),
        ("C\nO", 1),
        ("C |$line\nbreak$|", 8),
        ("C name\rnext", 6),
    ] {
        let error = smiles::read(source, &Default::default()).unwrap_err();
        assert_eq!(byte_offset(&error), offset, "{source:?}: {error}");
    }
    assert!(smiles::read("C|r|", &Default::default()).is_err());
    let named = smiles::read("C a name |with literal bars|", &Default::default()).unwrap();
    assert_eq!(named.cx_extension, None);
    assert_eq!(named.name.as_deref(), Some("a name |with literal bars|"));
}

#[test]
fn smiles_record_limits_cover_metadata_and_syntax_errors_point_into_base() {
    let source = "\tCC |unknown:999| molecule";
    // Lenient reading omits the unknown field, so only the limits can fail.
    let options = SmilesReadOptions {
        max_input_bytes: source.len(),
        max_atoms: 2,
        max_bonds: 1,
        lenient: true,
    };
    assert!(smiles::read(source, &options).is_ok());
    for (options, message) in [
        (
            SmilesReadOptions {
                max_input_bytes: source.len() - 1,
                ..options
            },
            "size limit",
        ),
        (
            SmilesReadOptions {
                max_atoms: 1,
                ..options
            },
            "atom limit",
        ),
        (
            SmilesReadOptions {
                max_bonds: 0,
                ..options
            },
            "bond limit",
        ),
    ] {
        assert!(smiles::read(source, &options)
            .unwrap_err()
            .message()
            .contains(message));
    }
    assert_eq!(
        byte_offset(&smiles::read("\tC( title", &Default::default()).unwrap_err()),
        3
    );
    assert_eq!(
        byte_offset(&smiles::read("\t[CH3 title", &Default::default()).unwrap_err()),
        1
    );
    assert_eq!(
        byte_offset(&smiles::read("\tC. title", &Default::default()).unwrap_err()),
        3
    );
}
