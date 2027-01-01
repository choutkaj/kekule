//! Diagnostics: format errors and their places, bounded reads of input text,
//! and resource limits with the counts they write.

use kekule_core::diagnostics::{
    normalize_line_endings, read_bounded, Count, DiagnosticKind, Format, FormatError, FormatStage,
    LimitExceeded, Resource, SourceLocation,
};

#[test]
fn format_errors_display_format_stage_record_and_location_but_not_their_source() {
    let cause = std::io::Error::new(std::io::ErrorKind::BrokenPipe, "closed");
    let error = FormatError::write(Format::Sdf, DiagnosticKind::Io, "")
        .in_record(3)
        .with_source(cause);
    assert_eq!(
        error.to_string(),
        "Cannot write the SDF output in record 3."
    );
    assert_eq!(
        std::error::Error::source(&error)
            .and_then(|source| source.downcast_ref::<std::io::Error>())
            .map(std::io::Error::kind),
        Some(std::io::ErrorKind::BrokenPipe)
    );

    let located = FormatError::parse(
        Format::Smiles,
        DiagnosticKind::Syntax,
        "Ring bond 1 is not closed.",
    )
    .at(SourceLocation::at_column(1, 4))
    .on_line(7)
    .shift_column(2);
    assert_eq!(located.location(), Some(SourceLocation::at_column(7, 6)));
    assert_eq!(located.record(), None);
    assert_eq!(
        located.to_string(),
        "Cannot parse the SMILES input at line 7, column 6. Ring bond 1 is not closed."
    );
    assert!(std::error::Error::source(&located).is_none());

    let lined = FormatError::interpret(
        Format::Pdb,
        DiagnosticKind::Inconsistent,
        "Atom 3 appears twice.",
    )
    .on_line(2);
    assert_eq!(lined.location(), Some(SourceLocation::at_line(2)));
    assert_eq!(
        lined.to_string(),
        "Cannot interpret the PDB input at line 2. Atom 3 appears twice."
    );
}

#[test]
fn locations_display_line_and_optional_column() {
    assert_eq!(SourceLocation::at_line(4).to_string(), "line 4");
    assert_eq!(
        SourceLocation::at_column(4, 7).to_string(),
        "line 4, column 7"
    );
}

#[test]
fn line_endings_normalize_without_changing_line_numbers() {
    for (input, expected) in [
        ("a\nb", "a\nb"),
        ("a\r\nb\r\n", "a\nb\n"),
        ("a\rb\r\rc", "a\nb\n\nc"),
        ("\r\n\r", "\n\n"),
    ] {
        assert_eq!(normalize_line_endings(input), expected, "{input:?}");
    }
}

#[test]
fn bounded_reads_report_limits_and_encoding_as_typed_kinds() {
    assert_eq!(
        read_bounded("abc".as_bytes(), 3, Format::Smiles).unwrap(),
        "abc"
    );
    let limit = read_bounded("abcd".as_bytes(), 3, Format::Smiles).unwrap_err();
    assert_eq!(
        (limit.format(), limit.stage(), limit.kind()),
        (Format::Smiles, FormatStage::Parse, DiagnosticKind::Limit)
    );
    let encoding = read_bounded([0xff_u8, 0xfe].as_slice(), 10, Format::Pdb).unwrap_err();
    assert_eq!(encoding.kind(), DiagnosticKind::Io);
    assert!(std::error::Error::source(&encoding)
        .and_then(|source| source.downcast_ref::<std::string::FromUtf8Error>())
        .is_some());
}

#[test]
fn limits_report_resource_bound_and_first_excess() {
    assert_eq!(LimitExceeded::check(Resource::Atoms, 3, 3), Ok(()));
    let exceeded = LimitExceeded::check(Resource::Atoms, 3, 5).unwrap_err();
    assert_eq!(
        (exceeded.resource(), exceeded.limit(), exceeded.observed()),
        (Resource::Atoms, 3, 5)
    );
    assert_eq!(
        exceeded.to_string(),
        "Exceeded the atom limit: 5 atoms of 3."
    );
    let work = LimitExceeded::new(Resource::Work, 69_248_000, 69_400_898);
    assert_eq!(
        format!("Ring perception exceeded its {}.", work.describe()),
        "Ring perception exceeded its work limit: 69,400,898 steps of 69,248,000."
    );
    assert_eq!(
        LimitExceeded::first_beyond(Resource::Records, usize::MAX).observed(),
        usize::MAX
    );
    let error = FormatError::parse(Format::Sdf, DiagnosticKind::Limit, "too many records")
        .exceeding(LimitExceeded::first_beyond(Resource::Records, 2));
    assert_eq!(
        error.limit_exceeded(),
        Some(LimitExceeded::new(Resource::Records, 2, 3))
    );
}

#[test]
fn limits_describe_their_counts() {
    assert_eq!(
        LimitExceeded::first_beyond(Resource::Rows, 0)
            .describe()
            .to_string(),
        "row limit: 1 row of 0"
    );
    assert_eq!(
        LimitExceeded::first_beyond(Resource::MatrixEntries, 0)
            .describe()
            .to_string(),
        "matrix entry limit: 1 entry of 0"
    );
}

#[test]
fn counts_group_thousands() {
    for (count, text) in [
        (0, "0"),
        (999, "999"),
        (1_000, "1,000"),
        (12_345, "12,345"),
        (123_456, "123,456"),
        (1_234_567, "1,234,567"),
    ] {
        assert_eq!(Count(count).to_string(), text);
    }
}
