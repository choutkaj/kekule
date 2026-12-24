//! Typed SDF documents: record framing, data fields, streaming record
//! readers, and per-record interpretation.

use std::io::{BufReader, Read};
use std::sync::Arc;

use crate::diagnostics::{
    read_bounded, DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};
use crate::molecule::Molecule;
use crate::structure::Structure;
use crate::topology::Topology;

use crate::io::lines::read_line;
use crate::io::molfile::document::{
    parse_molfile_lines, MolfileDocument, MolfileLines, MolfileParseOptions, MolfileUnsupported,
};
use crate::io::molfile::interpret::{MolfileInterpretOptions, MolfileInterpretationReport};

/// Resource and record-boundary policy for SDF parsing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SdfParseOptions {
    allow_missing_final_delimiter: bool,
    max_input_bytes: usize,
    max_records: usize,
    max_record_bytes: usize,
}

impl SdfParseOptions {
    /// Accept a nonempty final record without its terminating `$$$$` line.
    pub const fn allow_missing_final_delimiter(&self) -> bool {
        self.allow_missing_final_delimiter
    }

    /// Sets [`Self::allow_missing_final_delimiter`].
    #[must_use]
    pub const fn with_allow_missing_final_delimiter(
        mut self,
        allow_missing_final_delimiter: bool,
    ) -> Self {
        self.allow_missing_final_delimiter = allow_missing_final_delimiter;
        self
    }

    /// Maximum UTF-8 byte length of a complete input parsed as one document.
    /// Streaming record readers hold one record at a time and ignore it.
    pub const fn max_input_bytes(&self) -> usize {
        self.max_input_bytes
    }

    /// Sets [`Self::max_input_bytes`].
    #[must_use]
    pub const fn with_max_input_bytes(mut self, max_input_bytes: usize) -> Self {
        self.max_input_bytes = max_input_bytes;
        self
    }

    /// Maximum number of nonempty records.
    pub const fn max_records(&self) -> usize {
        self.max_records
    }

    /// Sets [`Self::max_records`].
    #[must_use]
    pub const fn with_max_records(mut self, max_records: usize) -> Self {
        self.max_records = max_records;
        self
    }

    /// Maximum normalized byte length of one record, excluding its delimiter.
    pub const fn max_record_bytes(&self) -> usize {
        self.max_record_bytes
    }

    /// Sets [`Self::max_record_bytes`].
    #[must_use]
    pub const fn with_max_record_bytes(mut self, max_record_bytes: usize) -> Self {
        self.max_record_bytes = max_record_bytes;
        self
    }
}

impl SdfParseOptions {
    /// The [`Default`] bound of [`Self::max_input_bytes`].
    pub const DEFAULT_MAX_INPUT_BYTES: usize = 256 * 1024 * 1024;
    /// The [`Default`] bound of [`Self::max_records`].
    pub const DEFAULT_MAX_RECORDS: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_record_bytes`].
    pub const DEFAULT_MAX_RECORD_BYTES: usize = 64 * 1024 * 1024;
}

impl Default for SdfParseOptions {
    fn default() -> Self {
        Self {
            allow_missing_final_delimiter: false,
            max_input_bytes: Self::DEFAULT_MAX_INPUT_BYTES,
            max_records: Self::DEFAULT_MAX_RECORDS,
            max_record_bytes: Self::DEFAULT_MAX_RECORD_BYTES,
        }
    }
}

/// An SDF parse failure in the 1-based nonempty `record`, on `line` of the
/// input.
fn sdf_parse_error(
    record: usize,
    kind: DiagnosticKind,
    line: usize,
    message: impl Into<String>,
) -> FormatError {
    FormatError::parse(Format::Sdf, kind, message)
        .at(SourceLocation::at_line(line))
        .in_record(record)
}

/// One SDF data item: a `> <name>` header and its value lines.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SdfDataField {
    name: String,
    value: String,
    location: Option<SourceLocation>,
}

impl SdfDataField {
    /// A data field for writing, without a source location.
    pub fn new(name: impl Into<String>, value: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            value: value.into(),
            location: None,
        }
    }

    /// The field name between `<` and `>` of the header, trimmed.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The value lines joined with `\n`, without the terminating blank line.
    pub fn value(&self) -> &str {
        &self.value
    }

    /// The field header line of a parsed field; `None` for a field built
    /// with [`Self::new`].
    pub const fn location(&self) -> Option<SourceLocation> {
        self.location
    }
}

/// One independently interpretable parsed SDF source record.
#[derive(Debug, Clone, PartialEq)]
pub struct SdfRecord {
    molfile: MolfileDocument,
    data_fields: Vec<SdfDataField>,
    number: usize,
    location: SourceLocation,
}

impl SdfRecord {
    /// The Molfile title line of the record.
    pub fn title(&self) -> &str {
        self.molfile.title()
    }

    /// The record's Molfile, located in the SDF input.
    pub fn molfile(&self) -> &MolfileDocument {
        &self.molfile
    }

    /// Data fields in source order; duplicate names are kept.
    pub fn data_fields(&self) -> &[SdfDataField] {
        &self.data_fields
    }

    /// The 1-based number of this record among nonempty records.
    pub const fn number(&self) -> usize {
        self.number
    }

    /// The first line of the record.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }

    /// Interprets this independently meaningful record once into its richest
    /// canonical one-structure state. Unsupported content fails or is omitted
    /// and reported, as `options` selects.
    ///
    /// # Errors
    ///
    /// The errors of [`MolfileDocument::interpret`], reported in
    /// [`Format::Sdf`] with this record's number.
    pub fn interpret(
        &self,
        options: MolfileInterpretOptions,
    ) -> Result<SdfRecordInterpretation, FormatError> {
        let (structure, molfile_components, omitted) = self
            .molfile
            .interpret(options)
            .map_err(|error| error.in_format(Format::Sdf).in_record(self.number))?
            .into_parts();
        let report = SdfRecordInterpretationReport {
            record: self.number,
            location: Some(self.location),
            molfile_components,
            omitted,
        };
        Ok(SdfRecordInterpretation {
            title: self.title().to_owned(),
            structure,
            data_fields: self.data_fields.clone(),
            report,
        })
    }
}

/// Every record of one SDF input, parsed. Interpret records individually;
/// a record's interpretation never depends on its siblings.
#[derive(Debug, Clone, PartialEq)]
pub struct SdfDocument {
    records: Vec<SdfRecord>,
}

impl SdfDocument {
    /// The nonempty records in source order.
    pub fn records(&self) -> &[SdfRecord] {
        &self.records
    }

    /// Consumes the document into its records, in source order.
    pub fn into_records(self) -> Vec<SdfRecord> {
        self.records
    }
}

/// Rich canonical interpretation of one SDF record.
///
/// The owned structure is the single authoritative topology/geometry state. Its
/// molecule and topology projections never reinterpret the source.
#[derive(Debug, Clone, PartialEq)]
pub struct SdfRecordInterpretation {
    title: String,
    structure: Structure,
    data_fields: Vec<SdfDataField>,
    report: SdfRecordInterpretationReport,
}

impl SdfRecordInterpretation {
    /// Creates a writable SDF record from an already canonical structure.
    ///
    /// Source correspondence is empty because this value did not originate
    /// from SDF parsing. Parsed records receive a populated report through the
    /// authoritative interpreter.
    pub fn new(
        title: impl Into<String>,
        structure: Structure,
        data_fields: Vec<SdfDataField>,
    ) -> Self {
        Self {
            title: title.into(),
            structure,
            data_fields,
            report: SdfRecordInterpretationReport::empty(),
        }
    }

    /// The record title, written as the Molfile title line.
    pub fn title(&self) -> &str {
        &self.title
    }

    /// Borrows molecule definitions once per instance in authoritative
    /// topology instance order.
    pub fn molecules(&self) -> impl ExactSizeIterator<Item = &Molecule> + DoubleEndedIterator {
        self.structure
            .topology()
            .instances()
            .map(|instance| instance.molecule())
    }

    /// Clones one molecule per topology instance, in instance order, so a
    /// reused definition appears once per instance.
    pub fn into_molecules(self) -> Vec<Molecule> {
        self.structure
            .topology()
            .instances()
            .map(|instance| instance.molecule().clone())
            .collect()
    }

    /// The authoritative structure: topology and coordinates in angstroms.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// The structure's topology.
    pub fn topology(&self) -> &Topology {
        self.structure.topology()
    }

    /// Consumes the format wrapper into its structure.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// Consumes the format wrapper and retains shared ownership of its exact
    /// structure topology.
    pub fn into_topology(self) -> Arc<Topology> {
        self.structure.shared_topology()
    }

    /// Data fields in record order.
    pub fn data_fields(&self) -> &[SdfDataField] {
        &self.data_fields
    }

    /// Source correspondence and omitted content of the record.
    pub fn report(&self) -> &SdfRecordInterpretationReport {
        &self.report
    }

    /// Splits the interpretation into its title, structure, data fields, and
    /// report.
    pub fn into_parts(
        self,
    ) -> (
        String,
        Structure,
        Vec<SdfDataField>,
        SdfRecordInterpretationReport,
    ) {
        (self.title, self.structure, self.data_fields, self.report)
    }
}

/// Source correspondence of one interpreted SDF record; empty (record 0, no
/// location) for a record built with [`SdfRecordInterpretation::new`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SdfRecordInterpretationReport {
    record: usize,
    location: Option<SourceLocation>,
    molfile_components: Vec<MolfileInterpretationReport>,
    omitted: Vec<MolfileUnsupported>,
}

impl SdfRecordInterpretationReport {
    pub(crate) const fn empty() -> Self {
        Self {
            record: 0,
            location: None,
            molfile_components: Vec::new(),
            omitted: Vec::new(),
        }
    }

    /// The 1-based source record number; 0 for records not produced by parsing.
    pub const fn record(&self) -> usize {
        self.record
    }

    /// The first line of the source record; `None` for records not produced
    /// by parsing.
    pub const fn location(&self) -> Option<SourceLocation> {
        self.location
    }

    /// Molfile source correspondence, one report per connected component in
    /// topology instance order.
    pub fn molfile_components(&self) -> &[MolfileInterpretationReport] {
        &self.molfile_components
    }

    /// Unsupported Molfile content omitted under
    /// [`UnsupportedContent::Report`](crate::diagnostics::UnsupportedContent::Report).
    pub fn omitted(&self) -> &[MolfileUnsupported] {
        &self.omitted
    }
}

pub(crate) fn parse_sdf_document(
    input: &str,
    options: SdfParseOptions,
) -> Result<SdfDocument, FormatError> {
    if input.len() > options.max_input_bytes {
        let limit = LimitExceeded::new(Resource::InputBytes, options.max_input_bytes, input.len());
        return Err(sdf_parse_error(
            1,
            DiagnosticKind::Limit,
            1,
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    let records = SdfRecords::new(input.as_bytes(), options).collect::<Result<_, _>>()?;
    Ok(SdfDocument { records })
}

/// Reads and parses a complete SDF input, enforcing the byte limit while reading.
pub(crate) fn parse_sdf_reader(
    reader: impl Read,
    options: SdfParseOptions,
) -> Result<SdfDocument, FormatError> {
    let input = read_bounded(reader, options.max_input_bytes, Format::Sdf)
        .map_err(|error| error.at(SourceLocation::at_line(1)).in_record(1))?;
    parse_sdf_document(&input, options)
}

/// Streams SDF records one at a time.
///
/// Records are split at `$$$$` lines without reading their content, so a
/// malformed, oversized, or non-UTF-8 record yields one error and reading
/// resumes at the next record. Memory is bounded by one record. A failure to
/// read the input, or exceeding the record-count limit, ends the stream.
#[derive(Debug)]
pub struct SdfRecords<R> {
    reader: BufReader<R>,
    options: SdfParseOptions,
    line: Vec<u8>,
    lines_read: usize,
    records: usize,
    done: bool,
}

impl<R: Read> SdfRecords<R> {
    /// Streams the records of `reader` under the record limits of `options`;
    /// [`SdfParseOptions::max_input_bytes`] does not apply.
    pub fn new(reader: R, options: SdfParseOptions) -> Self {
        Self {
            reader: BufReader::new(reader),
            options,
            line: Vec::new(),
            lines_read: 0,
            records: 0,
            done: false,
        }
    }

    fn record_error(
        &self,
        kind: DiagnosticKind,
        line: usize,
        message: impl Into<String>,
    ) -> FormatError {
        sdf_parse_error(self.records + 1, kind, line, message)
    }

    /// Numbers a completed record and enforces the record-count limit.
    fn finish(&mut self, first_line: usize) -> Result<usize, FormatError> {
        if self.records >= self.options.max_records {
            self.done = true;
            let limit = LimitExceeded::first_beyond(Resource::Records, self.options.max_records);
            return Err(self
                .record_error(
                    DiagnosticKind::Limit,
                    first_line,
                    format!("The SD file exceeds its {}.", limit.describe()),
                )
                .exceeding(limit));
        }
        self.records += 1;
        Ok(self.records)
    }
}

impl<R: Read> Iterator for SdfRecords<R> {
    type Item = Result<SdfRecord, FormatError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut text = String::new();
        let mut lines = Vec::<std::ops::Range<usize>>::new();
        let mut first_line = self.lines_read + 1;
        let mut nonblank = false;
        let mut failure = None::<FormatError>;
        let mut bytes = 0usize;
        loop {
            let truncated = match read_line(
                &mut self.reader,
                &mut self.line,
                self.options.max_record_bytes,
            ) {
                Ok(Some(truncated)) => truncated,
                Ok(None) => {
                    self.done = true;
                    if !nonblank && failure.is_none() {
                        return None;
                    }
                    let record = self.finish(first_line);
                    return Some(match (record, failure) {
                        (Err(error), _) | (Ok(_), Some(error)) => Err(error),
                        (Ok(record), None) if self.options.allow_missing_final_delimiter => {
                            parse_sdf_record(record, &text, &lines, first_line, false)
                        }
                        (Ok(record), None) => Err(sdf_parse_error(
                            record,
                            DiagnosticKind::Syntax,
                            self.lines_read,
                            "The last record does not end with \"$$$$\".",
                        )),
                    });
                }
                Err(error) => {
                    self.done = true;
                    return Some(Err(self
                        .record_error(DiagnosticKind::Io, self.lines_read + 1, "")
                        .with_source(error)));
                }
            };
            self.lines_read += 1;
            let number = self.lines_read;
            if !truncated && self.line.trim_ascii() == b"$$$$" {
                if !nonblank && failure.is_none() {
                    // Blank lines between delimiters are not a record.
                    text.clear();
                    lines.clear();
                    first_line = number + 1;
                    bytes = 0;
                    continue;
                }
                return Some(match (self.finish(first_line), failure) {
                    (Err(error), _) | (Ok(_), Some(error)) => Err(error),
                    (Ok(record), None) => parse_sdf_record(record, &text, &lines, first_line, true),
                });
            }
            if failure.is_some() {
                continue;
            }
            bytes = bytes.saturating_add(self.line.len() + 1);
            if truncated || bytes > self.options.max_record_bytes {
                let limit = LimitExceeded::new(
                    Resource::RecordBytes,
                    self.options.max_record_bytes,
                    bytes.max(self.options.max_record_bytes.saturating_add(1)),
                );
                failure = Some(
                    self.record_error(
                        DiagnosticKind::Limit,
                        number,
                        format!("The record exceeds its {}.", limit.describe()),
                    )
                    .exceeding(limit),
                );
                continue;
            }
            match std::str::from_utf8(&self.line) {
                Ok(line) => {
                    nonblank |= !line.trim().is_empty();
                    let start = text.len();
                    text.push_str(line);
                    lines.push(start..text.len());
                }
                Err(error) => {
                    failure = Some(
                        self.record_error(
                            DiagnosticKind::Io,
                            number,
                            "The record is not valid UTF-8.",
                        )
                        .with_source(error),
                    );
                }
            }
        }
    }
}

impl<R: Read> std::iter::FusedIterator for SdfRecords<R> {}

fn parse_sdf_record(
    record: usize,
    text: &str,
    ranges: &[std::ops::Range<usize>],
    first_line: usize,
    ended_by_delimiter: bool,
) -> Result<SdfRecord, FormatError> {
    let lines = ranges
        .iter()
        .map(|range| &text[range.clone()])
        .collect::<Vec<_>>();
    let molfile_lines = MolfileLines::new(&lines, first_line);
    let (molfile, end) = parse_molfile_lines(molfile_lines, MolfileParseOptions::default())
        .map_err(|error| error.in_format(Format::Sdf).in_record(record))?;
    let (data_fields, stop) = parse_data_items(molfile_lines, end + 1, ended_by_delimiter);
    if let Some((index, stop)) = stop {
        let message = match stop {
            DataItemsStop::OutsideField => "The line lies outside a data field.",
            DataItemsStop::UnnamedHeader => "The data field header has no name in angle brackets.",
            DataItemsStop::Unterminated => "The data field does not end with a blank line.",
        };
        return Err(sdf_parse_error(
            record,
            DiagnosticKind::Syntax,
            molfile_lines.number(index),
            message,
        ));
    }
    Ok(SdfRecord {
        molfile,
        data_fields,
        number: record,
        location: SourceLocation::at_line(first_line),
    })
}

/// Why [`parse_data_items`] stopped before the end of its lines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::io) enum DataItemsStop {
    /// A nonblank line that is not a field header.
    OutsideField,
    /// A `>` header line without a name in angle brackets.
    UnnamedHeader,
    /// A field whose value reaches the end of the lines, or a `$$$$` line,
    /// without an empty line.
    Unterminated,
}

/// The SDF data items from `start` to the end of `lines`: each a `>` header
/// naming the field in angle brackets, then value lines up to an empty line.
/// Blank lines between items are skipped. When `end_closes_field`, the end
/// of the lines also closes the last field.
///
/// Returns the fields read and, when reading stops early, the line where it
/// stopped and why: the offending line, the end of the lines for an
/// unterminated last field, or the header of a field cut off by `$$$$`.
pub(in crate::io) fn parse_data_items(
    lines: MolfileLines<'_>,
    start: usize,
    end_closes_field: bool,
) -> (Vec<SdfDataField>, Option<(usize, DataItemsStop)>) {
    let mut fields = Vec::new();
    let mut index = start;
    while let Some(line) = lines.text(index) {
        let header = index;
        if line.trim().is_empty() {
            index += 1;
            continue;
        }
        if !line.trim_start().starts_with('>') {
            return (fields, Some((index, DataItemsStop::OutsideField)));
        }
        let Some(name) = sdf_field_name(line) else {
            return (fields, Some((index, DataItemsStop::UnnamedHeader)));
        };
        index += 1;
        let mut values = Vec::new();
        let mut terminated = end_closes_field;
        while let Some(value) = lines.text(index) {
            if value.trim_ascii() == "$$$$" {
                return (fields, Some((header, DataItemsStop::Unterminated)));
            }
            index += 1;
            if value.is_empty() {
                terminated = true;
                break;
            }
            values.push(value);
        }
        if !terminated {
            return (fields, Some((lines.len() - 1, DataItemsStop::Unterminated)));
        }
        fields.push(SdfDataField {
            name,
            value: values.join("\n"),
            location: Some(lines.location(header)),
        });
    }
    (fields, None)
}

fn sdf_field_name(line: &str) -> Option<String> {
    let start = line.find('<')? + 1;
    let end = line[start..].find('>')? + start;
    let name = line[start..end].trim();
    (!name.is_empty()).then(|| name.to_owned())
}
