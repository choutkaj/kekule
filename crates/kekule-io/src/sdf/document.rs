//! SDF reading: record framing, data fields, and the streaming record
//! reader.

use std::io::{BufReader, Read};

use crate::molfile::document::{
    parse_molfile_lines, MolfileDocument, MolfileLines, MolfileReadOptions,
};
use crate::molfile::MolfileRead;
use kekule_core::diagnostics::{
    read_line, DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};

/// Options of [`read`](crate::sdf::read) and
/// [`records`](crate::sdf::records): record limits and whether reading is
/// lenient.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SdfReadOptions {
    /// Maximum number of nonempty records.
    pub max_records: usize,
    /// Maximum normalized byte length of one record, excluding its delimiter.
    pub max_record_bytes: usize,
    /// Whether reading is lenient; `false` by default. A lenient read
    /// accepts a nonempty final record without its terminating `$$$$` line,
    /// and omits Molfile content Kekule does not read, listing it in
    /// [`MolfileRead::omitted`], rather than failing.
    pub lenient: bool,
}

impl SdfReadOptions {
    /// The [`Default`] bound of [`Self::max_records`].
    pub const DEFAULT_MAX_RECORDS: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_record_bytes`].
    pub const DEFAULT_MAX_RECORD_BYTES: usize = 64 * 1024 * 1024;
}

impl Default for SdfReadOptions {
    fn default() -> Self {
        Self {
            max_records: Self::DEFAULT_MAX_RECORDS,
            max_record_bytes: Self::DEFAULT_MAX_RECORD_BYTES,
            lenient: false,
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

/// One parsed SDF record, before chemistry.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SdfRecord {
    pub(crate) molfile: MolfileDocument,
    pub(crate) data_fields: Vec<SdfDataField>,
    number: usize,
    location: SourceLocation,
}

impl SdfRecord {
    /// Reads the record into one structure, independently of its siblings:
    /// unsupported content fails unless `lenient`, which omits and lists it.
    fn read(self, lenient: bool) -> Result<SdfRead, FormatError> {
        let molfile = self
            .molfile
            .read(lenient)
            .map_err(|error| error.in_format(Format::Sdf).in_record(self.number))?;
        Ok(SdfRead {
            record: self.number,
            location: self.location,
            molfile,
            data_fields: self.data_fields,
        })
    }
}

/// One SDF record read as one structure, with its data fields. The
/// topology's molecules are the record's connected components.
#[derive(Debug, Clone, PartialEq)]
pub struct SdfRead {
    /// The 1-based number of the record among nonempty records.
    pub record: usize,
    /// The first line of the record.
    pub location: SourceLocation,
    /// The record's Molfile: its structure, title, source lines, and
    /// issues, located in the SDF input.
    pub molfile: MolfileRead,
    /// Data fields in source order; duplicate names are kept.
    pub data_fields: Vec<SdfDataField>,
}

impl SdfRead {
    /// The value of the first data field named `name`, or `None` when the
    /// record has none. Names compare exactly.
    ///
    /// ```
    /// let text = "aspirin\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n> <ID>\nCHEMBL25\n\n$$$$\n";
    /// let mut record = kekule::sdf::read_record(text)?;
    /// assert_eq!(record.field("ID"), Some("CHEMBL25"));
    /// record.set_field("logP", "1.19");
    /// record.set_field("ID", "CHEMBL25-1");
    /// assert_eq!(record.field("ID"), Some("CHEMBL25-1"));
    /// assert_eq!(record.data_fields.len(), 2);
    /// # Ok::<(), kekule::diagnostics::FormatError>(())
    /// ```
    pub fn field(&self, name: &str) -> Option<&str> {
        self.data_fields
            .iter()
            .find(|field| field.name == name)
            .map(SdfDataField::value)
    }

    /// Sets the value of the data field named `name`: replaces the first
    /// field of that name, dropping any later duplicates, or appends a new
    /// field. Writing checks that the name and value fit SDF.
    pub fn set_field(&mut self, name: impl Into<String>, value: impl Into<String>) {
        let (name, value) = (name.into(), value.into());
        match self.data_fields.iter().position(|field| field.name == name) {
            Some(first) => {
                let mut index = 0;
                self.data_fields.retain(|field| {
                    let keep = index <= first || field.name != name;
                    index += 1;
                    keep
                });
                self.data_fields[first] = SdfDataField::new(name, value);
            }
            None => self.data_fields.push(SdfDataField::new(name, value)),
        }
    }

    /// Removes every data field named `name`, returning the first one's
    /// value.
    pub fn remove_field(&mut self, name: &str) -> Option<String> {
        let first = self
            .data_fields
            .iter()
            .position(|field| field.name == name)?;
        let removed = self.data_fields.remove(first);
        self.data_fields.retain(|field| field.name != name);
        Some(removed.value)
    }
}

/// Reads the one record of `input`.
pub(crate) fn read_sdf(input: &str, options: SdfReadOptions) -> Result<SdfRead, FormatError> {
    let mut records = SdfRecords::new(input.as_bytes(), options);
    let first = match records.next_raw() {
        Some(record) => record?,
        None => {
            return Err(sdf_parse_error(
                1,
                DiagnosticKind::Syntax,
                1,
                "The input has no records.",
            ))
        }
    };
    if let Some(second) = records.next_raw() {
        let line = match second {
            Ok(record) => record.first_line,
            Err(error) => error.location().map_or(1, |location| location.line()),
        };
        return Err(sdf_parse_error(
            2,
            DiagnosticKind::Syntax,
            line,
            "The input has more than one record.",
        ));
    }
    first.parse()?.read(options.lenient)
}

/// The text of one record, split at its `$$$$` line and not yet parsed.
struct RawRecord {
    number: usize,
    text: String,
    lines: Vec<std::ops::Range<usize>>,
    first_line: usize,
    ended_by_delimiter: bool,
}

impl RawRecord {
    fn parse(&self) -> Result<SdfRecord, FormatError> {
        parse_sdf_record(
            self.number,
            &self.text,
            &self.lines,
            self.first_line,
            self.ended_by_delimiter,
        )
    }
}

/// Streams SDF records one at a time, each read as
/// [`read`](crate::sdf::read) reads a record.
///
/// Records are split at `$$$$` lines without reading their content, so a
/// malformed, oversized, or non-UTF-8 record, or one that does not read,
/// yields one error and reading resumes at the next record. Memory is
/// bounded by one record. A failure to read the input, or exceeding the
/// record-count limit, ends the stream.
#[derive(Debug)]
pub struct SdfRecords<R> {
    reader: BufReader<R>,
    options: SdfReadOptions,
    line: Vec<u8>,
    lines_read: usize,
    records: usize,
    done: bool,
}

impl<R: Read> SdfRecords<R> {
    pub(crate) fn new(reader: R, options: SdfReadOptions) -> Self {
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
    type Item = Result<SdfRead, FormatError>;

    fn next(&mut self) -> Option<Self::Item> {
        let lenient = self.options.lenient;
        self.next_raw()
            .map(|record| record.and_then(|record| record.parse()?.read(lenient)))
    }
}

impl<R: Read> std::iter::FusedIterator for SdfRecords<R> {}

impl<R: Read> SdfRecords<R> {
    /// The next record's text, or the failure of one record.
    fn next_raw(&mut self) -> Option<Result<RawRecord, FormatError>> {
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
                        (Ok(number), None) if self.options.lenient => Ok(RawRecord {
                            number,
                            text,
                            lines,
                            first_line,
                            ended_by_delimiter: false,
                        }),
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
                    (Ok(number), None) => Ok(RawRecord {
                        number,
                        text,
                        lines,
                        first_line,
                        ended_by_delimiter: true,
                    }),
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
    let (molfile, end) = parse_molfile_lines(molfile_lines, MolfileReadOptions::default())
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
pub(crate) enum DataItemsStop {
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
pub(crate) fn parse_data_items(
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
