//! The text of a frame table: writing and parsing the header and the rows.
//!
//! `docs/frame-table.md` specifies the layout.

use std::fmt::Write as _;

use crate::properties::{Period, PropertyColumn, PropertyKey, PropertyValue};
use crate::structure::{Sampling, ThermodynamicState};
use crate::units::{
    named_unit, Quantity, Unit, CANONICAL_PRESSURE_UNIT, CANONICAL_TEMPERATURE_UNIT,
};

use super::error::{FrameTableError, FrameTableErrorKind, Reason};
use super::header::{
    unit_symbol, ColumnSpec, ColumnType, FrameTableHeader, FRAME_TABLE_VERSION, STEP,
};

/// The first field of a frame table's first line.
const MAGIC: &str = "#kekule-frames";

/// The text of a missing text cell.
const MISSING_TEXT: &str = "\\N";

/// The text of `header`: its records and the line naming the columns.
pub(super) fn header_text(header: &FrameTableHeader) -> String {
    let mut text = format!("{MAGIC}\t{FRAME_TABLE_VERSION}\n#column\t{STEP}\tint\n");
    for column in header.columns() {
        let _ = write!(text, "#column\t{}\t", column.key());
        match column.kind() {
            ColumnType::Bool => text.push_str("bool"),
            ColumnType::Int => text.push_str("int"),
            ColumnType::Real(unit) => {
                let symbol = unit_symbol(unit).expect("a header's real columns have named units");
                let _ = write!(text, "real\t{symbol}");
            }
            ColumnType::Text => text.push_str("text"),
        }
        text.push('\n');
    }
    for column in header.columns() {
        if let Some(period) = column.period() {
            let _ = write!(text, "#periodic\t{}\t", column.key());
            real(&mut text, *period.min().value());
            text.push('\t');
            real(&mut text, *period.max().value());
            text.push('\n');
        }
    }
    if let Some(time) = header.time() {
        let _ = writeln!(text, "#time\t{time}");
    }
    if let Some(sampling) = header.sampling() {
        let state = sampling.state();
        text.push_str("#state\ttemperature\t");
        real(&mut text, *state.temperature().value());
        text.push_str("\tK\n");
        if let Some(pressure) = state.pressure() {
            text.push_str("#state\tpressure\t");
            real(&mut text, *pressure.value());
            text.push_str("\tbar\n");
        }
        let _ = writeln!(text, "#sampling\tfrom_step\t{}", sampling.from_step());
        if let Some(column) = sampling.potential_energy() {
            let _ = writeln!(text, "#sampling\tpotential_energy\t{column}");
        }
        if let Some(method) = sampling.method() {
            text.push_str("#sampling\tmethod\t");
            escape(&mut text, method);
            text.push('\n');
        }
        for column in sampling.bias() {
            let _ = writeln!(text, "#bias\t{column}");
        }
    }
    text.push_str(STEP);
    for column in header.columns() {
        let _ = write!(text, "\t{}", column.key());
    }
    text.push('\n');
    text
}

/// Appends the line of one row to `line`.
pub(super) fn row_text(
    line: &mut String,
    step: u64,
    columns: &[ColumnSpec],
    cells: &[Option<PropertyValue>],
) {
    let _ = write!(line, "{step}");
    for (column, cell) in columns.iter().zip(cells) {
        line.push('\t');
        match cell {
            None if column.kind() == ColumnType::Text => line.push_str(MISSING_TEXT),
            None => {}
            Some(PropertyValue::Bool(value)) => {
                line.push_str(if *value { "true" } else { "false" })
            }
            Some(PropertyValue::Int(value)) => {
                let _ = write!(line, "{value}");
            }
            Some(PropertyValue::Real { value, .. }) => real(line, *value),
            Some(PropertyValue::String(value)) => escape(line, value),
        }
    }
    line.push('\n');
}

/// Writes `value` in Rust's shortest round-trip form: plain for zero and
/// magnitudes from 1e-4 to 1e16, in scientific notation otherwise.
fn real(text: &mut String, value: f64) {
    let magnitude = value.abs();
    if value == 0.0 || (1e-4..1e16).contains(&magnitude) {
        let _ = write!(text, "{value}");
    } else {
        let _ = write!(text, "{value:e}");
    }
}

/// Writes `value` with tabs, line breaks, and backslashes escaped.
fn escape(text: &mut String, value: &str) {
    for character in value.chars() {
        match character {
            '\t' => text.push_str("\\t"),
            '\n' => text.push_str("\\n"),
            '\r' => text.push_str("\\r"),
            '\\' => text.push_str("\\\\"),
            other => text.push(other),
        }
    }
}

/// The text an escaped field holds, or `None` for an unknown escape.
fn unescape(field: &str) -> Option<String> {
    let mut text = String::with_capacity(field.len());
    let mut characters = field.chars();
    while let Some(character) = characters.next() {
        if character != '\\' {
            text.push(character);
            continue;
        }
        text.push(match characters.next()? {
            't' => '\t',
            'n' => '\n',
            'r' => '\r',
            '\\' => '\\',
            _ => return None,
        });
    }
    Some(text)
}

/// A real number of the cell grammar: finite.
fn parse_real(field: &str) -> Option<f64> {
    field.parse::<f64>().ok().filter(|value| value.is_finite())
}

/// The header of a frame table and where it ends.
#[derive(Debug)]
pub(super) struct ParsedHeader {
    pub(super) header: FrameTableHeader,
    /// The byte offset after the line naming the columns.
    pub(super) end: usize,
    /// The number of lines it spans.
    pub(super) lines: usize,
    /// Whether the header holds records, fields, or column types this
    /// version does not know, which the parse skipped.
    pub(super) skipped: bool,
    /// For each cell after a row's step, whether it is a column of
    /// `header`; the others are of a type this version does not know.
    pub(super) kept: Vec<bool>,
}

/// The fields a header's records state, before they are checked together.
#[derive(Default)]
struct Records {
    columns: Vec<ColumnSpec>,
    /// The names of every column, the step's first, and whether each is
    /// of a type this version knows.
    names: Vec<(String, bool)>,
    /// The key, bounds, and line of each `#periodic` record.
    periods: Vec<(PropertyKey, f64, f64, usize)>,
    time: Option<PropertyKey>,
    temperature: Option<f64>,
    pressure: Option<f64>,
    from_step: Option<u64>,
    potential_energy: Option<PropertyKey>,
    method: Option<String>,
    bias: Vec<PropertyKey>,
    sampled: bool,
    /// Whether an unknown record, a known record's unknown trailing
    /// fields, or a column of an unknown type were skipped.
    skipped: bool,
}

/// Parses the header at the start of `bytes`.
///
/// # Errors
///
/// `Pending` when the line naming the columns is not complete,
/// `Unsupported` for another version, and `Corrupt` for a complete line
/// that is not valid. Unknown records, the unknown trailing fields of
/// known records, and columns of unknown types are skipped.
pub(super) fn parse_header(bytes: &[u8]) -> Result<ParsedHeader, FrameTableError> {
    let pending = || FrameTableError::new(FrameTableErrorKind::Pending, Reason::Pending);
    let mut offset = 0;
    let mut number = 0;
    let mut records = Records::default();
    loop {
        let Some(length) = bytes[offset..].iter().position(|&byte| byte == b'\n') else {
            // A first line that cannot become the magic and its tab is no
            // frame table; trailing NUL bytes are blocks lost at power loss.
            if number == 0 {
                let end = bytes
                    .iter()
                    .rposition(|&byte| byte != 0)
                    .map_or(0, |last| last + 1);
                let start = &bytes[..end];
                let lead = format!("{MAGIC}\t");
                if !(lead.as_bytes().starts_with(start) || start.starts_with(lead.as_bytes())) {
                    return Err(FrameTableError::corrupt(1, Reason::NotFrameTable));
                }
            }
            return Err(pending());
        };
        let line = std::str::from_utf8(&bytes[offset..offset + length])
            .map_err(|_| FrameTableError::corrupt(number + 1, Reason::Encoding))?;
        let line = line.strip_suffix('\r').unwrap_or(line);
        offset += length + 1;
        number += 1;
        if number == 1 {
            records.skipped |= check_magic(line)?;
            continue;
        }
        if line.starts_with("##") {
            continue;
        }
        if line.starts_with('#') {
            records.record(line, number)?;
            continue;
        }
        let header = records.header(number)?;
        let expected = records.names.iter().map(|(name, _)| name.as_str());
        if !expected.eq(line.split('\t')) {
            return Err(FrameTableError::corrupt(number, Reason::Names));
        }
        return Ok(ParsedHeader {
            header,
            end: offset,
            lines: number,
            skipped: records.skipped,
            kept: records.names[1..].iter().map(|&(_, kept)| kept).collect(),
        });
    }
}

/// Checks the first line and returns whether it has fields after the
/// version, which are skipped.
fn check_magic(line: &str) -> Result<bool, FrameTableError> {
    let mut fields = line.split('\t');
    if fields.next() != Some(MAGIC) {
        return Err(FrameTableError::corrupt(1, Reason::NotFrameTable));
    }
    match fields.next() {
        Some(version) if version == FRAME_TABLE_VERSION.to_string() => Ok(fields.next().is_some()),
        Some(version) => Err(FrameTableError::new(
            FrameTableErrorKind::Unsupported,
            Reason::Version(version.to_owned()),
        )),
        None => Err(FrameTableError::corrupt(1, Reason::NotFrameTable)),
    }
}

impl Records {
    /// Takes one header record, line `number`. An unknown record, and the
    /// fields after those a known record defines, are skipped.
    fn record(&mut self, line: &str, number: usize) -> Result<(), FrameTableError> {
        let fields = line.split('\t').collect::<Vec<_>>();
        let invalid = || FrameTableError::corrupt(number, Reason::Record);
        let repeated = || FrameTableError::corrupt(number, Reason::RepeatedRecord);
        let key = |text: &str| PropertyKey::new(text).map_err(|_| invalid());
        // The fields after those of a known record; `None` for an unknown one.
        let rest: Option<&[&str]> = match fields.as_slice() {
            // A column of a type or unit a newer writer added: its cells
            // are skipped.
            ["#column", name, kind, more @ ..] if !known_column(kind, more) => {
                let name = key(name)?;
                if self.names.is_empty() {
                    return Err(invalid());
                }
                if self.names.iter().any(|(other, _)| other == name.as_str()) {
                    return Err(repeated());
                }
                self.names.push((name.as_str().to_owned(), false));
                None
            }
            // A state in a unit a newer writer added.
            ["#state", "temperature" | "pressure", _, unit, ..] if named_unit(unit).is_none() => {
                None
            }
            ["#column", name, "real", symbol, rest @ ..] => {
                let unit = named_unit(symbol).ok_or_else(invalid)?;
                self.column(key(name)?, ColumnType::Real(unit), number)?;
                Some(rest)
            }
            ["#column", name, kind @ ("bool" | "int" | "text"), rest @ ..] => {
                let kind = match *kind {
                    "bool" => ColumnType::Bool,
                    "int" => ColumnType::Int,
                    _ => ColumnType::Text,
                };
                self.column(key(name)?, kind, number)?;
                Some(rest)
            }
            ["#periodic", name, min, max, rest @ ..] => {
                let name = key(name)?;
                let (Some(min), Some(max)) = (parse_real(min), parse_real(max)) else {
                    return Err(invalid());
                };
                if self.periods.iter().any(|(other, ..)| *other == name) {
                    return Err(repeated());
                }
                self.periods.push((name, min, max, number));
                Some(rest)
            }
            ["#time", name, rest @ ..] => {
                if self.time.replace(key(name)?).is_some() {
                    return Err(repeated());
                }
                Some(rest)
            }
            ["#state", "temperature", value, unit, rest @ ..] => {
                let value =
                    state_value(value, unit, CANONICAL_TEMPERATURE_UNIT).ok_or_else(invalid)?;
                self.sampled = true;
                if self.temperature.replace(value).is_some() {
                    return Err(repeated());
                }
                Some(rest)
            }
            ["#state", "pressure", value, unit, rest @ ..] => {
                let value =
                    state_value(value, unit, CANONICAL_PRESSURE_UNIT).ok_or_else(invalid)?;
                self.sampled = true;
                if self.pressure.replace(value).is_some() {
                    return Err(repeated());
                }
                Some(rest)
            }
            ["#sampling", "from_step", value, rest @ ..] => {
                let value = value.parse().map_err(|_| invalid())?;
                self.sampled = true;
                if self.from_step.replace(value).is_some() {
                    return Err(repeated());
                }
                Some(rest)
            }
            ["#sampling", "potential_energy", name, rest @ ..] => {
                self.sampled = true;
                if self.potential_energy.replace(key(name)?).is_some() {
                    return Err(repeated());
                }
                Some(rest)
            }
            ["#sampling", "method", value, rest @ ..] => {
                let value = unescape(value).ok_or_else(invalid)?;
                self.sampled = true;
                if self.method.replace(value).is_some() {
                    return Err(repeated());
                }
                Some(rest)
            }
            ["#bias", name, rest @ ..] => {
                self.sampled = true;
                self.bias.push(key(name)?);
                Some(rest)
            }
            ["#column" | "#periodic" | "#time" | "#bias", ..]
            | ["#state", "temperature" | "pressure", ..]
            | ["#sampling", "from_step" | "potential_energy" | "method", ..] => {
                return Err(invalid())
            }
            // A record a newer writer added.
            _ => None,
        };
        self.skipped |= rest.is_none_or(|rest| !rest.is_empty());
        Ok(())
    }

    /// Takes the column of a `#column` record, line `number`.
    fn column(
        &mut self,
        key: PropertyKey,
        kind: ColumnType,
        number: usize,
    ) -> Result<(), FrameTableError> {
        // The first column record is the step column's.
        if self.columns.is_empty() && (key.as_str() != STEP || kind != ColumnType::Int) {
            return Err(FrameTableError::corrupt(number, Reason::Record));
        }
        // A known column may not take a skipped one's name; names repeated
        // among known columns fail as the header's.
        if self
            .names
            .iter()
            .any(|(other, known)| !known && other == key.as_str())
        {
            return Err(FrameTableError::corrupt(number, Reason::RepeatedRecord));
        }
        self.names.push((key.as_str().to_owned(), true));
        self.columns.push(ColumnSpec::new(key, kind));
        Ok(())
    }

    /// The header the records state; the names line is line `number`.
    fn header(&mut self, number: usize) -> Result<FrameTableHeader, FrameTableError> {
        let header_error = |error: FrameTableError| {
            FrameTableError::corrupt(number, Reason::Header).with_source(error)
        };
        if self.columns.is_empty() {
            return Err(FrameTableError::corrupt(number, Reason::Names));
        }
        self.periods()?;
        let columns = self.columns.split_off(1);
        let mut header = FrameTableHeader::new(columns).map_err(header_error)?;
        if let Some(time) = self.time.take() {
            header = header.with_time(time).map_err(header_error)?;
        }
        if self.sampled {
            let sampling = self.sampling().map_err(|error| {
                FrameTableError::corrupt(number, Reason::Header).with_source(error)
            })?;
            let Some(sampling) = sampling else {
                return Err(FrameTableError::corrupt(number, Reason::Header));
            };
            header = header.with_sampling(sampling).map_err(header_error)?;
        }
        Ok(header)
    }

    /// Gives each column its `#periodic` record's period. A record of a
    /// skipped column is skipped too.
    fn periods(&mut self) -> Result<(), FrameTableError> {
        for (key, min, max, line) in std::mem::take(&mut self.periods) {
            let corrupt = || FrameTableError::corrupt(line, Reason::Record);
            if self
                .names
                .iter()
                .any(|(name, known)| !known && name == key.as_str())
            {
                continue;
            }
            let Some(column) = self.columns.iter_mut().find(|column| column.key() == &key) else {
                return Err(corrupt().with_source(FrameTableError::invalid(Reason::NoColumn(key))));
            };
            let ColumnType::Real(unit) = column.kind() else {
                return Err(
                    corrupt().with_source(FrameTableError::invalid(Reason::PeriodType(key)))
                );
            };
            let period = Period::new(Quantity::new(min, unit), Quantity::new(max, unit))
                .map_err(|error| corrupt().with_source(error))?;
            *column = column.clone().with_period(period);
        }
        Ok(())
    }

    /// The sampling record, or `None` when a required record is absent.
    fn sampling(&mut self) -> Result<Option<Sampling>, crate::structure::StructureSetError> {
        let (Some(temperature), Some(from_step)) = (self.temperature, self.from_step) else {
            return Ok(None);
        };
        let temperature = Quantity::new(temperature, CANONICAL_TEMPERATURE_UNIT);
        let state = match self.pressure {
            None => ThermodynamicState::canonical(temperature)?,
            Some(pressure) => ThermodynamicState::isothermal_isobaric(
                temperature,
                Quantity::new(pressure, CANONICAL_PRESSURE_UNIT),
            )?,
        };
        let mut sampling = Sampling::new(state).with_from_step(from_step);
        if let Some(method) = self.method.take() {
            sampling = sampling.with_method(method);
        }
        if let Some(column) = self.potential_energy.take() {
            sampling = sampling.with_potential_energy(column)?;
        }
        sampling.with_bias(std::mem::take(&mut self.bias)).map(Some)
    }
}

/// Whether a `#column` record of `kind`, followed by the fields `more`,
/// names a column type and unit this version knows. A `real` column
/// without a unit is not valid, so it counts as known.
fn known_column(kind: &str, more: &[&str]) -> bool {
    match kind {
        "bool" | "int" | "text" => true,
        "real" => more
            .first()
            .is_none_or(|symbol| named_unit(symbol).is_some()),
        _ => false,
    }
}

/// A state value in `unit`'s named unit, converted to `canonical`.
fn state_value(value: &str, unit: &str, canonical: Unit) -> Option<f64> {
    let unit = named_unit(unit).filter(|unit| unit.is_compatible(canonical))?;
    Quantity::new(parse_real(value)?, unit)
        .value_in(canonical)
        .ok()
}

/// The rows of a frame table: a step and a column of cells per header
/// column.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Rows {
    pub(super) steps: Vec<u64>,
    pub(super) columns: Vec<PropertyColumn>,
}

impl Rows {
    pub(super) fn new(header: &FrameTableHeader) -> Self {
        let columns = header
            .columns()
            .iter()
            .map(|column| match column.kind() {
                ColumnType::Bool => PropertyColumn::Bool(Vec::new()),
                ColumnType::Int => PropertyColumn::Int(Vec::new()),
                ColumnType::Real(unit) => PropertyColumn::Real {
                    unit,
                    values: Vec::new(),
                },
                ColumnType::Text => PropertyColumn::String(Vec::new()),
            })
            .collect();
        Self {
            steps: Vec::new(),
            columns,
        }
    }

    /// The cells of a row's fields after the step that are header columns'.
    fn cells<'a>(kept: &'a [bool], fields: &'a [&'a str]) -> impl Iterator<Item = &'a str> {
        fields[1..]
            .iter()
            .zip(kept)
            .filter_map(|(field, &kept)| kept.then_some(*field))
    }

    /// Parses the complete lines of `bytes`, which start at line `first`,
    /// and appends their rows; on error nothing is appended. `kept` tells
    /// for each cell after the step whether it is a column of `header`
    /// ([`ParsedHeader::kept`]).
    pub(super) fn extend(
        &mut self,
        header: &FrameTableHeader,
        kept: &[bool],
        bytes: &[u8],
        first: usize,
    ) -> Result<usize, FrameTableError> {
        let mut staged = Self::new(header);
        let mut last = self.steps.last().copied();
        for (offset, line) in bytes.split_inclusive(|&byte| byte == b'\n').enumerate() {
            let number = first + offset;
            let line = line
                .strip_suffix(b"\n")
                .expect("only complete lines are parsed");
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            let line = std::str::from_utf8(line)
                .map_err(|_| FrameTableError::corrupt(number, Reason::Encoding))?;
            let step = staged.push(header, kept, line, number)?;
            if last.is_some_and(|last| step <= last) {
                return Err(FrameTableError::corrupt(number, Reason::RowOrder));
            }
            last = Some(step);
        }
        let rows = staged.steps.len();
        self.steps.append(&mut staged.steps);
        for (column, staged) in self.columns.iter_mut().zip(staged.columns) {
            match (column, staged) {
                (PropertyColumn::Bool(values), PropertyColumn::Bool(mut more)) => {
                    values.append(&mut more);
                }
                (PropertyColumn::Int(values), PropertyColumn::Int(mut more)) => {
                    values.append(&mut more);
                }
                (
                    PropertyColumn::Real { values, .. },
                    PropertyColumn::Real {
                        values: mut more, ..
                    },
                ) => values.append(&mut more),
                (PropertyColumn::String(values), PropertyColumn::String(mut more)) => {
                    values.append(&mut more);
                }
                _ => unreachable!("staged rows have the columns' types"),
            }
        }
        Ok(rows)
    }

    /// Parses one row and appends it, returning its step.
    fn push(
        &mut self,
        header: &FrameTableHeader,
        kept: &[bool],
        line: &str,
        number: usize,
    ) -> Result<u64, FrameTableError> {
        let fields = line.split('\t').collect::<Vec<_>>();
        let expected = kept.len() + 1;
        if fields.len() != expected {
            return Err(FrameTableError::corrupt(
                number,
                Reason::CellCount {
                    found: fields.len(),
                    expected,
                },
            ));
        }
        let step = fields[0]
            .parse::<u64>()
            .map_err(|_| FrameTableError::corrupt(number, Reason::Step))?;
        // Check every cell before appending any.
        for (spec, field) in header.columns().iter().zip(Self::cells(kept, &fields)) {
            let valid = match spec.kind() {
                ColumnType::Bool => matches!(field, "" | "true" | "false"),
                ColumnType::Int => field.is_empty() || field.parse::<i64>().is_ok(),
                ColumnType::Real(_) => field.is_empty() || parse_real(field).is_some(),
                ColumnType::Text => field == MISSING_TEXT || unescape(field).is_some(),
            };
            if !valid {
                return Err(FrameTableError::corrupt(
                    number,
                    Reason::Cell(spec.key().clone()),
                ));
            }
        }
        self.steps.push(step);
        for (column, field) in self.columns.iter_mut().zip(Self::cells(kept, &fields)) {
            match column {
                PropertyColumn::Bool(values) => {
                    values.push((!field.is_empty()).then(|| field == "true"));
                }
                PropertyColumn::Int(values) => values.push(field.parse().ok()),
                PropertyColumn::Real { values, .. } => values.push(parse_real(field)),
                PropertyColumn::String(values) => {
                    values.push((field != MISSING_TEXT).then(|| unescape(field).expect("checked")));
                }
            }
        }
        Ok(step)
    }
}
