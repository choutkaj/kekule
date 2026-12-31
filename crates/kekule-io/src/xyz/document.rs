//! The frames of XYZ text, parsed for [`read`](crate::xyz::read). Parsing
//! types the count, element token, and coordinates, and keeps the comment and
//! further columns verbatim for interpretation. It checks every frame of the
//! input against the grammar and the limits, but keeps only the frame
//! [`read`](crate::xyz::read) selects, so memory is bounded by one frame.

use kekule_core::diagnostics::{
    DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};
use kekule_core::math::Point3;

use super::frame::AtomLine;
use super::frame::{
    read_frame, AtomLineFault, FrameLine, FrameLines, FrameSink, LineRole, XyzFault,
};

/// One atom line of an XYZ frame.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct XyzAtom {
    element: String,
    position: Point3,
    extra: Option<String>,
    line: usize,
}

impl XyzAtom {
    /// The element token as written: a symbol, matched case-insensitively at
    /// interpretation, or an atomic number.
    pub(crate) fn element(&self) -> &str {
        &self.element
    }

    /// The Cartesian coordinates as written, in the file's length unit.
    pub(crate) const fn position(&self) -> Point3 {
        self.position
    }

    /// The columns after the coordinates, verbatim from the first to the
    /// last non-whitespace character, or `None` when the line has exactly
    /// four columns.
    pub(crate) fn extra(&self) -> Option<&str> {
        self.extra.as_deref()
    }

    /// The source location of the atom line.
    pub(crate) const fn location(&self) -> SourceLocation {
        SourceLocation::at_line(self.line)
    }
}

/// One XYZ frame: its comment line and its atom lines in source order.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct XyzFrame {
    comment: String,
    atoms: Vec<XyzAtom>,
    line: usize,
}

impl XyzFrame {
    /// The comment line verbatim, without its line terminator.
    pub(crate) fn comment(&self) -> &str {
        &self.comment
    }

    /// The atom lines in source order.
    pub(crate) fn atoms(&self) -> &[XyzAtom] {
        &self.atoms
    }

    /// The source location of the frame's atom-count line.
    pub(crate) const fn location(&self) -> SourceLocation {
        SourceLocation::at_line(self.line)
    }
}

/// A parsed XYZ input: how many frames it holds, and the one frame kept.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ParsedXyz {
    /// The number of frames in the input.
    pub(crate) frame_count: usize,
    /// The frame at the kept index, or `None` when the input has fewer
    /// frames.
    pub(crate) kept: Option<XyzFrame>,
}

/// The resource limits of parsing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ParseLimits {
    /// Maximum UTF-8 byte length of the input.
    pub(crate) max_input_bytes: usize,
    /// Maximum number of atom lines over all frames.
    pub(crate) max_atom_records: usize,
}

fn xyz_parse_error(kind: DiagnosticKind, line: usize, message: impl Into<String>) -> FormatError {
    FormatError::parse(Format::Xyz, kind, message).at(SourceLocation::at_line(line))
}

/// Parses every frame of `input` under `limits`, keeping the frame at the
/// zero-based index `keep`.
///
/// Blank lines may follow the last frame; any other content after them is a
/// syntax error. Empty input has no frames.
pub(crate) fn parse_xyz_str(
    input: &str,
    limits: ParseLimits,
    keep: usize,
) -> Result<ParsedXyz, FormatError> {
    if input.len() > limits.max_input_bytes {
        return Err(input_limit(1, limits.max_input_bytes, input.len()));
    }
    // Every terminator (`\r\n`, `\r`, `\n`) ends one line; a final terminator
    // does not start another.
    let body = input.strip_suffix('\n').unwrap_or(input);
    let body = body.strip_suffix('\r').unwrap_or(body);
    let lines = (!input.is_empty())
        .then(|| {
            body.split('\n')
                .flat_map(|chunk| chunk.strip_suffix('\r').unwrap_or(chunk).split('\r'))
        })
        .into_iter()
        .flatten();
    let mut lines = TextLines {
        lines,
        number: 0,
        text: std::marker::PhantomData,
    };
    let mut parsed = ParsedXyz {
        frame_count: 0,
        kept: None,
    };
    let mut atom_records = 0usize;
    loop {
        let kept = parsed.frame_count == keep;
        let Some(frame) = next_frame(&mut lines, &limits, &mut atom_records, kept)? else {
            break;
        };
        parsed.frame_count += 1;
        if kept {
            parsed.kept = Some(frame);
        }
    }
    Ok(parsed)
}

/// The lines of an input held whole, numbered from 1.
struct TextLines<'a, I> {
    lines: I,
    /// The number of the last line read, 0 before the first.
    number: usize,
    text: std::marker::PhantomData<&'a str>,
}

impl<'a, I: Iterator<Item = &'a str>> FrameLines for TextLines<'a, I> {
    type Error = FormatError;

    fn next_line(&mut self, _role: LineRole) -> Result<Option<&str>, FormatError> {
        let line = self.lines.next();
        self.number += usize::from(line.is_some());
        Ok(line)
    }
}

fn input_limit(line: usize, max_bytes: usize, observed: usize) -> FormatError {
    let limit = LimitExceeded::new(Resource::InputBytes, max_bytes, observed);
    xyz_parse_error(
        DiagnosticKind::Limit,
        line,
        format!("The input exceeds its {}.", limit.describe()),
    )
    .exceeding(limit)
}

/// The next frame of `lines`, `atom_records` counting the atom lines of the
/// frames before; `None` after the last. A frame that is not `kept` is
/// checked as any other, but its comment and atoms are not kept.
fn next_frame<'a, I: Iterator<Item = &'a str>>(
    lines: &mut TextLines<'a, I>,
    limits: &ParseLimits,
    atom_records: &mut usize,
    kept: bool,
) -> Result<Option<XyzFrame>, FormatError> {
    let mut frame = DocumentFrame {
        first_line: lines.number + 1,
        limits,
        atom_records,
        kept,
        comment: String::new(),
        atoms: Vec::new(),
    };
    if !read_frame(lines, &mut frame)? {
        return Ok(None);
    }
    Ok(Some(XyzFrame {
        comment: frame.comment,
        atoms: frame.atoms,
        line: frame.first_line,
    }))
}

/// A frame being parsed into an [`XyzFrame`].
struct DocumentFrame<'a> {
    /// The line number of the frame's atom-count line.
    first_line: usize,
    limits: &'a ParseLimits,
    atom_records: &'a mut usize,
    /// Whether the frame's comment and atoms are kept.
    kept: bool,
    comment: String,
    atoms: Vec<XyzAtom>,
}

impl FrameSink for DocumentFrame<'_> {
    type Error = FormatError;

    fn reject(&mut self, fault: XyzFault, line: Option<FrameLine>) -> FormatError {
        let kind = match &fault {
            XyzFault::ZeroAtoms
            | XyzFault::AtomLine(AtomLineFault::NotNumber(_) | AtomLineFault::NotFinite(_)) => {
                DiagnosticKind::InvalidValue
            }
            XyzFault::TooManyLines => DiagnosticKind::Limit,
            _ => DiagnosticKind::Syntax,
        };
        let line = line.map_or(self.first_line, |line| self.first_line + line);
        xyz_parse_error(kind, line, fault.to_string())
    }

    fn count(&mut self, count: usize) -> Result<(), FormatError> {
        let total = self.atom_records.saturating_add(count);
        if total > self.limits.max_atom_records {
            let limit = LimitExceeded::new(Resource::Atoms, self.limits.max_atom_records, total);
            return Err(xyz_parse_error(
                DiagnosticKind::Limit,
                self.first_line,
                format!("The input exceeds its {}.", limit.describe()),
            )
            .exceeding(limit));
        }
        *self.atom_records = total;
        if self.kept {
            self.atoms = Vec::with_capacity(count);
        }
        Ok(())
    }

    fn comment(&mut self, comment: &str) -> Result<(), FormatError> {
        if self.kept {
            comment.clone_into(&mut self.comment);
        }
        Ok(())
    }

    fn atom(
        &mut self,
        line: FrameLine,
        _atom: usize,
        parsed: AtomLine<'_>,
    ) -> Result<(), FormatError> {
        if self.kept {
            self.atoms.push(XyzAtom {
                element: parsed.element.to_owned(),
                position: parsed.position,
                extra: parsed.extra.map(str::to_owned),
                line: self.first_line + line,
            });
        }
        Ok(())
    }
}
