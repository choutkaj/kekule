//! The frame grammar of XYZ text, which the document parser of `kekule::xyz`
//! and the trajectory readers of `traj::io::xyz` both read with it.
//!
//! A frame is an atom-count line holding a positive whole number, a comment
//! line, and that many atom lines (see [`super::atom_line`]). Blank lines
//! may follow the last frame and nothing else may follow them. Each reader
//! supplies its lines, with its own limits and I/O errors, and a sink that
//! keeps what it needs of a frame and turns a [`FrameError`] into its own
//! error.

use super::atom_line::{parse_atom_line, AtomLine, AtomLineError};

/// What a line is read as, so a source can apply a limit per role.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LineRole {
    /// The atom-count line, or a blank line where one would start.
    Count,
    /// The comment line.
    Comment,
    /// An atom line.
    Atom,
    /// A line after a blank line where a frame would start.
    Tail,
}

/// The lines of an XYZ input, without their terminators.
pub(crate) trait FrameLines {
    /// The error of the source, which the sink's errors share.
    type Error;

    /// The next line, read as `role`, or `None` at the end of the input.
    fn next_line(&mut self, role: LineRole) -> Result<Option<&str>, Self::Error>;
}

/// Where a line lies in its frame: 0 for the atom-count line, 1 for the
/// comment line, and 2 onwards for the atom lines. Lines after a blank line
/// count on from it.
pub(crate) type FrameLine = usize;

/// Why lines are not an XYZ frame.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum FrameError {
    /// The atom-count line does not hold one whole number.
    CountLine,
    /// The atom-count line holds zero.
    ZeroAtoms,
    /// The input ends before the comment line.
    NoComment,
    /// The input ends after `read` of the `declared` atom lines.
    EndsBeforeAtom { declared: usize, read: usize },
    /// Atom line `atom`, counted from 0, at `line`, is no atom line.
    AtomLine {
        line: FrameLine,
        atom: usize,
        error: AtomLineFault,
    },
    /// A line at `line` after a blank line where a frame would start is not
    /// blank.
    ContentAfterBlank { line: FrameLine },
}

/// Why a line is no atom line, owning the value it names.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum AtomLineFault {
    /// The line lacks an element or one of three coordinates.
    MissingField,
    /// The coordinate is not a number.
    NotNumber(String),
    /// The coordinate is a number that is not finite.
    NotFinite(String),
}

impl From<AtomLineError<'_>> for AtomLineFault {
    fn from(error: AtomLineError<'_>) -> Self {
        match error {
            AtomLineError::MissingField => Self::MissingField,
            AtomLineError::NotNumber(value) => Self::NotNumber(value.to_owned()),
            AtomLineError::NotFinite(value) => Self::NotFinite(value.to_owned()),
        }
    }
}

/// What a reader keeps of a frame, and how it fails.
pub(crate) trait FrameSink {
    /// The error of the reader.
    type Error;

    /// The reader's error for lines that are not a frame.
    fn reject(&mut self, error: FrameError) -> Self::Error;

    /// The frame declares `count` atoms, a positive number.
    fn count(&mut self, count: usize) -> Result<(), Self::Error>;

    /// The frame's comment line.
    fn comment(&mut self, comment: &str) -> Result<(), Self::Error>;

    /// Atom line `atom`, counted from 0, at `line` of the frame.
    fn atom(
        &mut self,
        line: FrameLine,
        atom: usize,
        parsed: AtomLine<'_>,
    ) -> Result<(), Self::Error>;
}

/// Reads the next frame of `lines` into `sink`; `false` when the input ends,
/// or holds only blank lines, where a frame would start.
pub(crate) fn read_frame<L, S>(lines: &mut L, sink: &mut S) -> Result<bool, L::Error>
where
    L: FrameLines,
    S: FrameSink<Error = L::Error>,
{
    let Some(count) = lines.next_line(LineRole::Count)? else {
        return Ok(false);
    };
    if count.trim().is_empty() {
        read_tail(lines, sink, 1)?;
        return Ok(false);
    }
    let count = count.trim().parse::<usize>();
    let count = count.map_err(|_| sink.reject(FrameError::CountLine))?;
    if count == 0 {
        return Err(sink.reject(FrameError::ZeroAtoms));
    }
    sink.count(count)?;
    let Some(comment) = lines.next_line(LineRole::Comment)? else {
        return Err(sink.reject(FrameError::NoComment));
    };
    sink.comment(comment)?;
    for atom in 0..count {
        let line = atom + 2;
        let Some(text) = lines.next_line(LineRole::Atom)? else {
            return Err(sink.reject(FrameError::EndsBeforeAtom {
                declared: count,
                read: atom,
            }));
        };
        match parse_atom_line(text) {
            Ok(parsed) => sink.atom(line, atom, parsed)?,
            Err(error) => {
                let error = error.into();
                return Err(sink.reject(FrameError::AtomLine { line, atom, error }));
            }
        }
    }
    Ok(true)
}

/// Reads the lines after a blank line where a frame would start, which must
/// all be blank too; the first of them is `line` of the frame.
pub(crate) fn read_tail<L, S>(lines: &mut L, sink: &mut S, line: FrameLine) -> Result<(), L::Error>
where
    L: FrameLines,
    S: FrameSink<Error = L::Error>,
{
    let mut line = line;
    while let Some(text) = lines.next_line(LineRole::Tail)? {
        if !text.trim().is_empty() {
            return Err(sink.reject(FrameError::ContentAfterBlank { line }));
        }
        line += 1;
    }
    Ok(())
}
