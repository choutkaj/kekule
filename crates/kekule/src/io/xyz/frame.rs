//! The frame grammar of XYZ text, which the document parser of `kekule::xyz`
//! and the trajectory readers of `kekule-traj` both read with.
//!
//! A frame is an atom-count line holding a positive whole number, a comment
//! line, and that many atom lines (see [`super::atom_line`]). Blank lines
//! may follow the last frame and nothing else may follow them. Each reader
//! supplies its lines, with its own limits and I/O errors, and a sink that
//! keeps what it needs of a frame and turns a [`FrameError`] into its own
//! error.

use super::atom_line::{parse_atom_line, AtomLine, AtomLineError};
use std::fmt;

/// An XYZ fault, worded once for both readers. Each reader gives the place
/// its own way: the document parser in its error's location, which needs no
/// line in the text, and a trajectory reader by the atom line, counted from
/// 1 within the frame. [`Self::at`] pairs the fault with that line.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum XyzFault {
    /// The atom-count line does not hold one whole number.
    CountLine,
    /// The atom-count line holds zero.
    ZeroAtoms,
    /// The input ends before the comment line.
    NoComment,
    /// The input ends after `read` of the `declared` atom lines.
    EndsBeforeAtom {
        /// The atom count the frame declares.
        declared: usize,
        /// The atom lines it holds.
        read: usize,
    },
    /// An atom line lacks an element or one of three coordinates.
    MissingField,
    /// A coordinate is not a number.
    NotNumber(String),
    /// A coordinate is a number that is not finite.
    NotFinite(String),
    /// A line after a blank line after the last frame is not blank.
    ContentAfterBlank,
    /// A frame has more lines than a line number can count.
    TooManyLines,
    /// An atom line has columns after its coordinates.
    ExtraColumns,
    /// An atom line's first token is neither an element symbol nor an
    /// atomic number.
    UnknownElement(String),
}

impl XyzFault {
    /// The fault on atom line `line`, counted from 1, for a message that
    /// carries no other place; `None` words it for a located message.
    pub fn at(self, line: Option<usize>) -> XyzFaultAt {
        XyzFaultAt { fault: self, line }
    }
}

impl From<AtomLineFault> for XyzFault {
    fn from(fault: AtomLineFault) -> Self {
        match fault {
            AtomLineFault::MissingField => Self::MissingField,
            AtomLineFault::NotNumber(value) => Self::NotNumber(value),
            AtomLineFault::NotFinite(value) => Self::NotFinite(value),
        }
    }
}

impl fmt::Display for XyzFault {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.clone().at(None), formatter)
    }
}

/// An [`XyzFault`] with the atom line it names, if its message gives one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct XyzFaultAt {
    fault: XyzFault,
    line: Option<usize>,
}

impl fmt::Display for XyzFaultAt {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let line = |formatter: &mut fmt::Formatter<'_>| match self.line {
            Some(line) => write!(formatter, "Atom line {line}"),
            None => formatter.write_str("The atom line"),
        };
        match &self.fault {
            XyzFault::CountLine => {
                formatter.write_str("The atom-count line does not hold one whole number.")
            }
            XyzFault::ZeroAtoms => formatter.write_str("The frame has zero atoms."),
            XyzFault::NoComment => formatter.write_str("The frame ends before its comment line."),
            XyzFault::EndsBeforeAtom { declared, read } => write!(
                formatter,
                "The frame declares {} but ends after {read}.",
                crate::diagnostics::counted(*declared, "atom", "atoms")
            ),
            XyzFault::MissingField => {
                line(formatter)?;
                formatter.write_str(" lacks an element or one of three coordinates.")
            }
            XyzFault::NotNumber(value) => {
                line(formatter)?;
                write!(
                    formatter,
                    " has the coordinate {value:?}. It is not a number."
                )
            }
            XyzFault::NotFinite(value) => {
                line(formatter)?;
                write!(
                    formatter,
                    " has the coordinate {value:?}. It is not finite."
                )
            }
            XyzFault::ContentAfterBlank => {
                formatter.write_str("Content follows a blank line after the last frame.")
            }
            XyzFault::TooManyLines => {
                formatter.write_str("The frame has more lines than can be counted.")
            }
            XyzFault::ExtraColumns => {
                line(formatter)?;
                formatter.write_str(" has columns after its coordinates.")
            }
            XyzFault::UnknownElement(token) => {
                line(formatter)?;
                write!(
                    formatter,
                    " names {token:?}. It is neither an element symbol nor an atomic number."
                )
            }
        }
    }
}

/// What a line is read as, so a source can apply a limit per role. The
/// grammar fixes the roles, so the enum is exhaustive.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LineRole {
    /// The atom-count line, or a blank line where one would start.
    Count,
    /// The comment line.
    Comment,
    /// An atom line.
    Atom,
    /// A line after a blank line where a frame would start.
    Tail,
}

/// The lines of an XYZ input, without their terminators, as a reader
/// supplies them to [`read_frame`].
///
/// An implementor returns each line once, in input order, without its line
/// terminator, and `None` once the input ends; it may refuse a line, for
/// example one over a length limit for its `role`, with its own error.
pub trait FrameLines {
    /// The error of the source, which the sink's errors share.
    type Error;

    /// The next line, read as `role`, or `None` at the end of the input.
    fn next_line(&mut self, role: LineRole) -> Result<Option<&str>, Self::Error>;
}

/// Where a line lies in its frame: 0 for the atom-count line, 1 for the
/// comment line, and 2 onwards for the atom lines. Lines after a blank line
/// count on from it.
pub type FrameLine = usize;

/// Why lines are not an XYZ frame. A reader that keeps no position of its
/// own words it with [`Self::fault`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum FrameError {
    /// The atom-count line does not hold one whole number.
    CountLine,
    /// The atom-count line holds zero.
    ZeroAtoms,
    /// The input ends before the comment line.
    NoComment,
    /// The input ends after `read` of the `declared` atom lines.
    EndsBeforeAtom {
        /// The atom count the frame declares.
        declared: usize,
        /// The atom lines it holds.
        read: usize,
    },
    /// Atom line `atom`, counted from 0, at `line`, is no atom line.
    AtomLine {
        /// Where the line lies in its frame.
        line: FrameLine,
        /// The atom, counted from 0.
        atom: usize,
        /// Why it is no atom line.
        error: AtomLineFault,
    },
    /// A line at `line` after a blank line where a frame would start is not
    /// blank.
    ContentAfterBlank {
        /// Where the line lies, counted on from the blank line.
        line: FrameLine,
    },
    /// The frame has more lines than a [`FrameLine`] can number.
    TooManyLines,
}

/// Why a line is no atom line, owning the value it names.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum AtomLineFault {
    /// The line lacks an element or one of three coordinates.
    MissingField,
    /// The coordinate is not a number.
    NotNumber(String),
    /// The coordinate is a number that is not finite.
    NotFinite(String),
}

impl FrameError {
    /// Whether the input ends inside the frame, rather than holding lines
    /// that are not one.
    pub fn is_truncated(&self) -> bool {
        matches!(self, Self::NoComment | Self::EndsBeforeAtom { .. })
    }

    /// The fault as the XYZ readers word it, naming an atom line by its
    /// number within the frame, counted from 1.
    pub fn fault(&self) -> XyzFaultAt {
        match self {
            Self::CountLine => XyzFault::CountLine.at(None),
            Self::ZeroAtoms => XyzFault::ZeroAtoms.at(None),
            Self::NoComment => XyzFault::NoComment.at(None),
            &Self::EndsBeforeAtom { declared, read } => {
                XyzFault::EndsBeforeAtom { declared, read }.at(None)
            }
            Self::AtomLine { atom, error, .. } => XyzFault::from(error.clone()).at(Some(atom + 1)),
            Self::ContentAfterBlank { .. } => XyzFault::ContentAfterBlank.at(None),
            Self::TooManyLines => XyzFault::TooManyLines.at(None),
        }
    }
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
///
/// [`read_frame`] calls [`Self::count`] once, then [`Self::comment`] once,
/// then [`Self::atom`] once per atom line in order, and [`Self::reject`] at
/// most once, for the first fault; it stops at the first error any method
/// returns. An implementor keeps what it needs and returns its own error.
pub trait FrameSink {
    /// The error of the reader.
    type Error;

    /// The reader's error for lines that are not a frame.
    fn reject(&mut self, error: FrameError) -> Self::Error;

    /// The frame declares `count` atoms, a positive number. It is unchecked
    /// file input that may be far larger than the lines that follow, so a
    /// sink checks it against its own limit before it reserves memory for
    /// it.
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
///
/// # Errors
///
/// The error of `lines`, or of `sink`, including the one
/// [`FrameSink::reject`] makes of a fault.
pub fn read_frame<L, S>(lines: &mut L, sink: &mut S) -> Result<bool, L::Error>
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
        let Some(line) = atom.checked_add(2) else {
            return Err(sink.reject(FrameError::TooManyLines));
        };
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
///
/// # Errors
///
/// The error of `lines`, or the one [`FrameSink::reject`] makes of
/// [`FrameError::ContentAfterBlank`], or of [`FrameError::TooManyLines`]
/// for a line after the last one a [`FrameLine`] can number.
pub fn read_tail<L, S>(lines: &mut L, sink: &mut S, line: FrameLine) -> Result<(), L::Error>
where
    L: FrameLines,
    S: FrameSink<Error = L::Error>,
{
    let mut line = Some(line);
    while let Some(text) = lines.next_line(LineRole::Tail)? {
        let Some(at) = line else {
            return Err(sink.reject(FrameError::TooManyLines));
        };
        if !text.trim().is_empty() {
            return Err(sink.reject(FrameError::ContentAfterBlank { line: at }));
        }
        line = at.checked_add(1);
    }
    Ok(())
}
