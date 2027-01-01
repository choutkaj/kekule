//! The frame grammar of XYZ text, for readers that supply their own lines.
//!
//! A frame is an atom-count line holding a positive whole number, a comment
//! line, and that many atom lines, each an element token, three coordinates,
//! and optionally further columns ([`AtomLine`]). Blank lines may follow the
//! last frame, and nothing else may follow them. [`read_frame`] reads one
//! frame from a reader's [`FrameLines`] into its [`FrameSink`], so each
//! reader applies its own limits and errors while every reader of XYZ,
//! [`read`](crate::xyz::read) of one frame and the trajectory readers of
//! `kekule-traj`, accepts and rejects the same text. [`XyzFault`] words each
//! fault once for all of them.
//!
//! ```
//! use kekule::math::Point3;
//! use kekule::xyz::frame::{self, AtomLine, FrameLine, FrameLines, FrameSink, LineRole, XyzFault};
//!
//! struct Lines<'a>(std::str::Lines<'a>);
//!
//! impl FrameLines for Lines<'_> {
//!     type Error = String;
//!     fn next_line(&mut self, _role: LineRole) -> Result<Option<&str>, String> {
//!         Ok(self.0.next())
//!     }
//! }
//!
//! #[derive(Default)]
//! struct Positions(Vec<Point3>);
//!
//! impl FrameSink for Positions {
//!     type Error = String;
//!     fn reject(&mut self, fault: XyzFault, line: Option<FrameLine>) -> String {
//!         fault.in_frame(line).to_string()
//!     }
//!     fn count(&mut self, count: usize) -> Result<(), String> {
//!         // The count is file input: limit it before reserving for it.
//!         if count > 1_000 {
//!             return Err(format!("The frame declares {count} atoms, more than 1000."));
//!         }
//!         self.0.reserve(count);
//!         Ok(())
//!     }
//!     fn comment(&mut self, _comment: &str) -> Result<(), String> {
//!         Ok(())
//!     }
//!     fn atom(&mut self, _line: FrameLine, _atom: usize, parsed: AtomLine<'_>) -> Result<(), String> {
//!         self.0.push(parsed.position());
//!         Ok(())
//!     }
//! }
//!
//! let mut lines = Lines("1\nhelium\nHe 1.0 2.0 3.0\n".lines());
//! let mut positions = Positions::default();
//! assert!(frame::read_frame(&mut lines, &mut positions)?);
//! assert_eq!(positions.0, [Point3::new(1.0, 2.0, 3.0)]);
//! assert!(!frame::read_frame(&mut lines, &mut positions)?);
//! # Ok::<(), String>(())
//! ```
// The XYZ frame grammar that the structure reader and the trajectory
// readers of `kekule-traj` share; `crate::xyz::frame` documents it.
use kekule_core::math::Point3;
use kekule_core::molecule::Element;
use std::fmt;

/// An XYZ fault, worded once for every reader. The structure reader places
/// it by its error's location, a trajectory reader by the atom line within
/// the frame, which [`Self::at`] or [`Self::in_frame`] adds.
#[derive(Debug, Clone, PartialEq, Eq)]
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
    /// An atom line is no atom line.
    AtomLine(AtomLineFault),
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

    /// The fault at `line` of its frame, as [`FrameSink::reject`] receives
    /// it, worded by a reader that keeps no position of its own: an atom
    /// line is named by its number within the frame, counted from 1.
    pub fn in_frame(self, line: Option<FrameLine>) -> XyzFaultAt {
        let atom_line = match self {
            Self::AtomLine(_) | Self::ExtraColumns | Self::UnknownElement(_) => {
                line.map(|line| line.saturating_sub(1))
            }
            _ => None,
        };
        self.at(atom_line)
    }

    /// Whether the input ends inside the frame, rather than holding lines
    /// that are not one.
    pub fn is_truncated(&self) -> bool {
        matches!(self, Self::NoComment | Self::EndsBeforeAtom { .. })
    }
}

impl From<AtomLineFault> for XyzFault {
    fn from(fault: AtomLineFault) -> Self {
        Self::AtomLine(fault)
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
                format_args!(
                    "{} {}",
                    kekule_core::diagnostics::Count(*declared),
                    if *declared == 1 { "atom" } else { "atoms" }
                )
            ),
            XyzFault::AtomLine(AtomLineFault::MissingField) => {
                line(formatter)?;
                formatter.write_str(" lacks an element or one of three coordinates.")
            }
            XyzFault::AtomLine(AtomLineFault::NotNumber(value)) => {
                line(formatter)?;
                write!(
                    formatter,
                    " has the coordinate {value:?}. It is not a number."
                )
            }
            XyzFault::AtomLine(AtomLineFault::NotFinite(value)) => {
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

/// Why a line is no atom line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AtomLineFault {
    /// The line lacks an element or one of three coordinates.
    MissingField,
    /// The coordinate is not a number.
    NotNumber(String),
    /// The coordinate is a number that is not finite.
    NotFinite(String),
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

    /// The reader's error for lines that are not a frame: `fault` at `line`
    /// of the frame, the atom line or the line after a blank line it
    /// names, or `None` for a fault of the frame as a whole.
    fn reject(&mut self, fault: XyzFault, line: Option<FrameLine>) -> Self::Error;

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
    let count = count.map_err(|_| sink.reject(XyzFault::CountLine, None))?;
    if count == 0 {
        return Err(sink.reject(XyzFault::ZeroAtoms, None));
    }
    sink.count(count)?;
    let Some(comment) = lines.next_line(LineRole::Comment)? else {
        return Err(sink.reject(XyzFault::NoComment, None));
    };
    sink.comment(comment)?;
    for atom in 0..count {
        let Some(line) = atom.checked_add(2) else {
            return Err(sink.reject(XyzFault::TooManyLines, None));
        };
        let Some(text) = lines.next_line(LineRole::Atom)? else {
            let fault = XyzFault::EndsBeforeAtom {
                declared: count,
                read: atom,
            };
            return Err(sink.reject(fault, None));
        };
        match parse_atom_line(text) {
            Ok(parsed) => sink.atom(line, atom, parsed)?,
            Err(error) => return Err(sink.reject(XyzFault::AtomLine(error), Some(line))),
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
/// [`XyzFault::ContentAfterBlank`], or of [`XyzFault::TooManyLines`] for a
/// line after the last one a [`FrameLine`] can number.
pub fn read_tail<L, S>(lines: &mut L, sink: &mut S, line: FrameLine) -> Result<(), L::Error>
where
    L: FrameLines,
    S: FrameSink<Error = L::Error>,
{
    let mut line = Some(line);
    while let Some(text) = lines.next_line(LineRole::Tail)? {
        let Some(at) = line else {
            return Err(sink.reject(XyzFault::TooManyLines, None));
        };
        if !text.trim().is_empty() {
            return Err(sink.reject(XyzFault::ContentAfterBlank, Some(at)));
        }
        line = at.checked_add(1);
    }
    Ok(())
}

/// An atom line split into its element token, its position, and the columns
/// after the coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtomLine<'a> {
    /// The element token as written.
    pub(crate) element: &'a str,
    /// The coordinates, each a finite number.
    pub(crate) position: Point3,
    /// The columns after the coordinates, verbatim from the first to the
    /// last non-whitespace character, or `None` when there are none.
    pub(crate) extra: Option<&'a str>,
}

impl<'a> AtomLine<'a> {
    /// The element token as written, such as `"o"` or `"8"`.
    pub const fn element_token(&self) -> &'a str {
        self.element
    }

    /// The element the token names: a symbol in any letter case, or an
    /// atomic number. `None` when it names none.
    pub fn element(&self) -> Option<Element> {
        element_of_token(self.element)
    }

    /// The three coordinates, each finite, in the file's length unit.
    pub const fn position(&self) -> Point3 {
        self.position
    }

    /// The columns after the coordinates, verbatim from the first to the
    /// last non-whitespace character, or `None` when there are none.
    pub const fn extra(&self) -> Option<&'a str> {
        self.extra
    }
}

/// Splits `text` into an atom line at Unicode whitespace.
pub(crate) fn parse_atom_line(text: &str) -> Result<AtomLine<'_>, AtomLineFault> {
    let mut rest = text.trim_start();
    let mut field = || {
        let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
        let (value, tail) = rest.split_at(end);
        rest = tail.trim_start();
        (!value.is_empty()).then_some(value)
    };
    let (Some(element), Some(x), Some(y), Some(z)) = (field(), field(), field(), field()) else {
        return Err(AtomLineFault::MissingField);
    };
    let position = Point3::new(coordinate(x)?, coordinate(y)?, coordinate(z)?);
    let extra = rest.trim_end();
    Ok(AtomLine {
        element,
        position,
        extra: (!extra.is_empty()).then_some(extra),
    })
}

/// The finite number `value` holds.
fn coordinate(value: &str) -> Result<f64, AtomLineFault> {
    match value.parse::<f64>() {
        Ok(number) if number.is_finite() => Ok(number),
        Ok(_) => Err(AtomLineFault::NotFinite(value.to_owned())),
        Err(_) => Err(AtomLineFault::NotNumber(value.to_owned())),
    }
}

/// The element `token` names: a symbol in any letter case, or an atomic
/// number.
pub(crate) fn element_of_token(token: &str) -> Option<Element> {
    if token.bytes().all(|byte| byte.is_ascii_digit()) {
        return token
            .parse::<u8>()
            .ok()
            .and_then(Element::from_atomic_number);
    }
    let mut characters = token.chars();
    let first = characters.next()?;
    let symbol = first
        .to_uppercase()
        .chain(characters.flat_map(char::to_lowercase))
        .collect::<String>();
    Element::from_symbol(&symbol)
}

/// Whether `prefix`, the first bytes of an input, starts as XYZ does: a
/// positive atom count, a comment line, and an atom line with a known
/// element. Format detection uses it; it does not validate the input.
///
/// ```
/// use kekule::xyz::frame::looks_like_xyz;
///
/// assert!(looks_like_xyz(b"1\nhelium\nHe 0 0 0\n"));
/// assert!(!looks_like_xyz(b"HEADER    PROTEIN\n"));
/// ```
pub fn looks_like_xyz(prefix: &[u8]) -> bool {
    let Ok(text) = std::str::from_utf8(prefix) else {
        return false;
    };
    // Every terminator (`\r\n`, `\r`, `\n`) ends one line.
    let mut lines = text
        .split('\n')
        .flat_map(|chunk| chunk.strip_suffix('\r').unwrap_or(chunk).split('\r'));
    let Some(count) = lines.next() else {
        return false;
    };
    let Ok(count) = count.trim().parse::<usize>() else {
        return false;
    };
    if count == 0 || lines.next().is_none() {
        return false;
    }
    let Some(atom) = lines.next() else {
        return false;
    };
    parse_atom_line(atom).is_ok_and(|atom| element_of_token(atom.element).is_some())
}
