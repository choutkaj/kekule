//! Shared diagnostics of format parsing, interpretation and writing.
//!
//! Every format reports failures as one [`FormatError`]: its [`FormatStage`],
//! a structured [`DiagnosticKind`] that callers can match on, and a
//! [`SourceLocation`] in the original input. Messages remain human-readable
//! detail, not an API contract. Writers share [`UnrepresentablePolicy`] for
//! state a format cannot represent, and structure writers return a
//! [`WriteReport`] of what that policy left out; readers share [`UnsupportedContent`]
//! for valid content Kekule does not support.
//!
//! Bounded operations, in formats and elsewhere, report an exhausted resource
//! limit as a [`LimitExceeded`] naming the counted [`Resource`].
//!
//! Facts that errors of several areas report are shared payloads, each with
//! one message: an [`IndexOutOfRange`], a [`LengthMismatch`] or a
//! [`CapacityExceeded`] of a [`Countable`] item, a [`TopologyMismatch`],
//! an [`UnknownHydrogenCount`], and an [`UnknownName`].
//!
//! Long-running operations that accept a [`Cancellation`] stop when its check
//! turns true and report [`Cancelled`]; in a [`FormatError`] the kind is
//! [`DiagnosticKind::Cancelled`].
//!
//! # Example
//!
//! ```
//! use kekule::diagnostics::{DiagnosticKind, Format, FormatStage};
//!
//! let error = kekule::smiles::to_molecules("C1CC").unwrap_err();
//! assert_eq!(error.format(), Format::Smiles);
//! assert_eq!(error.stage(), FormatStage::Parse);
//! assert_eq!(error.kind(), DiagnosticKind::Syntax);
//! ```

mod format;
mod input;
pub(crate) mod vocabulary;
pub(crate) mod write_error;
mod write_report;

pub use self::format::{
    AtomField, CellReason, DiagnosticKind, Format, FormatError, FormatErrorDetail, FormatStage,
    GeometryField, SourceLocation, UnsupportedContent,
};
pub use self::write_report::{UnrepresentablePolicy, WriteOmission, WriteReport};
pub use crate::failure::{
    Cancellation, Cancelled, CapacityExceeded, Countable, ErrorChain, IndexOutOfRange,
    LengthMismatch, LimitExceeded, Resource, TopologyMismatch, UnknownName,
};
pub use crate::molecule::error::UnknownHydrogenCount;

pub(crate) use self::input::{normalize_line_endings, read_bounded};
pub(crate) use self::vocabulary::{EntityKind, MmcifSharedCategory, NativeKind};
pub(crate) use self::write_error::{
    unrepresentable_state, MmcifWriteErrorKind, PdbWriteErrorKind, Signed, MAX_ATOM_SERIAL,
    MAX_COORDINATE_PRECISION,
};
pub(crate) use self::write_report::Omissions;
pub(crate) use crate::failure::{counted, listed, Capitalized, Count};
