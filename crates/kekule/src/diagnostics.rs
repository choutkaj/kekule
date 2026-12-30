//! Shared diagnostics of format parsing, interpretation and writing, and the
//! payloads errors of several areas share.
//!
//! Every format reports failures as one [`FormatError`]: its [`FormatStage`],
//! a [`DiagnosticKind`] that callers match on, and a [`SourceLocation`] in
//! the original input. Readers share [`UnsupportedContent`] for valid content
//! Kekule does not support, and report what they left out, guessed or decided
//! as [`Issue`]s of a [`Severity`]. Writers share [`UnrepresentablePolicy`]
//! for state a format cannot represent, check geometry state with
//! [`StatePolicies`] and the format's [`Carries`], and return a
//! [`WriteReport`] of what they left out.
//!
//! Shared payloads each have one message: an [`IndexOutOfRange`], a
//! [`LengthMismatch`] or a [`CapacityExceeded`] of a [`Countable`] item, a
//! [`TopologyMismatch`], an [`UnknownHydrogenCount`], an [`UnknownName`], and
//! a [`LimitExceeded`] naming the counted [`Resource`]. An operation that
//! accepts a [`Cancellation`] stops when its check turns true and reports
//! [`Cancelled`], in a [`FormatError`] of kind [`DiagnosticKind::Cancelled`].
//! [`ErrorChain`] writes an error and its sources as sentences.
//!
//! # Example
//!
//! ```
//! use kekule::diagnostics::{DiagnosticKind, Format, FormatStage};
//!
//! let error = kekule::smiles::to_topology("C1CC").unwrap_err();
//! assert_eq!(error.format(), Format::Smiles);
//! assert_eq!(error.stage(), FormatStage::Parse);
//! assert_eq!(error.kind(), DiagnosticKind::Syntax);
//! ```

mod format;
mod input;
mod issue;
mod wording;
mod write_report;

pub use self::format::{
    AtomField, CellReason, DiagnosticKind, Format, FormatError, FormatErrorDetail, FormatStage,
    GeometryField, SourceLocation, UnsupportedContent,
};
pub use self::issue::{Issue, Severity};
pub use self::write_report::{UnrepresentablePolicy, WriteOmission, WriteReport};
pub use crate::failure::{
    Cancellation, Cancelled, CapacityExceeded, Countable, ErrorChain, IndexOutOfRange,
    LengthMismatch, LimitExceeded, Resource, TopologyMismatch, UnknownName,
};
pub use crate::io::write_policy::{Carries, StatePolicies};
pub use crate::molecule::error::UnknownHydrogenCount;

pub(crate) use self::input::{normalize_line_endings, read_bounded, read_line};
pub(crate) use self::wording::{bond_order_name, unrepresentable_state, Signed};
pub(crate) use self::write_report::Omissions;
pub(crate) use crate::failure::{counted, listed, Capitalized, Count};
