//! Shared diagnostics of format parsing, interpretation and writing.
//!
//! Every format reports failures as one [`FormatError`]: its [`FormatStage`],
//! a structured [`DiagnosticKind`] that callers can match on, and a
//! [`SourceLocation`] in the original input. Messages are human-readable
//! detail, not an API contract. Writers share [`UnrepresentablePolicy`] for
//! state a format cannot represent, and structure writers return a
//! [`WriteReport`] of what that policy left out; readers share
//! [`UnsupportedContent`] for valid content Kekule does not support.
//!
//! Interpretation reports list what a reader left out, guessed or decided as
//! [`Issue`]s, each with a [`Severity`].
//!
//! Bounded operations report an exhausted resource limit as a
//! [`LimitExceeded`] naming the counted [`Resource`].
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
