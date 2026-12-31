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
//! a [`LimitExceeded`] naming the counted [`Resource`].
//!
//! An operation a user waits for (enumerating tautomers or resonance forms,
//! reading a large file, minimizing, indexing a trajectory) takes a
//! [`Cancellation`] and a [`ProgressCallback`] in its options. It stops when
//! the cancellation's check turns true, fails with its error for
//! [`Cancelled`] (in a [`FormatError`], of kind [`DiagnosticKind::Cancelled`]),
//! returns no partial result and leaves its receiver unchanged; it reports
//! its [`Progress`] to the callback as it works.
//!
//! # Example
//!
//! ```
//! use kekule::diagnostics::{DiagnosticKind, Format, FormatStage};
//!
//! let error = kekule::smiles::read("C1CC", &Default::default()).unwrap_err();
//! assert_eq!(error.format(), Format::Smiles);
//! assert_eq!(error.stage(), FormatStage::Parse);
//! assert_eq!(error.kind(), DiagnosticKind::Syntax);
//! ```

mod analysis;
mod cancellation;
mod chemistry;
mod edit;
mod error_data;
mod format;
mod geometry;
mod hydrogen_count;
mod input;
mod issue;
mod limits;
mod payloads;
mod progress;
mod wording;
mod write_report;

pub use self::analysis::{AnalysisError, AnalysisErrorKind};
pub use self::cancellation::{Cancellation, Cancelled};
pub use self::chemistry::{ChemistryError, ChemistryErrorKind};
pub use self::edit::{EditError, EditErrorKind};
#[doc(hidden)]
pub use self::format::WriteErrors;
pub use self::format::{
    AtomField, CellReason, DiagnosticKind, Format, FormatError, FormatErrorDetail, FormatStage,
    GeometryField, SourceLocation, UnsupportedContent,
};
pub use self::geometry::{GeometryError, GeometryErrorKind};
pub use self::hydrogen_count::UnknownHydrogenCount;
pub use self::issue::{Issue, Severity};
pub use self::limits::{LimitExceeded, Resource};
pub use self::payloads::{
    CapacityExceeded, Countable, IndexOutOfRange, LengthMismatch, TopologyMismatch, UnknownName,
};
pub use self::progress::{Progress, ProgressCallback};
pub use self::write_report::{
    Carries, StatePolicies, UnrepresentablePolicy, WriteOmission, WriteReport,
};

#[doc(hidden)]
pub use self::error_data::error_type;
#[doc(hidden)]
pub use self::error_data::ErrorData;
#[doc(hidden)]
pub use self::input::{normalize_line_endings, read_bounded, read_line};
#[doc(hidden)]
pub use self::wording::{bond_order_name, unrepresentable_state, Count, Signed};
pub(crate) use self::write_report::{frame_fields, property_fields, structure_omission, Omissions};
