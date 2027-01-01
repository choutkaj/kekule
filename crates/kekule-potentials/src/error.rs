//! The error of building sums.

use kekule_core::error_type;

error_type!(
    /// Input rejected before any evaluation: parts that do not form a
    /// [`Sum`](crate::Sum). [`kind`](PotentialError::kind) classifies what a
    /// caller can act on, the `Display` text is the message, and `source()` is
    /// the typed cause.
    PotentialError,
    PotentialErrorKind
);

impl Eq for PotentialError {}

/// What input a [`PotentialError`] rejects.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PotentialErrorKind {
    /// The [`SumBuilder`](crate::SumBuilder) has no parts.
    Empty,
    /// Two parts of the sum share this label.
    DuplicateLabel(&'static str),
    /// The topology of the labeled part does not share the sum's layout; an
    /// independently equal topology does not either.
    PartTopologyMismatch {
        /// The part's label.
        part: &'static str,
    },
    /// Two components of the sum would share a name. Component names are not
    /// prefixed with part labels, so the parts' names must differ; a caller
    /// who needs each part's own energy, such as of parts whose components
    /// share names, evaluates the parts of [`Sum::parts`](crate::Sum::parts)
    /// one by one.
    DuplicateComponent {
        /// The repeated component name.
        name: &'static str,
        /// The label of the earlier part that has the component; the same as
        /// `part` when a part repeats a name of its own.
        first: &'static str,
        /// The label of the part that repeats it.
        part: &'static str,
    },
}
