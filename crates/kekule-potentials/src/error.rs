//! The error of building keys and sums.

use kekule_core::error_type;

use crate::key::ComponentKey;

error_type!(
    /// Input rejected before any evaluation: text that is not a valid
    /// [`ComponentKey`] or [`TermKey`](crate::TermKey), or parts that do not
    /// form a [`Sum`](crate::Sum). [`kind`](PotentialError::kind) classifies
    /// what a caller can act on, the `Display` text is the message, and
    /// `source()` is the typed cause.
    PotentialError,
    PotentialErrorKind
);

impl Eq for PotentialError {}

/// What input a [`PotentialError`] rejects.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PotentialErrorKind {
    /// The text is not a valid key. A key is the text of a well-known
    /// constant, such as `van_der_waals`, or a namespaced custom key: two or
    /// more `.`-separated segments of the form `[a-z][a-z0-9_]*`, at most
    /// [`MAX_KEY_LEN`](crate::MAX_KEY_LEN) bytes long. The message quotes at
    /// most the first 64 characters of the text.
    InvalidKey {
        /// The rejected text, whole.
        text: Box<str>,
    },
    /// The [`SumBuilder`](crate::SumBuilder) has no parts.
    Empty,
    /// Two parts of the sum share this label.
    DuplicateLabel(ComponentKey),
    /// The topology of the labeled part does not share the sum's layout; an
    /// independently equal topology does not either.
    PartTopologyMismatch {
        /// The part's label.
        part: ComponentKey,
    },
    /// Two components of the sum would share a key. Label the parts so that
    /// their components differ, or build the sum with
    /// [`SumBuilder::with_prefixed_components`](crate::SumBuilder::with_prefixed_components).
    DuplicateComponent {
        /// The repeated key.
        key: ComponentKey,
        /// The label of the part that repeats it.
        part: ComponentKey,
    },
    /// Prefixing a component of the labeled part with its label gives text
    /// that is not a valid key, such as one longer than
    /// [`MAX_KEY_LEN`](crate::MAX_KEY_LEN); the source is the
    /// [`InvalidKey`](Self::InvalidKey) error. Shorten the label, or build the
    /// sum without prefixed components.
    PrefixedKey {
        /// The part's label.
        part: ComponentKey,
    },
}
