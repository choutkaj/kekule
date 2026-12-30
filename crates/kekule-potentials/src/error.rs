//! The shape the crate's error types share, and the error of building keys
//! and sums.

use std::error::Error;
use std::sync::Arc;

use crate::key::ComponentKey;

/// The contents of an error, behind one pointer so every error stays small.
#[derive(Debug, Clone)]
pub(crate) struct ErrorData<K> {
    pub(crate) kind: K,
    pub(crate) message: String,
    pub(crate) source: Option<Arc<dyn Error + Send + Sync>>,
}

/// Declares an error type `$name` with kind `$kind`: `kind()`, `Display` as
/// the message, `source()` as the stored cause, and equality of kind and
/// message.
macro_rules! error_type {
    ($(#[$meta:meta])* $name:ident, $kind:ty) => {
        $(#[$meta])*
        #[derive(Debug, Clone)]
        pub struct $name(Box<$crate::error::ErrorData<$kind>>);

        #[allow(dead_code)]
        impl $name {
            /// An error of `kind` whose `Display` text is `message`.
            pub(crate) fn new(kind: $kind, message: impl Into<String>) -> Self {
                Self(Box::new($crate::error::ErrorData {
                    kind,
                    message: message.into(),
                    source: None,
                }))
            }

            /// Keeps `source` as the cause that `source()` returns.
            #[must_use]
            pub(crate) fn with_source(
                mut self,
                source: impl std::error::Error + Send + Sync + 'static,
            ) -> Self {
                self.0.source = Some(std::sync::Arc::new(source));
                self
            }

            /// What failed, for a caller to act on.
            pub fn kind(&self) -> &$kind {
                &self.0.kind
            }
        }

        impl std::fmt::Display for $name {
            fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                formatter.write_str(&self.0.message)
            }
        }

        impl std::error::Error for $name {
            fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
                self.0
                    .source
                    .as_deref()
                    .map(|source| source as &(dyn std::error::Error + 'static))
            }
        }

        /// Errors are equal when their kinds and messages are; causes are not
        /// compared.
        impl PartialEq for $name {
            fn eq(&self, other: &Self) -> bool {
                self.0.kind == other.0.kind && self.0.message == other.0.message
            }
        }
    };
}

pub(crate) use error_type;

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
