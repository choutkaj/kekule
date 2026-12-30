//! The shape the crate's kind-and-message errors share: a kind a caller
//! matches on, a message that is the `Display` text, and a typed cause.

use std::error::Error;
use std::sync::Arc;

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
        pub struct $name(Box<$crate::error_data::ErrorData<$kind>>);

        #[allow(dead_code)]
        impl $name {
            /// An error of `kind` whose `Display` text is `message`.
            pub(crate) fn new(kind: $kind, message: impl Into<String>) -> Self {
                Self(Box::new($crate::error_data::ErrorData {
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
