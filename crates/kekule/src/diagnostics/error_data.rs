//! The shape the workspace's error types share: a kind a caller matches on,
//! a message that is the `Display` text, and a typed cause. The companion
//! crates declare their error types with the same exported macro.

use std::error::Error;
use std::sync::Arc;

/// The contents of an error, behind one pointer so every error stays small.
///
/// Public only for [`error_type!`](crate::error_type) in the companion
/// crates; not part of the API.
#[doc(hidden)]
#[derive(Debug, Clone)]
pub struct ErrorData<K> {
    /// What failed.
    pub kind: K,
    /// The `Display` text.
    pub message: String,
    /// The cause `source()` returns.
    pub source: Option<Arc<dyn Error + Send + Sync>>,
}

/// Declares an error type `$name` with kind `$kind`: `kind()`, `Display` as
/// the message, `source()` as the stored cause, and equality of kind and
/// message. Exported for the companion crates; not part of the API.
#[doc(hidden)]
#[macro_export]
macro_rules! error_type {
    ($(#[$meta:meta])* $name:ident, $kind:ty) => {
        $(#[$meta])*
        #[derive(Debug, Clone)]
        pub struct $name(Box<$crate::diagnostics::ErrorData<$kind>>);

        #[allow(dead_code)]
        impl $name {
            /// An error of `kind` whose `Display` text is `message`.
            #[doc(hidden)]
            pub fn new(kind: $kind, message: impl Into<String>) -> Self {
                Self(Box::new($crate::diagnostics::ErrorData {
                    kind,
                    message: message.into(),
                    source: None,
                }))
            }

            /// Keeps `source` as the cause that `source()` returns.
            #[must_use]
            #[doc(hidden)]
            pub fn with_source(
                mut self,
                source: impl std::error::Error + Send + Sync + 'static,
            ) -> Self {
                self.0.source = Some(std::sync::Arc::new(source));
                self
            }

            /// Keeps an already shared cause, such as the
            /// [`shared_source`](Self::shared_source) of an error this one
            /// displays transparently, so the `source()` chain is the inner
            /// error's own.
            #[must_use]
            #[doc(hidden)]
            pub fn with_shared_source(
                mut self,
                source: Option<std::sync::Arc<dyn std::error::Error + Send + Sync>>,
            ) -> Self {
                self.0.source = source;
                self
            }

            /// The cause, shared, for a wrapper that displays this error
            /// transparently and must return the same `source()`, also in
            /// another crate; not part of the API.
            #[doc(hidden)]
            pub fn shared_source(
                &self,
            ) -> Option<std::sync::Arc<dyn std::error::Error + Send + Sync>> {
                self.0.source.clone()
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

#[doc(hidden)]
pub use crate::error_type;
