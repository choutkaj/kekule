//! What went wrong in a [`TrajectoryIoError`](super::TrajectoryIoError),
//! beyond its kind: the sentences its message states.

use std::borrow::Cow;
use std::fmt;

/// The sentences that say what went wrong beyond the error's kind.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Reason(Cow<'static, str>);

impl Reason {
    /// A reason with fixed text.
    pub(crate) const fn new(text: &'static str) -> Self {
        Self(Cow::Borrowed(text))
    }

    /// A reason written at run time.
    pub(crate) fn owned(text: String) -> Self {
        Self(Cow::Owned(text))
    }
}

impl fmt::Display for Reason {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.0)
    }
}
