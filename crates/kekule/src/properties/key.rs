//! Property keys.
use crate::diagnostics::EditError;
use std::fmt;
use std::str::FromStr;

/// Maximum length of a [`PropertyKey`], in bytes.
pub const MAX_PROPERTY_KEY_LEN: usize = 128;

/// A validated, deterministic property identifier.
///
/// A key is 1 to [`MAX_PROPERTY_KEY_LEN`] ASCII bytes: a letter or `_`,
/// followed by letters, digits, `_`, `-` or `.`. Keys order and compare
/// byte-wise.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PropertyKey(String);

impl PropertyKey {
    /// Validates `value` as a key.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::InvalidPropertyKey`](crate::diagnostics::EditErrorKind::InvalidPropertyKey) when `value` is not a valid key.
    pub fn new(value: impl Into<String>) -> Result<Self, EditError> {
        let value = value.into();
        if !valid_property_key(&value) {
            return Err(EditError::invalid_property_key(value));
        }
        Ok(Self(value))
    }

    /// The key text.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl AsRef<str> for PropertyKey {
    fn as_ref(&self) -> &str {
        self.as_str()
    }
}

impl fmt::Display for PropertyKey {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.as_str())
    }
}

impl TryFrom<&str> for PropertyKey {
    type Error = EditError;

    fn try_from(value: &str) -> Result<Self, Self::Error> {
        Self::new(value)
    }
}

impl TryFrom<String> for PropertyKey {
    type Error = EditError;

    fn try_from(value: String) -> Result<Self, Self::Error> {
        Self::new(value)
    }
}

impl FromStr for PropertyKey {
    type Err = EditError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        Self::new(value)
    }
}

pub(super) fn valid_property_key(value: &str) -> bool {
    if value.is_empty() || value.len() > MAX_PROPERTY_KEY_LEN {
        return false;
    }
    let mut bytes = value.bytes();
    let Some(first) = bytes.next() else {
        return false;
    };
    (first.is_ascii_alphabetic() || first == b'_')
        && bytes.all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'.'))
}
