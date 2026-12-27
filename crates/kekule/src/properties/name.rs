//! Validated names of open, namespaced vocabularies.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::str::FromStr;
use std::sync::Arc;

/// The longest part of a rejected text, in characters, that a
/// [`NamespacedNameError`] message quotes.
const QUOTED_CHARS: usize = 64;

/// A validated name in an open vocabulary, such as `openff.nagl` or
/// `alpb.polar`.
///
/// A name is two or more `.`-separated segments of the form
/// `[a-z][a-z0-9_]*`, at most [`Self::MAX_LEN`] bytes long. Its first
/// segment names the package or model family that owns it; the `kekule.`
/// namespace is reserved for Kekule by convention. Charge model names and the
/// energy keys of `kekule-potentials` are namespaced names.
///
/// Names compare byte for byte, display quoted, and cloning one never
/// allocates.
///
/// ```
/// use kekule::properties::NamespacedName;
///
/// let name = NamespacedName::new("openff.nagl")?;
/// assert_eq!(name.as_str(), "openff.nagl");
/// assert_eq!(name.to_string(), "\"openff.nagl\"");
/// assert!(NamespacedName::new("gasteiger").is_err());
///
/// const POLAR: NamespacedName = NamespacedName::from_static("alpb.polar");
/// assert_eq!(POLAR.as_str(), "alpb.polar");
/// # Ok::<(), kekule::properties::NamespacedNameError>(())
/// ```
#[derive(Clone)]
pub struct NamespacedName(Text);

/// A name's text: static, or shared so that clones do not allocate.
#[derive(Clone)]
enum Text {
    Static(&'static str),
    Shared(Arc<str>),
}

impl NamespacedName {
    /// The longest name, in bytes.
    pub const MAX_LEN: usize = 128;

    /// Validates a name. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`NamespacedNameError`] for text that is not a namespaced name.
    pub fn new(name: impl Into<Cow<'static, str>>) -> Result<Self, NamespacedNameError> {
        let name = name.into();
        if !Self::is_valid(&name) {
            return Err(NamespacedNameError {
                text: name.into_owned(),
            });
        }
        Ok(Self(match name {
            Cow::Borrowed(text) => Text::Static(text),
            Cow::Owned(text) => Text::Shared(Arc::from(text)),
        }))
    }

    /// A name from static text, checked at compile time when used in a
    /// `const` or `static`.
    ///
    /// # Panics
    ///
    /// If `name` is not a namespaced name; in a constant context this is a
    /// compile error. Use [`Self::new`] for text known only at run time.
    ///
    /// ```compile_fail
    /// use kekule::properties::NamespacedName;
    ///
    /// const BARE: NamespacedName = NamespacedName::from_static("gasteiger");
    /// ```
    pub const fn from_static(name: &'static str) -> Self {
        if !Self::is_valid(name) {
            panic!("the text is not a namespaced name");
        }
        Self(Text::Static(name))
    }

    /// Whether `text` is a namespaced name: two or more `[a-z][a-z0-9_]*`
    /// segments joined by `.`, at most [`Self::MAX_LEN`] bytes.
    pub const fn is_valid(text: &str) -> bool {
        let bytes = text.as_bytes();
        if bytes.len() > Self::MAX_LEN {
            return false;
        }
        let mut segments = 0;
        let mut segment_start = true;
        let mut index = 0;
        while index < bytes.len() {
            let byte = bytes[index];
            if segment_start {
                if !byte.is_ascii_lowercase() {
                    return false;
                }
                segment_start = false;
                segments += 1;
            } else if byte == b'.' {
                segment_start = true;
            } else if !(byte.is_ascii_lowercase() || byte.is_ascii_digit() || byte == b'_') {
                return false;
            }
            index += 1;
        }
        !segment_start && segments >= 2
    }

    /// The name's text, such as `openff.nagl`.
    pub fn as_str(&self) -> &str {
        match &self.0 {
            Text::Static(text) => text,
            Text::Shared(text) => text,
        }
    }
}

impl PartialEq for NamespacedName {
    fn eq(&self, other: &Self) -> bool {
        self.as_str() == other.as_str()
    }
}

impl Eq for NamespacedName {}

impl PartialOrd for NamespacedName {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Orders names by their text.
impl Ord for NamespacedName {
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_str().cmp(other.as_str())
    }
}

impl Hash for NamespacedName {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_str().hash(state);
    }
}

impl fmt::Debug for NamespacedName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("NamespacedName")
            .field(&self.as_str())
            .finish()
    }
}

/// Writes the quoted text, such as `"openff.nagl"`.
impl fmt::Display for NamespacedName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(&format!("\"{}\"", self.as_str()))
    }
}

impl AsRef<str> for NamespacedName {
    fn as_ref(&self) -> &str {
        self.as_str()
    }
}

/// Parses the text that [`NamespacedName::as_str`] returns; only a valid name
/// allocates.
impl FromStr for NamespacedName {
    type Err = NamespacedNameError;

    fn from_str(name: &str) -> Result<Self, NamespacedNameError> {
        if Self::is_valid(name) {
            Ok(Self(Text::Shared(Arc::from(name))))
        } else {
            Err(NamespacedNameError {
                text: name.to_owned(),
            })
        }
    }
}

/// Text that is not a [`NamespacedName`].
///
/// The message quotes at most the first 64 characters of the text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NamespacedNameError {
    text: String,
}

impl NamespacedNameError {
    /// The rejected text, whole.
    pub fn text(&self) -> &str {
        &self.text
    }
}

impl fmt::Display for NamespacedNameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.text.char_indices().nth(QUOTED_CHARS) {
            Some((end, _)) => write!(f, "\"{}…\" is not a namespaced name.", &self.text[..end]),
            None => write!(f, "\"{}\" is not a namespaced name.", self.text),
        }
    }
}

impl std::error::Error for NamespacedNameError {}
