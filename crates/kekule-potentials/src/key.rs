//! Open, validated names of energy components and energy terms.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::str::FromStr;
use std::sync::Arc;

/// The longest key, in bytes, that [`ComponentKey::new`] and [`TermKey::new`]
/// accept.
pub const MAX_KEY_LEN: usize = 128;

/// The longest part of a rejected text, in characters, that a [`KeyError`]
/// message quotes.
const QUOTED_CHARS: usize = 64;

/// Name of one component of an [`Energy`](crate::Energy) decomposition.
///
/// The set of keys is open: a potential outside this crate names its own
/// components. A custom key is namespaced, two or more `.`-separated segments
/// of the form `[a-z][a-z0-9_]*`, at most [`MAX_KEY_LEN`] bytes long, such as
/// `alpb.polar`. Its first segment names the package or model that owns it;
/// the `kekule.` namespace is reserved for Kekule by convention. A bare word
/// is a key only as one of the well-known constants below, so a typo such as
/// `bond` is rejected rather than read as a new component.
///
/// Keys compare byte for byte, and cloning one never allocates. The constants
/// cannot be `match` patterns; compare with `==`:
///
/// ```
/// use kekule_potentials::ComponentKey;
///
/// let key: ComponentKey = "van_der_waals".parse()?;
/// assert!(key == ComponentKey::VAN_DER_WAALS);
/// assert_eq!(key.to_string(), "van der Waals");
///
/// let custom = ComponentKey::new("alpb.polar")?;
/// assert_eq!(custom.as_str(), "alpb.polar");
/// assert_eq!(custom.to_string(), "\"alpb.polar\"");
/// assert!(ComponentKey::new("bond").is_err());
///
/// // A potential's keys can live in a static.
/// static KEYS: [ComponentKey; 2] = [
///     ComponentKey::from_static("alpb.polar"),
///     ComponentKey::from_static("alpb.nonpolar"),
/// ];
/// assert!(KEYS[0] == custom);
/// # Ok::<(), kekule_potentials::KeyError>(())
/// ```
#[derive(Clone)]
pub struct ComponentKey(Text);

/// Name of the kind of energy term whose coordinates are singular, as
/// reported by [`EvaluationError::InvalidGeometry`](crate::EvaluationError::InvalidGeometry).
///
/// Term keys follow the rules of [`ComponentKey`]: a custom key is namespaced,
/// such as `alpb.born_radius`, and a bare word is a key only as one of the
/// well-known constants below.
///
/// ```
/// use kekule_potentials::TermKey;
///
/// assert_eq!(TermKey::HARMONIC_BOND.to_string(), "harmonic bond");
/// let custom = TermKey::new("alpb.born_radius")?;
/// assert_eq!(custom.to_string(), "\"alpb.born_radius\" term");
/// const BORN_RADIUS: TermKey = TermKey::from_static("alpb.born_radius");
/// assert!(BORN_RADIUS == custom);
/// # Ok::<(), kekule_potentials::KeyError>(())
/// ```
#[derive(Clone)]
pub struct TermKey(Text);

/// A key's text: static, or shared so that clones do not allocate.
#[derive(Clone)]
enum Text {
    Static(&'static str),
    Shared(Arc<str>),
}

impl Text {
    fn as_str(&self) -> &str {
        match self {
            Self::Static(text) => text,
            Self::Shared(text) => text,
        }
    }
}

/// The well-known component keys: key text and display phrase.
const COMPONENTS: [(&str, &str); 7] = [
    ("bonds", "bonds"),
    ("angles", "angles"),
    ("proper_torsions", "proper torsions"),
    ("improper_torsions", "improper torsions"),
    ("van_der_waals", "van der Waals"),
    ("electrostatics", "electrostatics"),
    ("solvation", "solvation"),
];

/// The well-known term keys: key text and display phrase.
const TERMS: [(&str, &str); 8] = [
    ("harmonic_bond", "harmonic bond"),
    ("harmonic_angle", "harmonic angle"),
    ("cosine_angle", "cosine angle"),
    ("proper_torsion", "proper torsion"),
    ("improper_torsion", "improper torsion"),
    ("inversion", "inversion"),
    ("nonbonded_pair", "nonbonded pair"),
    ("solvation", "solvation term"),
];

impl ComponentKey {
    /// Bond-stretch energy, `bonds`.
    pub const BONDS: Self = Self(Text::Static(COMPONENTS[0].0));
    /// Angle-bend energy, `angles`.
    pub const ANGLES: Self = Self(Text::Static(COMPONENTS[1].0));
    /// Proper torsion energy, `proper_torsions`.
    pub const PROPER_TORSIONS: Self = Self(Text::Static(COMPONENTS[2].0));
    /// Improper torsion (or out-of-plane) energy, `improper_torsions`.
    pub const IMPROPER_TORSIONS: Self = Self(Text::Static(COMPONENTS[3].0));
    /// Van der Waals (dispersion and repulsion) energy, `van_der_waals`.
    pub const VAN_DER_WAALS: Self = Self(Text::Static(COMPONENTS[4].0));
    /// Electrostatic energy, `electrostatics`.
    pub const ELECTROSTATICS: Self = Self(Text::Static(COMPONENTS[5].0));
    /// Solvation free energy of an implicit solvent model, `solvation`.
    pub const SOLVATION: Self = Self(Text::Static(COMPONENTS[6].0));

    /// Validates a key: the text of a well-known key or a namespaced custom
    /// key. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`KeyError`] for any other text.
    pub fn new(key: impl Into<Cow<'static, str>>) -> Result<Self, KeyError> {
        validate(key.into(), &COMPONENTS, KeyKind::Component).map(Self)
    }

    /// A key from static text, checked at compile time when used in a
    /// `const` or `static`, so a potential can list its keys in a static.
    ///
    /// # Panics
    ///
    /// If `key` is neither a well-known key's text nor a namespaced key; in
    /// a constant context this is a compile error. Use [`Self::new`] for
    /// text known only at run time.
    ///
    /// ```compile_fail
    /// use kekule_potentials::ComponentKey;
    ///
    /// // A bare word that is not a well-known key does not compile.
    /// static BOND: ComponentKey = ComponentKey::from_static("bond");
    /// ```
    pub const fn from_static(key: &'static str) -> Self {
        if !is_valid(key, &COMPONENTS) {
            panic!("the text is not a valid component key");
        }
        Self(Text::Static(key))
    }

    /// The key's text, such as `van_der_waals` or `alpb.polar`.
    pub fn as_str(&self) -> &str {
        self.0.as_str()
    }
}

impl TermKey {
    /// A harmonic bond stretch, `harmonic_bond`.
    pub const HARMONIC_BOND: Self = Self(Text::Static(TERMS[0].0));
    /// A harmonic angle bend, `harmonic_angle`.
    pub const HARMONIC_ANGLE: Self = Self(Text::Static(TERMS[1].0));
    /// An angle bend expanded in cosines of the angle, as in UFF,
    /// `cosine_angle`.
    pub const COSINE_ANGLE: Self = Self(Text::Static(TERMS[2].0));
    /// A proper torsion, `proper_torsion`.
    pub const PROPER_TORSION: Self = Self(Text::Static(TERMS[3].0));
    /// An improper torsion, `improper_torsion`.
    pub const IMPROPER_TORSION: Self = Self(Text::Static(TERMS[4].0));
    /// An inversion (out-of-plane) term, as in UFF, `inversion`.
    pub const INVERSION: Self = Self(Text::Static(TERMS[5].0));
    /// A nonbonded (van der Waals or electrostatic) atom pair,
    /// `nonbonded_pair`.
    pub const NONBONDED_PAIR: Self = Self(Text::Static(TERMS[6].0));
    /// A term of an implicit solvent model, `solvation`.
    pub const SOLVATION: Self = Self(Text::Static(TERMS[7].0));

    /// Validates a key: the text of a well-known key or a namespaced custom
    /// key. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`KeyError`] for any other text.
    pub fn new(key: impl Into<Cow<'static, str>>) -> Result<Self, KeyError> {
        validate(key.into(), &TERMS, KeyKind::Term).map(Self)
    }

    /// A key from static text, checked at compile time when used in a
    /// `const` or `static`.
    ///
    /// # Panics
    ///
    /// If `key` is neither a well-known key's text nor a namespaced key; in
    /// a constant context this is a compile error. Use [`Self::new`] for
    /// text known only at run time.
    ///
    /// ```compile_fail
    /// use kekule_potentials::TermKey;
    ///
    /// static WALL: TermKey = TermKey::from_static("Test.wall");
    /// ```
    pub const fn from_static(key: &'static str) -> Self {
        if !is_valid(key, &TERMS) {
            panic!("the text is not a valid term key");
        }
        Self(Text::Static(key))
    }

    /// The key's text, such as `harmonic_bond` or `alpb.born_radius`.
    pub fn as_str(&self) -> &str {
        self.0.as_str()
    }
}

/// Byte-wise string equality usable in constant contexts.
const fn same_text(a: &str, b: &str) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.len() != b.len() {
        return false;
    }
    let mut index = 0;
    while index < a.len() {
        if a[index] != b[index] {
            return false;
        }
        index += 1;
    }
    true
}

/// Two or more `[a-z][a-z0-9_]*` segments joined by `.`, at most
/// [`MAX_KEY_LEN`] bytes.
const fn is_namespaced(key: &str) -> bool {
    let bytes = key.as_bytes();
    if bytes.len() > MAX_KEY_LEN {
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

/// The static text of the well-known key spelled `key`.
const fn known_text(key: &str, known: &[(&'static str, &'static str)]) -> Option<&'static str> {
    let mut index = 0;
    while index < known.len() {
        if same_text(key, known[index].0) {
            return Some(known[index].0);
        }
        index += 1;
    }
    None
}

const fn is_valid(key: &str, known: &[(&'static str, &'static str)]) -> bool {
    known_text(key, known).is_some() || is_namespaced(key)
}

/// Accepts a well-known key's text or a namespaced key.
fn validate(
    key: Cow<'static, str>,
    known: &[(&'static str, &'static str)],
    kind: KeyKind,
) -> Result<Text, KeyError> {
    if let Some(text) = known_text(&key, known) {
        return Ok(Text::Static(text));
    }
    if !is_namespaced(&key) {
        return Err(KeyError {
            text: key.into_owned(),
            kind,
        });
    }
    Ok(match key {
        Cow::Borrowed(text) => Text::Static(text),
        Cow::Owned(text) => Text::Shared(Arc::from(text)),
    })
}

/// Like [`validate`], allocating only for a valid custom key.
fn parse(
    key: &str,
    known: &[(&'static str, &'static str)],
    kind: KeyKind,
) -> Result<Text, KeyError> {
    if let Some(text) = known_text(key, known) {
        Ok(Text::Static(text))
    } else if is_namespaced(key) {
        Ok(Text::Shared(Arc::from(key)))
    } else {
        Err(KeyError {
            text: key.to_owned(),
            kind,
        })
    }
}

/// The display phrase of a well-known key.
fn phrase(key: &str, known: &[(&'static str, &'static str)]) -> Option<&'static str> {
    known
        .iter()
        .find(|(text, _)| *text == key)
        .map(|&(_, phrase)| phrase)
}

macro_rules! key_traits {
    ($key:ident, $known:ident, $kind:expr) => {
        impl PartialEq for $key {
            fn eq(&self, other: &Self) -> bool {
                self.as_str() == other.as_str()
            }
        }

        impl Eq for $key {}

        impl PartialOrd for $key {
            fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
                Some(self.cmp(other))
            }
        }

        /// Orders keys by their text.
        impl Ord for $key {
            fn cmp(&self, other: &Self) -> Ordering {
                self.as_str().cmp(other.as_str())
            }
        }

        impl Hash for $key {
            fn hash<H: Hasher>(&self, state: &mut H) {
                self.as_str().hash(state);
            }
        }

        impl fmt::Debug for $key {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.debug_tuple(stringify!($key))
                    .field(&self.as_str())
                    .finish()
            }
        }

        impl AsRef<str> for $key {
            fn as_ref(&self) -> &str {
                self.as_str()
            }
        }

        /// Parses the text that `as_str` returns; only a valid custom key
        /// allocates.
        impl FromStr for $key {
            type Err = KeyError;

            fn from_str(key: &str) -> Result<Self, KeyError> {
                parse(key, &$known, $kind).map(Self)
            }
        }

        impl TryFrom<&str> for $key {
            type Error = KeyError;

            fn try_from(key: &str) -> Result<Self, KeyError> {
                key.parse()
            }
        }
    };
}

key_traits!(ComponentKey, COMPONENTS, KeyKind::Component);
key_traits!(TermKey, TERMS, KeyKind::Term);

/// A well-known key displays as its lowercase noun phrase, such as `van der
/// Waals`, and a custom key as its quoted text, such as `"alpb.polar"`.
impl fmt::Display for ComponentKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match phrase(self.as_str(), &COMPONENTS) {
            Some(phrase) => f.pad(phrase),
            None => f.pad(&format!("\"{}\"", self.as_str())),
        }
    }
}

/// A well-known key displays as its lowercase noun phrase, such as `harmonic
/// bond`, and a custom key as its quoted text followed by `term`, such as
/// `"alpb.born_radius" term`.
impl fmt::Display for TermKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match phrase(self.as_str(), &TERMS) {
            Some(phrase) => f.pad(phrase),
            None => f.pad(&format!("\"{}\" term", self.as_str())),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum KeyKind {
    Component,
    Term,
}

/// Text that is not a valid [`ComponentKey`] or [`TermKey`].
///
/// A key is the text of a well-known constant, such as `van_der_waals`, or a
/// namespaced custom key: two or more `.`-separated segments of the form
/// `[a-z][a-z0-9_]*`, at most [`MAX_KEY_LEN`] bytes long. The message quotes
/// at most the first 64 characters of the text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KeyError {
    text: String,
    kind: KeyKind,
}

impl KeyError {
    /// The rejected text, whole.
    pub fn text(&self) -> &str {
        &self.text
    }
}

impl fmt::Display for KeyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let kind = match self.kind {
            KeyKind::Component => "component",
            KeyKind::Term => "term",
        };
        match self.text.char_indices().nth(QUOTED_CHARS) {
            Some((end, _)) => write!(f, "\"{}…\" is not a valid {kind} key.", &self.text[..end]),
            None => write!(f, "\"{}\" is not a valid {kind} key.", self.text),
        }
    }
}

impl std::error::Error for KeyError {}
