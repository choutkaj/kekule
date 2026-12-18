//! Open, validated names of energy components and energy terms.

use std::borrow::Cow;
use std::fmt;
use std::str::FromStr;

/// The longest key, in bytes, that [`ComponentKey::new`] and [`TermKey::new`]
/// accept.
pub const MAX_KEY_LEN: usize = 128;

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
/// Keys compare byte for byte. The constants cannot be `match` patterns;
/// compare with `==`:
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
/// # Ok::<(), kekule_potentials::KeyError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ComponentKey(Cow<'static, str>);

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
/// # Ok::<(), kekule_potentials::KeyError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TermKey(Cow<'static, str>);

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
    pub const BONDS: Self = Self::known(COMPONENTS[0].0);
    /// Angle-bend energy, `angles`.
    pub const ANGLES: Self = Self::known(COMPONENTS[1].0);
    /// Proper torsion energy, `proper_torsions`.
    pub const PROPER_TORSIONS: Self = Self::known(COMPONENTS[2].0);
    /// Improper torsion (or out-of-plane) energy, `improper_torsions`.
    pub const IMPROPER_TORSIONS: Self = Self::known(COMPONENTS[3].0);
    /// Van der Waals (dispersion and repulsion) energy, `van_der_waals`.
    pub const VAN_DER_WAALS: Self = Self::known(COMPONENTS[4].0);
    /// Electrostatic energy, `electrostatics`.
    pub const ELECTROSTATICS: Self = Self::known(COMPONENTS[5].0);
    /// Solvation free energy of an implicit solvent model, `solvation`.
    pub const SOLVATION: Self = Self::known(COMPONENTS[6].0);

    const fn known(key: &'static str) -> Self {
        Self(Cow::Borrowed(key))
    }

    /// Validates a key: the text of a well-known key or a namespaced custom
    /// key. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`KeyError`] for any other text.
    pub fn new(key: impl Into<Cow<'static, str>>) -> Result<Self, KeyError> {
        validate(key.into(), &COMPONENTS).map(Self)
    }

    /// The key's text, such as `van_der_waals` or `alpb.polar`.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl TermKey {
    /// A harmonic bond stretch, `harmonic_bond`.
    pub const HARMONIC_BOND: Self = Self::known(TERMS[0].0);
    /// A harmonic angle bend, `harmonic_angle`.
    pub const HARMONIC_ANGLE: Self = Self::known(TERMS[1].0);
    /// An angle bend expanded in cosines of the angle, as in UFF,
    /// `cosine_angle`.
    pub const COSINE_ANGLE: Self = Self::known(TERMS[2].0);
    /// A proper torsion, `proper_torsion`.
    pub const PROPER_TORSION: Self = Self::known(TERMS[3].0);
    /// An improper torsion, `improper_torsion`.
    pub const IMPROPER_TORSION: Self = Self::known(TERMS[4].0);
    /// An inversion (out-of-plane) term, as in UFF, `inversion`.
    pub const INVERSION: Self = Self::known(TERMS[5].0);
    /// A nonbonded (van der Waals or electrostatic) atom pair,
    /// `nonbonded_pair`.
    pub const NONBONDED_PAIR: Self = Self::known(TERMS[6].0);
    /// A term of an implicit solvent model, `solvation`.
    pub const SOLVATION: Self = Self::known(TERMS[7].0);

    const fn known(key: &'static str) -> Self {
        Self(Cow::Borrowed(key))
    }

    /// Validates a key: the text of a well-known key or a namespaced custom
    /// key. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`KeyError`] for any other text.
    pub fn new(key: impl Into<Cow<'static, str>>) -> Result<Self, KeyError> {
        validate(key.into(), &TERMS).map(Self)
    }

    /// The key's text, such as `harmonic_bond` or `alpb.born_radius`.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

/// Accepts a well-known key's text or a namespaced key.
fn validate(
    key: Cow<'static, str>,
    known: &[(&'static str, &'static str)],
) -> Result<Cow<'static, str>, KeyError> {
    if let Some(&(text, _)) = known.iter().find(|(text, _)| *text == key) {
        // Share the constant's text instead of keeping an owned copy.
        return Ok(Cow::Borrowed(text));
    }
    let namespaced = key.len() <= MAX_KEY_LEN
        && key.split('.').count() >= 2
        && key.split('.').all(|segment| {
            let mut bytes = segment.bytes();
            bytes.next().is_some_and(|b| b.is_ascii_lowercase())
                && bytes.all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_')
        });
    if namespaced {
        Ok(key)
    } else {
        Err(KeyError(key.into_owned()))
    }
}

/// The display phrase of a well-known key.
fn phrase(key: &str, known: &[(&'static str, &'static str)]) -> Option<&'static str> {
    known
        .iter()
        .find(|(text, _)| *text == key)
        .map(|&(_, phrase)| phrase)
}

/// A well-known key displays as its lowercase noun phrase, such as `van der
/// Waals`, and a custom key as its quoted text, such as `"alpb.polar"`.
impl fmt::Display for ComponentKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match phrase(&self.0, &COMPONENTS) {
            Some(phrase) => f.pad(phrase),
            None => f.pad(&format!("\"{}\"", self.0)),
        }
    }
}

/// A well-known key displays as its lowercase noun phrase, such as `harmonic
/// bond`, and a custom key as its quoted text followed by `term`, such as
/// `"alpb.born_radius" term`.
impl fmt::Display for TermKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match phrase(&self.0, &TERMS) {
            Some(phrase) => f.pad(phrase),
            None => f.pad(&format!("\"{}\" term", self.0)),
        }
    }
}

impl AsRef<str> for ComponentKey {
    fn as_ref(&self) -> &str {
        &self.0
    }
}

impl AsRef<str> for TermKey {
    fn as_ref(&self) -> &str {
        &self.0
    }
}

/// Parses the text [`ComponentKey::as_str`] returns.
impl FromStr for ComponentKey {
    type Err = KeyError;

    fn from_str(key: &str) -> Result<Self, KeyError> {
        Self::new(key.to_owned())
    }
}

/// Parses the text [`TermKey::as_str`] returns.
impl FromStr for TermKey {
    type Err = KeyError;

    fn from_str(key: &str) -> Result<Self, KeyError> {
        Self::new(key.to_owned())
    }
}

impl TryFrom<&str> for ComponentKey {
    type Error = KeyError;

    fn try_from(key: &str) -> Result<Self, KeyError> {
        key.parse()
    }
}

impl TryFrom<&str> for TermKey {
    type Error = KeyError;

    fn try_from(key: &str) -> Result<Self, KeyError> {
        key.parse()
    }
}

/// Text that is not a valid [`ComponentKey`] or [`TermKey`].
///
/// A key is the text of a well-known constant, such as `van_der_waals`, or a
/// namespaced custom key: two or more `.`-separated segments of the form
/// `[a-z][a-z0-9_]*`, at most [`MAX_KEY_LEN`] bytes long.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KeyError(String);

impl KeyError {
    /// The rejected text.
    pub fn text(&self) -> &str {
        &self.0
    }
}

impl fmt::Display for KeyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "\"{}\" is not a valid key.", self.0)
    }
}

impl std::error::Error for KeyError {}
