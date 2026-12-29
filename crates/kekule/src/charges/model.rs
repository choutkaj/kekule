//! The charge-model extension point and the values a model returns.

use std::any::Any;
use std::borrow::Cow;
use std::fmt;
use std::str::FromStr;
use std::sync::Arc;

use super::ChargeError;
use crate::properties::{NamespacedName, NamespacedNameError};
use crate::topology::Molecule;

/// A model that assigns partial charges to the atoms of one molecule.
///
/// This is an extension trait: crates outside Kekule implement it for their
/// models, and [`assign`](super::assign) runs any of them over a topology,
/// once per unique molecule.
///
/// # Contract
///
/// - [`Self::name`] names the model by a [`ChargeModelName`], the same for
///   the model's whole life. Its first segment is the package or model
///   family that owns it, such as `kekule.gasteiger` or `openff.nagl`. A
///   model whose name covers several, such as every NAGL model, also gives
///   its origins a [model ID](ChargeOrigin::with_model_id).
/// - [`Self::charge`] returns one charge per atom of the molecule, in e and
///   in the molecule's atom order ([`Molecule::atoms`]), and the
///   [`ChargeOrigin`] of them. It reads the molecule's graph and never
///   changes it; a model that needs a perceived or prepared copy makes one,
///   as [`perception::prepare`](crate::perception::prepare) does.
/// - The model does not need to check its result: Kekule checks the count,
///   finiteness, and the molecule's charge sum against its formal charge,
///   and fails rather than correct anything. A model that wants another sum
///   must correct it itself, before returning.
/// - The model reports its own failures as [`ChargeError::Model`], keeping
///   its error as the source, and does not panic. [`ChargeError::model`]
///   builds one; [`assign`](super::assign) adds the molecule.
///
/// # Known limit
///
/// Every molecule's charges must sum to its formal charge. A model that
/// transfers charge between molecules, such as machine-learned charges over
/// an ion pair, cannot be expressed.
pub trait ChargeModel {
    /// The model's name, such as `kekule.gasteiger`.
    fn name(&self) -> ChargeModelName;

    /// Computes the charges of `molecule`'s atoms; see the
    /// [contract](ChargeModel#contract).
    ///
    /// # Errors
    ///
    /// [`ChargeError::Model`] for any failure of the model.
    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChargeError>;
}

/// The error type a [`ChargeError::Model`] keeps as its source.
pub(crate) type ErrorSource = dyn std::error::Error + Send + Sync;

/// The charges a [`ChargeModel`] computed for one molecule, before Kekule
/// checks them.
#[derive(Debug, Clone)]
pub struct MoleculeCharges {
    pub(crate) charges: Vec<f64>,
    pub(crate) origin: ChargeOrigin,
}

impl MoleculeCharges {
    /// One charge per atom of the molecule, in its atom order, and where
    /// they came from.
    pub fn new(charges: Vec<f64>, origin: ChargeOrigin) -> Self {
        Self { charges, origin }
    }

    /// One charge per atom of the molecule, in its atom order.
    pub fn charges(&self) -> &[f64] {
        &self.charges
    }

    /// Where the charges came from.
    pub fn origin(&self) -> &ChargeOrigin {
        &self.origin
    }

    /// The charges and their origin.
    pub fn into_parts(self) -> (Vec<f64>, ChargeOrigin) {
        (self.charges, self.origin)
    }
}

/// The validated name of a [`ChargeModel`], such as `kekule.gasteiger`.
///
/// A name is a [`NamespacedName`]: two or more `.`-separated segments of the
/// form `[a-z][a-z0-9_]*`, at most 128 bytes long. Its first segment names
/// the package or model family that owns it; the `kekule.` namespace is
/// reserved for Kekule's own models by convention.
///
/// Names compare byte for byte, display quoted, and cloning one never
/// allocates.
///
/// ```
/// use kekule::charges::ChargeModelName;
///
/// let name = ChargeModelName::new("openff.nagl")?;
/// assert_eq!(name.as_str(), "openff.nagl");
/// assert_eq!(name.to_string(), "\"openff.nagl\"");
/// assert!(ChargeModelName::new("gasteiger").is_err());
///
/// const GASTEIGER: ChargeModelName = ChargeModelName::from_static("kekule.gasteiger");
/// assert_eq!(GASTEIGER.as_str(), "kekule.gasteiger");
/// # Ok::<(), kekule::properties::NamespacedNameError>(())
/// ```
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ChargeModelName(NamespacedName);

impl ChargeModelName {
    /// Validates a name. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`NamespacedNameError`] for text that is not a namespaced name.
    pub fn new(name: impl Into<Cow<'static, str>>) -> Result<Self, NamespacedNameError> {
        NamespacedName::new(name).map(Self)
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
    /// use kekule::charges::ChargeModelName;
    ///
    /// const BARE: ChargeModelName = ChargeModelName::from_static("gasteiger");
    /// ```
    pub const fn from_static(name: &'static str) -> Self {
        Self(NamespacedName::from_static(name))
    }

    /// The name's text, such as `kekule.gasteiger`.
    pub fn as_str(&self) -> &str {
        self.0.as_str()
    }

    /// The name as a [`NamespacedName`].
    pub fn as_namespaced(&self) -> &NamespacedName {
        &self.0
    }
}

impl fmt::Debug for ChargeModelName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("ChargeModelName")
            .field(&self.as_str())
            .finish()
    }
}

/// Writes the quoted text, such as `"kekule.gasteiger"`.
impl fmt::Display for ChargeModelName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl AsRef<str> for ChargeModelName {
    fn as_ref(&self) -> &str {
        self.as_str()
    }
}

/// Parses the text that [`ChargeModelName::as_str`] returns.
impl FromStr for ChargeModelName {
    type Err = NamespacedNameError;

    fn from_str(name: &str) -> Result<Self, NamespacedNameError> {
        name.parse().map(Self)
    }
}

/// Detail a charge model records with a [`ChargeOrigin`], such as the
/// options it ran with or the lookup entry it used.
///
/// This is an extension trait: a model implements it for its own detail type,
/// which a caller reads back with [`ChargeOrigin::detail`]. The type should be
/// cheap to clone into many origins, or is shared: an origin holds its detail
/// behind an `Arc`.
pub trait ChargeDetail: Any + fmt::Debug + Send + Sync {}

/// Where one molecule's charges came from: the model's name, the ID
/// of the specific model when the name covers several, and optionally detail
/// the model records.
///
/// Code that needs charges of one particular model compares the ID, or the
/// name of an origin without one, and needs no detail type of the crate that
/// computed them.
///
/// ```
/// use kekule::charges::{ChargeModelName, ChargeOrigin};
///
/// let nagl = ChargeModelName::from_static("openff.nagl");
/// let origin = ChargeOrigin::new(nagl).with_model_id("openff-gnn-am1bcc-1.0.0");
/// assert_eq!(origin.model().as_str(), "openff.nagl");
/// assert_eq!(origin.model_id(), Some("openff-gnn-am1bcc-1.0.0"));
/// ```
///
/// Cloning an origin shares its ID and detail.
#[derive(Debug, Clone)]
pub struct ChargeOrigin {
    model: ChargeModelName,
    model_id: Option<Arc<str>>,
    detail: Option<Arc<dyn ChargeDetail>>,
}

impl ChargeOrigin {
    /// Charges from the model `model`, without a model ID or detail.
    pub fn new(model: ChargeModelName) -> Self {
        Self {
            model,
            model_id: None,
            detail: None,
        }
    }

    /// Says which of the models that share the name assigned the charges,
    /// replacing any earlier ID.
    ///
    /// The ID identifies the model without its name, so it is a published
    /// release name such as `openff-gnn-am1bcc-1.0.0`, not a bare version
    /// such as `1.0.0`. Models that give different charges have different
    /// IDs. Kekule does not check it.
    #[must_use]
    pub fn with_model_id(mut self, model_id: impl Into<Arc<str>>) -> Self {
        self.model_id = Some(model_id.into());
        self
    }

    /// Adds the model's detail, replacing any earlier detail.
    #[must_use]
    pub fn with_detail(mut self, detail: impl ChargeDetail) -> Self {
        self.detail = Some(Arc::new(detail));
        self
    }

    /// The name of the model that assigned the charges.
    pub fn model(&self) -> &ChargeModelName {
        &self.model
    }

    /// Which of the models that share the name assigned the charges, or
    /// `None` if the name covers one model or the specific model is unknown.
    pub fn model_id(&self) -> Option<&str> {
        self.model_id.as_deref()
    }

    /// The model's detail, when it recorded detail of type `T`.
    pub fn detail<T: ChargeDetail>(&self) -> Option<&T> {
        let detail: &dyn Any = self.detail.as_deref()?;
        detail.downcast_ref()
    }
}
