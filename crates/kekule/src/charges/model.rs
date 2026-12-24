//! The charge-model extension point and the values a model returns.

use std::any::Any;
use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::str::FromStr;
use std::sync::Arc;

use super::{ChargeError, ChargeModelNameError};
use crate::diagnostics::{Countable, LengthMismatch};
use crate::structure::StructureView;
use crate::topology::{MoleculeDefinition, Topology};
use crate::units::{Quantity, CANONICAL_CHARGE_UNIT};

/// A model that assigns partial charges to the atoms of a topology.
///
/// This is an extension trait: crates outside Kekule implement it for their
/// models, and [`assign`](super::assign) and
/// [`assign_for_structure`](super::assign_for_structure) run any of them.
///
/// # Contract
///
/// - [`Self::name`] names the model by a [`ChargeModelName`], the same for
///   the model's whole life. Its first segment is the package or model
///   family that owns it, such as `kekule.gasteiger` or `openff.nagl`. A
///   model whose name covers several, such as every NAGL model, also gives
///   its origins a [model ID](ChargeOrigin::with_model_id).
/// - [`Self::requires_geometry`] is `true` for a model that reads
///   coordinates. Kekule then calls it only through
///   [`assign_for_structure`](super::assign_for_structure), whose
///   [`ChargeSystem::structure`] is always `Some`; [`assign`](super::assign)
///   fails with [`ChargeError::GeometryRequired`] before calling it.
/// - [`Self::compute`] returns one charge per atom of
///   [`ChargeSystem::topology`] in dense atom order, in any unit of charge,
///   and one [`ChargeOrigin`] per molecule instance in instance order.
///   [`ComputedCharges::per_definition`] builds both for a model that charges
///   each reusable definition on its own.
/// - The model does not need to check its result: Kekule checks the unit,
///   the count, finiteness, the origins, and every instance's charge sum
///   against its formal charge, and fails rather than correct anything. A
///   model that wants another sum must correct it itself, before returning.
/// - The model reports its own failures as [`ChargeError::Model`], keeping
///   its error as the source, and does not panic.
///   [`ChargeError::model`] builds one that names no definition.
///
/// # Known limit
///
/// Every molecule instance's charges must sum to that instance's formal
/// charge. A model that transfers charge between molecules, such as
/// machine-learned charges over an ion pair, fails with [`ChargeError::Sum`]
/// unless it gives each instance an integer total. [`Qeq`](super::Qeq)
/// equilibrates each instance on its own.
pub trait ChargeModel {
    /// The model's name, such as `kekule.gasteiger`.
    fn name(&self) -> ChargeModelName;

    /// Whether the model reads coordinates; `false` unless overridden.
    fn requires_geometry(&self) -> bool {
        false
    }

    /// Computes the charges of `system`'s atoms; see the
    /// [contract](ChargeModel#contract).
    ///
    /// # Errors
    ///
    /// [`ChargeError::Model`] for any failure of the model.
    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError>;
}

/// What a [`ChargeModel`] charges: one topology, and the geometry when the
/// charges are assigned for a structure.
#[derive(Debug, Clone, Copy)]
pub struct ChargeSystem<'a> {
    topology: &'a Arc<Topology>,
    structure: Option<StructureView<'a>>,
}

impl<'a> ChargeSystem<'a> {
    pub(crate) const fn new(
        topology: &'a Arc<Topology>,
        structure: Option<StructureView<'a>>,
    ) -> Self {
        Self {
            topology,
            structure,
        }
    }

    /// The topology whose atoms are charged.
    pub fn topology(&self) -> &'a Topology {
        self.topology
    }

    /// A shared handle to the topology.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(self.topology)
    }

    /// The structure being charged, bound to [`Self::topology`], or `None`
    /// when charges are assigned to a topology alone.
    pub const fn structure(&self) -> Option<StructureView<'a>> {
        self.structure
    }
}

/// The charges a [`ChargeModel`] computed, before Kekule checks them.
#[derive(Debug, Clone)]
pub struct ComputedCharges {
    pub(crate) charges: Quantity<Vec<f64>>,
    pub(crate) origins: Vec<ChargeOrigin>,
}

impl ComputedCharges {
    /// One charge per topology atom in dense atom order, and one origin per
    /// molecule instance in instance order.
    pub fn new(charges: Quantity<Vec<f64>>, origins: Vec<ChargeOrigin>) -> Self {
        Self { charges, origins }
    }

    /// Charges each molecule definition of `topology` once with `charge`,
    /// and gives every instance its definition's charges and origin.
    ///
    /// `charge` is called once per definition, in definition order, and
    /// returns the definition's charges in its atom ID order. Instances need
    /// not be contiguous in dense atom order: each atom takes its place by its
    /// dense index.
    ///
    /// # Errors
    ///
    /// [`ChargeError::Model`] naming the definition when `charge` fails, with
    /// its error as the source, or when it returns charges that are not
    /// charges or not one per atom of the definition, with a
    /// [`UnitError`](crate::units::UnitError) or [`LengthMismatch`] as the
    /// source.
    pub fn per_definition<E>(
        topology: &Topology,
        mut charge: impl FnMut(&MoleculeDefinition) -> Result<DefinitionCharges, E>,
    ) -> Result<Self, ChargeError>
    where
        E: std::error::Error + Send + Sync + 'static,
    {
        let model =
            |definition: &MoleculeDefinition, source: Arc<ErrorSource>| ChargeError::Model {
                definition: Some(definition.id()),
                source,
            };
        let mut definitions = Vec::with_capacity(topology.definition_count());
        for definition in topology.definitions() {
            let charges = charge(definition).map_err(|e| model(definition, Arc::new(e)))?;
            let values = charges
                .charges
                .into_unit(CANONICAL_CHARGE_UNIT)
                .map_err(|e| model(definition, Arc::new(e)))?
                .into_value();
            let atoms = definition.molecule().atom_count();
            if values.len() != atoms {
                let mismatch = LengthMismatch::new(Countable::PartialCharge, atoms, values.len());
                return Err(model(definition, Arc::new(mismatch)));
            }
            definitions.push((values, charges.origin));
        }
        let mut values = vec![0.0; topology.atom_count()];
        for (index, atom) in topology.atom_ids().iter().enumerate() {
            let instance = topology
                .instance(atom.instance())
                .expect("topology atoms belong to its instances");
            values[index] = definitions[instance.definition_id().index()].0[atom.atom().index()];
        }
        let origins = topology
            .instances()
            .map(|instance| definitions[instance.definition_id().index()].1.clone())
            .collect();
        Ok(Self {
            charges: Quantity::new(values, CANONICAL_CHARGE_UNIT),
            origins,
        })
    }
}

/// The error type a [`ChargeError::Model`] keeps as its source.
pub(crate) type ErrorSource = dyn std::error::Error + Send + Sync;

/// One molecule definition's charges, which
/// [`ComputedCharges::per_definition`] gives each of its instances.
#[derive(Debug, Clone)]
pub struct DefinitionCharges {
    charges: Quantity<Vec<f64>>,
    origin: ChargeOrigin,
}

impl DefinitionCharges {
    /// One charge per atom of the definition, in atom ID order, and where
    /// they came from.
    pub fn new(charges: Quantity<Vec<f64>>, origin: ChargeOrigin) -> Self {
        Self { charges, origin }
    }
}

/// The longest [`ChargeModelName`], in bytes.
const MAX_NAME_LEN: usize = 128;

/// The validated name of a [`ChargeModel`], such as `kekule.gasteiger`.
///
/// A name is two or more `.`-separated segments of the form
/// `[a-z][a-z0-9_]*`, at most 128 bytes long. Its first segment names the
/// package or model family that owns it; the `kekule.` namespace is reserved
/// for Kekule's own models by convention. These are the rules of the
/// component keys of `kekule-potentials`.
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
/// # Ok::<(), kekule::charges::ChargeModelNameError>(())
/// ```
#[derive(Clone)]
pub struct ChargeModelName(Text);

/// A name's text: static, or shared so that clones do not allocate.
#[derive(Clone)]
enum Text {
    Static(&'static str),
    Shared(Arc<str>),
}

impl ChargeModelName {
    /// Validates a name. A `&'static str` is stored without allocating.
    ///
    /// # Errors
    ///
    /// [`ChargeModelNameError`] for text that is not a namespaced name.
    pub fn new(name: impl Into<Cow<'static, str>>) -> Result<Self, ChargeModelNameError> {
        let name = name.into();
        if !is_namespaced(&name) {
            return Err(ChargeModelNameError::new(name.into_owned()));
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
    /// use kekule::charges::ChargeModelName;
    ///
    /// const BARE: ChargeModelName = ChargeModelName::from_static("gasteiger");
    /// ```
    pub const fn from_static(name: &'static str) -> Self {
        if !is_namespaced(name) {
            panic!("the text is not a valid charge model name");
        }
        Self(Text::Static(name))
    }

    /// The name's text, such as `kekule.gasteiger`.
    pub fn as_str(&self) -> &str {
        match &self.0 {
            Text::Static(text) => text,
            Text::Shared(text) => text,
        }
    }
}

/// Two or more `[a-z][a-z0-9_]*` segments joined by `.`, at most
/// [`MAX_NAME_LEN`] bytes.
const fn is_namespaced(name: &str) -> bool {
    let bytes = name.as_bytes();
    if bytes.len() > MAX_NAME_LEN {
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

impl PartialEq for ChargeModelName {
    fn eq(&self, other: &Self) -> bool {
        self.as_str() == other.as_str()
    }
}

impl Eq for ChargeModelName {}

impl PartialOrd for ChargeModelName {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Orders names by their text.
impl Ord for ChargeModelName {
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_str().cmp(other.as_str())
    }
}

impl Hash for ChargeModelName {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_str().hash(state);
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
        f.pad(&format!("\"{}\"", self.as_str()))
    }
}

impl AsRef<str> for ChargeModelName {
    fn as_ref(&self) -> &str {
        self.as_str()
    }
}

/// Parses the text that [`ChargeModelName::as_str`] returns.
impl FromStr for ChargeModelName {
    type Err = ChargeModelNameError;

    fn from_str(name: &str) -> Result<Self, ChargeModelNameError> {
        Self::new(name.to_owned())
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

/// Where one molecule instance's charges came from: the model's name, the ID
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
