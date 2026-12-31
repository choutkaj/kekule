//! Charge provenance: library charges, and the declared NAGL model.
use kekule_chem::charges::{ChargeDetail, ChargeModelName, ChargeOrigin};

/// The detail of an origin named `openff.library`: the LibraryCharges rules
/// that charged one molecule completely.
///
/// ```
/// use kekule::smiles;
/// use kekule_mm::openff::{ChargeMethod, ForceField, LibraryCharges};
///
/// let rosemary = ForceField::rosemary()?;
/// let sodium = smiles::read("[Na+]", &Default::default())?.topology;
/// let parameters = rosemary.parameterize(sodium, ChargeMethod::LibraryOnly)?;
/// let origin = &parameters.charge_origins()[0];
/// assert_eq!(origin.model().as_str(), "openff.library");
/// assert_eq!(origin.detail::<LibraryCharges>().unwrap().parameter_ids().len(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LibraryCharges {
    parameter_ids: Vec<String>,
}

impl LibraryCharges {
    /// The distinct IDs of the LibraryCharge rules that supplied the charges,
    /// sorted; a rule without an `id` contributes an empty string.
    pub fn parameter_ids(&self) -> &[String] {
        &self.parameter_ids
    }
}

impl ChargeDetail for LibraryCharges {}

/// Library charges, as an origin's model name.
const LIBRARY: ChargeModelName = ChargeModelName::from_static("openff.library");

/// NAGL charges, as an origin's model name.
pub(crate) const NAGL: ChargeModelName = ChargeModelName::from_static("openff.nagl");

impl LibraryCharges {
    /// The origin of charges from the rules `parameter_ids`, sorted and
    /// without repeats: named `openff.library`, without a model ID, since
    /// the rules do not say which force field they belong to.
    pub(crate) fn origin(parameter_ids: Vec<String>) -> ChargeOrigin {
        ChargeOrigin::new(LIBRARY).with_detail(Self { parameter_ids })
    }
}

/// The NAGL model an OFFXML NAGLCharges handler declares.
///
/// Parameterization with a model whose charges are named `openff.nagl`
/// checks their [model ID](ChargeOrigin::model_id) against
/// [`Self::model_id`].
///
/// ```
/// use kekule_mm::openff::ForceField;
///
/// let declared = ForceField::rosemary()?.charge_model().unwrap().clone();
/// assert_eq!(declared.model_id(), "openff-gnn-am1bcc-1.0.0");
/// assert_eq!(declared.model_file(), "openff-gnn-am1bcc-1.0.0.pt");
/// assert_eq!(declared.checkpoint_sha256().len(), 64);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DeclaredChargeModel {
    model_file: String,
    checkpoint_sha256: String,
}

impl DeclaredChargeModel {
    /// A nonempty model file name and a 64-digit hexadecimal SHA-256, stored
    /// in lowercase, or `None`.
    pub(crate) fn new(model_file: String, checkpoint_sha256: String) -> Option<Self> {
        let valid = !model_file.trim().is_empty()
            && checkpoint_sha256.len() == 64
            && checkpoint_sha256.bytes().all(|b| b.is_ascii_hexdigit());
        valid.then(|| Self {
            model_file,
            checkpoint_sha256: checkpoint_sha256.to_ascii_lowercase(),
        })
    }

    /// The model checkpoint's file name, never blank.
    pub fn model_file(&self) -> &str {
        &self.model_file
    }

    /// The original checkpoint's SHA-256 as 64 lowercase hexadecimal digits.
    pub fn checkpoint_sha256(&self) -> &str {
        &self.checkpoint_sha256
    }

    /// The model's ID, as `kekule-nagl` gives it to the origins of its
    /// charges: the file name without `.pt`.
    pub fn model_id(&self) -> &str {
        let file = self.model_file.as_str();
        file.strip_suffix(".pt").unwrap_or(file)
    }
}

/// Partial charges for one molecule with their provenance.
#[derive(Debug, Clone)]
pub(crate) struct ChargeAssignment {
    /// The charges in e.
    pub(crate) charges: Vec<f64>,
    pub(crate) origin: ChargeOrigin,
}
