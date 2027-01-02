//! [`NaglModel`] as a [`ChargeModel`] of Kekule's charge contract, and the
//! origin detail of its charges.
use kekule_chem::charges::{
    ChargeDetail, ChargeModel, ChargeModelName, ChargeOrigin, MoleculeCharges,
};
use kekule_chem::diagnostics::ChemistryError;
use kekule_core::topology::Molecule;

use crate::{ModelIdentity, NaglCharges, NaglModel, NaglSource};

/// The name of every NAGL model's charges.
const NAME: ChargeModelName = ChargeModelName::from_static("openff.nagl");

/// Where NAGL charges came from: the model and the path of the model that
/// supplied them.
///
/// Every [`ChargeOrigin`] named `openff.nagl` carries one as its detail,
/// whether [`kekule::charges::assign`](kekule_chem::charges::assign) ran a
/// [`NaglModel`] or an OpenFF parameterization charged the molecule.
/// [`ChargeOrigin::from`] makes that origin, whose [model
/// ID](ChargeOrigin::model_id) is the model's file name without `.pt`, the name
/// OpenFF releases it under. The ID leaves out the checkpoint's SHA-256, which
/// [`Self::model`] has.
///
/// ```
/// use kekule::charges::ChargeOrigin;
/// use kekule_nagl::{ModelIdentity, NaglOrigin, NaglSource};
///
/// let model = ModelIdentity::new("model.pt".into(), "ab".repeat(32)).unwrap();
/// let origin = ChargeOrigin::from(NaglOrigin::new(model.clone(), NaglSource::Inference));
/// assert_eq!(origin.model().as_str(), "openff.nagl");
/// assert_eq!(origin.model_id(), Some("model"));
/// let detail = origin.detail::<NaglOrigin>().unwrap();
/// assert_eq!(detail.model, model);
/// assert_eq!(detail.source, NaglSource::Inference);
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NaglOrigin {
    /// The model that supplied the charges.
    pub model: ModelIdentity,
    /// Which path of the model supplied the charges.
    pub source: NaglSource,
}

impl NaglOrigin {
    /// Charges that `model` supplied by the path `source`.
    pub fn new(model: ModelIdentity, source: NaglSource) -> Self {
        Self { model, source }
    }
}

impl ChargeDetail for NaglOrigin {}

/// An origin named `openff.nagl`, with the model's file name without `.pt` as
/// its model ID and the NAGL origin as its detail.
impl From<NaglOrigin> for ChargeOrigin {
    fn from(origin: NaglOrigin) -> Self {
        let file = origin.model.model_file();
        let id = file.strip_suffix(".pt").unwrap_or(file);
        ChargeOrigin::new(NAME)
            .with_model_id(id)
            .with_detail(origin)
    }
}

impl NaglCharges {
    /// Where the charges came from, as the detail of their [`ChargeOrigin`].
    pub fn origin(&self) -> NaglOrigin {
        NaglOrigin::new(self.model.clone(), self.source.clone())
    }
}

/// Charges a molecule with [`NaglModel::assign_charges`].
///
/// The model is named `openff.nagl`, needs no coordinates, and gives the
/// molecule the [`ChargeOrigin`] of its [`NaglOrigin`].
/// [`kekule::charges::assign`](kekule_chem::charges::assign) charges each
/// unique molecule once. A molecule the model cannot charge fails as a
/// [`ChemistryError`] of kind
/// [`ChargeModel`](kekule_chem::diagnostics::ChemistryErrorKind::ChargeModel)
/// naming it, with the [`crate::NaglError`] as the source.
impl ChargeModel for NaglModel {
    fn name(&self) -> ChargeModelName {
        NAME
    }

    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
        let assigned = self
            .assign_charges(molecule)
            .map_err(ChemistryError::charge_model)?;
        let origin = ChargeOrigin::from(assigned.origin());
        Ok(MoleculeCharges::new(assigned.charges, origin))
    }
}
