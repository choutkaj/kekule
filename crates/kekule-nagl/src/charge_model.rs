//! [`NaglModel`] as a [`ChargeModel`] of Kekule's charge contract, and the
//! origin detail of its charges.
use kekule::charges::{
    ChargeDetail, ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem,
    ComputedCharges, DefinitionCharges,
};

use crate::{ModelIdentity, NaglCharges, NaglModel, NaglSource};

/// The name of every NAGL model's charges.
const NAME: ChargeModelName = ChargeModelName::from_static("openff.nagl");

/// Where NAGL charges came from: the model and the path of the model that
/// supplied them.
///
/// Every [`ChargeOrigin`] named `openff.nagl` carries one as its detail,
/// whether [`kekule::charges::assign`] ran a [`NaglModel`] or an OpenFF
/// parameterization charged the molecule. [`ChargeOrigin::from`] makes that
/// origin, whose [model ID](ChargeOrigin::model_id) is the model's file name
/// without `.pt`, the name OpenFF releases it under. The ID leaves out the
/// checkpoint's SHA-256, which [`Self::model`] has.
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
/// assert_eq!(detail.model(), &model);
/// assert_eq!(detail.source(), &NaglSource::Inference);
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NaglOrigin {
    model: ModelIdentity,
    source: NaglSource,
}

impl NaglOrigin {
    /// Charges that `model` supplied by the path `source`.
    pub fn new(model: ModelIdentity, source: NaglSource) -> Self {
        Self { model, source }
    }

    /// The model that supplied the charges.
    pub fn model(&self) -> &ModelIdentity {
        &self.model
    }

    /// Which path of the model supplied the charges.
    pub fn source(&self) -> &NaglSource {
        &self.source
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

/// Charges each molecule definition once with [`NaglModel::assign_charges`].
///
/// The model is named `openff.nagl`, needs no coordinates, and gives each
/// instance the [`ChargeOrigin`] of its definition's [`NaglOrigin`].
/// A definition the model cannot charge fails as [`ChargeError::Model`]
/// naming it, with the [`crate::NaglError`] as the source.
impl ChargeModel for NaglModel {
    fn name(&self) -> ChargeModelName {
        NAME
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        ComputedCharges::per_definition(system.topology(), |definition| {
            let assigned = self.assign_charges(definition.molecule())?;
            let origin = ChargeOrigin::from(assigned.origin());
            Ok::<_, crate::NaglError>(DefinitionCharges::new(
                assigned.charges.into_value(),
                origin,
            ))
        })
    }
}
