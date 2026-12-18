//! [`NaglModel`] as a [`ChargeModel`] of Kekule's charge contract.
use kekule::charges::{
    ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem, ComputedCharges,
    DefinitionCharges,
};

use crate::NaglModel;

/// The name of every NAGL model's charges.
const NAME: ChargeModelName = ChargeModelName::from_static("openff.nagl");

/// Charges each molecule definition once with [`NaglModel::assign_charges`].
///
/// The model is named `openff.nagl`, needs no coordinates, and gives each
/// instance an origin whose detail is the [`crate::NaglSource`] of its
/// definition. A definition the model cannot charge fails as
/// [`ChargeError::Model`] naming it, with the [`crate::NaglError`] as the
/// source.
impl ChargeModel for NaglModel {
    fn name(&self) -> ChargeModelName {
        NAME
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        ComputedCharges::per_definition(system.topology(), |definition| {
            let assigned = self.assign_charges(definition.molecule())?;
            Ok::<_, crate::NaglError>(DefinitionCharges::new(
                assigned.charges,
                ChargeOrigin::new(NAME).with_detail(assigned.source),
            ))
        })
    }
}
