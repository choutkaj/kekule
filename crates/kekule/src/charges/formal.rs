//! The formal-charge model.

use std::convert::Infallible;

use super::{
    ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem, ComputedCharges,
    DefinitionCharges,
};
use crate::units::{Quantity, ELEMENTARY_CHARGE};

/// The charge model `kekule.formal`: every atom's partial charge is its
/// formal charge.
///
/// Its charges sum to every instance's formal charge exactly, and its
/// origins carry no detail. It is a baseline, and the charges of a system
/// whose only charges are ions.
///
/// ```
/// use kekule::charges::{self, FormalCharges};
///
/// let topology = kekule::smiles::to_topology("[Na+].[Cl-]")?;
/// let charges = charges::assign(&FormalCharges, topology)?;
/// assert_eq!(charges.charges().value(), &[1.0, -1.0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FormalCharges;

impl FormalCharges {
    const NAME: ChargeModelName = ChargeModelName::from_static("kekule.formal");
}

impl ChargeModel for FormalCharges {
    fn name(&self) -> ChargeModelName {
        Self::NAME
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        ComputedCharges::per_definition(system.topology(), |definition| {
            let charges = definition
                .molecule()
                .atoms()
                .map(|(_, atom)| f64::from(atom.formal_charge()))
                .collect();
            Ok::<_, Infallible>(DefinitionCharges::new(
                Quantity::new(charges, ELEMENTARY_CHARGE),
                ChargeOrigin::new(Self::NAME),
            ))
        })
    }
}
