//! The formal-charge model.

use super::{ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, MoleculeCharges};
use crate::topology::Molecule;

/// The charge model `kekule.formal`: every atom's partial charge is its
/// formal charge.
///
/// Its charges sum to every molecule's formal charge exactly, and its
/// origins carry no detail. It is a baseline, and the charges of a system
/// whose only charges are ions.
///
/// ```
/// use kekule::charges::{self, FormalCharges};
///
/// let topology = kekule::smiles::to_topology("[Na+].[Cl-]")?;
/// let charges = charges::assign(&FormalCharges, topology)?;
/// assert_eq!(charges.charges(), &[1.0, -1.0]);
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

    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChargeError> {
        let topology = molecule.topology();
        let charges = molecule
            .atoms()
            .iter()
            .map(|&atom| {
                f64::from(
                    topology
                        .atom(atom)
                        .expect("molecule atoms are live")
                        .formal_charge(),
                )
            })
            .collect();
        Ok(MoleculeCharges::new(charges, ChargeOrigin::new(Self::NAME)))
    }
}
