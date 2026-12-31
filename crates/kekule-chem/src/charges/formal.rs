//! The formal-charge model.

use super::{ChargeModel, ChargeModelName, ChargeOrigin, MoleculeCharges};
use crate::diagnostics::ChemistryError;
use kekule_core::topology::Molecule;

/// The charge model `kekule.formal`: every atom's partial charge is its
/// formal charge.
///
/// Its charges sum to each molecule's formal charge exactly, and its origins
/// carry no detail.
///
/// ```
/// use kekule::charges::{self, FormalCharges};
///
/// let topology = kekule::smiles::read("[Na+].[Cl-]", &Default::default())?.topology;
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

    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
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
