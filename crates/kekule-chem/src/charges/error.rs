//! Failures to assign partial charges, as [`ChemistryError`]s.

use super::ChargeModelName;
use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use crate::perception::{atom_list, implicit_hydrogens_message};
use kekule_core::topology::AtomIndex;
use kekule_core::units::Charge;

impl ChemistryError {
    /// A charge model's failure that names no molecule, keeping `error` as
    /// the source; [`assign`](super::assign) adds the molecule. A
    /// [`ChargeModel`](super::ChargeModel) reports its own failures so.
    ///
    /// ```
    /// use kekule::diagnostics::{ChemistryError, ChemistryErrorKind};
    ///
    /// let error = ChemistryError::charge_model(std::io::Error::other("The solver diverged."));
    /// assert_eq!(error.to_string(), "Cannot assign the charges.");
    /// assert_eq!(error.kind(), &ChemistryErrorKind::ChargeModel { molecule: None });
    /// ```
    pub fn charge_model(error: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::new(
            ChemistryErrorKind::ChargeModel { molecule: None },
            "Cannot assign the charges.",
        )
        .with_source(error)
    }

    /// The same failure, naming `molecule` when it is a charge model's
    /// failure that names none.
    pub(crate) fn of_molecule(self, molecule: usize) -> Self {
        match self.kind() {
            ChemistryErrorKind::ChargeModel { molecule: None } => self.rewritten(
                ChemistryErrorKind::ChargeModel {
                    molecule: Some(molecule),
                },
                format!("Cannot assign charges to molecule {molecule}."),
            ),
            _ => self,
        }
    }
}

/// A charge model failed on `molecule`, keeping `error` as the source.
pub(crate) fn model_failure(
    molecule: usize,
    error: impl std::error::Error + Send + Sync + 'static,
) -> ChemistryError {
    ChemistryError::charge_model(error).of_molecule(molecule)
}

/// The charge of `atom` is not finite.
pub(crate) fn non_finite(atom: AtomIndex) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::NonFiniteCharge(atom),
        format!("The charge of {atom} is not finite."),
    )
}

/// The charges of `molecule` sum to `sum`, not to its `formal` charge.
pub(crate) fn sum_mismatch(molecule: usize, sum: Charge, formal: i64) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::ChargeSum {
            molecule,
            sum,
            formal,
        },
        format!(
            "The charges of molecule {molecule} sum to {:.6} e, not to its formal charge \
             {formal} e.",
            sum.as_e()
        ),
    )
}

/// `atoms`, by topology index, have no row in `model`'s parameter table.
pub(crate) fn unparameterized(model: ChargeModelName, atoms: Box<[AtomIndex]>) -> ChemistryError {
    let message = unparameterized_message(&model, &atoms);
    ChemistryError::new(
        ChemistryErrorKind::Unparameterized { model, atoms },
        message,
    )
}

/// The message of atoms without parameters in `model`.
pub(crate) fn unparameterized_message(model: &ChargeModelName, atoms: &[AtomIndex]) -> String {
    let verb = if atoms.len() == 1 { "has" } else { "have" };
    format!(
        "{} {verb} no parameters in the charge model {model}.",
        atom_list(atoms)
    )
}

/// `atoms` have implicit hydrogens, which the model does not charge.
pub(crate) fn implicit_hydrogens(atoms: Box<[AtomIndex]>) -> ChemistryError {
    let message = implicit_hydrogens_message(&atoms);
    ChemistryError::new(ChemistryErrorKind::ImplicitHydrogens(atoms), message)
}

/// The molecule's energy has no minimum.
pub(crate) fn no_minimum() -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::NoMinimum,
        "The molecule has no equilibrium charges.",
    )
}
