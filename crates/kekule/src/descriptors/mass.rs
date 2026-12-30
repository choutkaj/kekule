//! Atomic and molecular masses.
use crate::molecule::Perceived;

use super::data::{exact_isotope_mass, most_abundant_isotope, standard_atomic_weight};
use super::{visit_constituents, MolecularDescriptorError};
use crate::molecule::Element;

/// Neutral atomic mass in daltons: the standard atomic weight of an unlabeled
/// element, or the AME 2020 mass of a labeled isotope. Excludes implicit
/// hydrogens and electron corrections for formal charge.
///
/// `None` when the element has no standard atomic weight (unlabeled) or the
/// isotope has no AME 2020 mass (labeled).
pub fn atomic_mass(element: Element, isotope: Option<u16>) -> Option<f64> {
    match isotope {
        Some(number) => super::data::exact_isotope_mass(element, number),
        None => super::data::standard_atomic_weight(element),
    }
}

/// Calculates the average molecular mass in daltons, every hydrogen included.
///
/// # Errors
///
/// [`MolecularDescriptorError::UnknownHydrogenCount`] for an inferred count
/// whose valence the perception lacks,
/// [`MolecularDescriptorError::UnknownIsotope`] for an
/// isotope label without an AME 2020 mass,
/// [`MolecularDescriptorError::MissingStandardAtomicWeight`] for an
/// unlabeled element without a standard atomic weight, and
/// [`MolecularDescriptorError::MassOverflow`] when the mass is not finite.
pub fn average_mass(molecule: Perceived<'_>) -> Result<f64, MolecularDescriptorError> {
    molecular_mass(molecule, MassKind::Average)
}

/// Calculates the monoisotopic molecular mass in daltons, every hydrogen included.
///
/// # Errors
///
/// [`MolecularDescriptorError::UnknownHydrogenCount`] for an inferred count
/// whose valence the perception lacks,
/// [`MolecularDescriptorError::UnknownIsotope`] for an
/// isotope label without an AME 2020 mass,
/// [`MolecularDescriptorError::MissingNaturalIsotope`] for an
/// unlabeled element without a naturally occurring isotope, and
/// [`MolecularDescriptorError::MassOverflow`] when the mass is not finite.
pub fn monoisotopic_mass(molecule: Perceived<'_>) -> Result<f64, MolecularDescriptorError> {
    molecular_mass(molecule, MassKind::Monoisotopic)
}

#[derive(Debug, Clone, Copy)]
pub(super) enum MassKind {
    Average,
    Monoisotopic,
}

pub(super) fn molecular_mass(
    molecule: Perceived<'_>,
    kind: MassKind,
) -> Result<f64, MolecularDescriptorError> {
    let mut mass = 0.0;
    visit_constituents(molecule, |atom, element, isotope, count| {
        let constituent_mass = match (kind, isotope) {
            (_, Some(mass_number)) => exact_isotope_mass(element, mass_number).ok_or(
                MolecularDescriptorError::UnknownIsotope {
                    atom,
                    element,
                    mass_number,
                },
            )?,
            (MassKind::Average, None) => standard_atomic_weight(element)
                .ok_or(MolecularDescriptorError::MissingStandardAtomicWeight { atom, element })?,
            (MassKind::Monoisotopic, None) => {
                let mass_number = most_abundant_isotope(element)
                    .ok_or(MolecularDescriptorError::MissingNaturalIsotope { atom, element })?;
                exact_isotope_mass(element, mass_number).ok_or(
                    MolecularDescriptorError::UnknownIsotope {
                        atom,
                        element,
                        mass_number,
                    },
                )?
            }
        };
        mass += constituent_mass * count as f64;
        Ok(())
    })?;
    mass -= molecule.formal_charge() as f64 * super::data::ELECTRON_MASS_DA;
    if !mass.is_finite() {
        return Err(MolecularDescriptorError::MassOverflow);
    }
    Ok(mass)
}
