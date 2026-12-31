//! Atomic and molecular masses.
use crate::perception::{Perceived, Perception};
use kekule_core::topology::Topology;

use super::data::{exact_isotope_mass, most_abundant_isotope, standard_atomic_weight};
use super::error::{
    mass_overflow, missing_natural_isotope, missing_standard_atomic_weight, unknown_isotope,
};
use super::visit_constituents;
use crate::diagnostics::ChemistryError;
use kekule_core::molecule::Element;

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
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch) when `perception` was computed for another
/// topology. Otherwise:
///
/// [`UnknownHydrogenCount`](crate::diagnostics::ChemistryErrorKind::UnknownHydrogenCount) for an inferred count
/// whose valence the perception lacks,
/// [`UnknownIsotope`](crate::diagnostics::ChemistryErrorKind::UnknownIsotope) for an
/// isotope label without an AME 2020 mass,
/// [`MissingStandardAtomicWeight`](crate::diagnostics::ChemistryErrorKind::MissingStandardAtomicWeight) for an
/// unlabeled element without a standard atomic weight, and
/// [`MassOverflow`](crate::diagnostics::ChemistryErrorKind::MassOverflow) when the mass is not finite.
pub fn average_mass(topology: &Topology, perception: &Perception) -> Result<f64, ChemistryError> {
    let molecule = Perceived::paired(topology, perception)?;
    molecular_mass(molecule, MassKind::Average)
}

/// Calculates the monoisotopic molecular mass in daltons, every hydrogen included.
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch) when `perception` was computed for another
/// topology. Otherwise:
///
/// [`UnknownHydrogenCount`](crate::diagnostics::ChemistryErrorKind::UnknownHydrogenCount) for an inferred count
/// whose valence the perception lacks,
/// [`UnknownIsotope`](crate::diagnostics::ChemistryErrorKind::UnknownIsotope) for an
/// isotope label without an AME 2020 mass,
/// [`MissingNaturalIsotope`](crate::diagnostics::ChemistryErrorKind::MissingNaturalIsotope) for an
/// unlabeled element without a naturally occurring isotope, and
/// [`MassOverflow`](crate::diagnostics::ChemistryErrorKind::MassOverflow) when the mass is not finite.
pub fn monoisotopic_mass(
    topology: &Topology,
    perception: &Perception,
) -> Result<f64, ChemistryError> {
    let molecule = Perceived::paired(topology, perception)?;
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
) -> Result<f64, ChemistryError> {
    let mut mass = 0.0;
    visit_constituents(molecule, |atom, element, isotope, count| {
        let constituent_mass = match (kind, isotope) {
            (_, Some(mass_number)) => exact_isotope_mass(element, mass_number)
                .ok_or_else(|| unknown_isotope(atom, element, mass_number))?,
            (MassKind::Average, None) => standard_atomic_weight(element)
                .ok_or_else(|| missing_standard_atomic_weight(atom, element))?,
            (MassKind::Monoisotopic, None) => {
                let mass_number = most_abundant_isotope(element)
                    .ok_or_else(|| missing_natural_isotope(atom, element))?;
                exact_isotope_mass(element, mass_number)
                    .ok_or_else(|| unknown_isotope(atom, element, mass_number))?
            }
        };
        mass += constituent_mass * count as f64;
        Ok(())
    })?;
    mass -= molecule.formal_charge() as f64 * super::data::ELECTRON_MASS_DA;
    if !mass.is_finite() {
        return Err(mass_overflow());
    }
    Ok(mass)
}
