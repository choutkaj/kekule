//! The failures of molecular descriptors, as [`ChemistryError`]s.

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::molecule::Element;
use kekule_core::topology::AtomIndex;

/// AME 2020 has no atomic mass for the isotope `mass_number` of `atom`.
pub(super) fn unknown_isotope(
    atom: AtomIndex,
    element: Element,
    mass_number: u16,
) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::UnknownIsotope {
            atom,
            element,
            mass_number,
        },
        format!("AME 2020 has no atomic mass for {mass_number}{element}, the isotope of {atom}."),
    )
}

/// CIAAW defines no standard atomic weight for the element of `atom`.
pub(super) fn missing_standard_atomic_weight(atom: AtomIndex, element: Element) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::MissingStandardAtomicWeight { atom, element },
        format!("CIAAW 2024 has no standard atomic weight for {element}, the element of {atom}."),
    )
}

/// CIAAW defines no naturally occurring isotope of the element of `atom`.
pub(super) fn missing_natural_isotope(atom: AtomIndex, element: Element) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::MissingNaturalIsotope { atom, element },
        format!(
            "CIAAW 2024 lists no naturally occurring isotope of {element}, the element of {atom}."
        ),
    )
}

/// A formula count of `element`, of the isotope `mass_number` if any,
/// exceeded `u64`.
pub(super) fn count_overflow(element: Element, mass_number: Option<u16>) -> ChemistryError {
    let message = match mass_number {
        Some(mass_number) => format!("The formula count of {mass_number}{element} is too large."),
        None => format!("The formula count of {element} is too large."),
    };
    ChemistryError::new(
        ChemistryErrorKind::CountOverflow {
            element,
            mass_number,
        },
        message,
    )
}

/// The calculated mass exceeded the finite range of `f64`.
pub(super) fn mass_overflow() -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::MassOverflow,
        "The molecular mass is too large.",
    )
}
