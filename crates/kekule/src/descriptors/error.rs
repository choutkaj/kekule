//! The one error of molecular descriptors.

use crate::molecule::{Element, UnknownHydrogenCount};
use crate::topology::AtomIndex;
#[cfg(doc)]
use crate::topology::Topology;
use std::error::Error;
use std::fmt;

/// A structured failure from molecular formula or mass calculation.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum MolecularDescriptorError {
    /// An atom's count is inferred and valence perception is not installed,
    /// as before [`Perception::of`](crate::perception::Perception::of) or after a chemical edit.
    UnknownHydrogenCount(UnknownHydrogenCount),
    /// No AME 2020 atomic mass is available for an asserted isotope label.
    UnknownIsotope {
        /// The labelled atom.
        atom: AtomIndex,
        /// The atom's element.
        element: Element,
        /// The asserted mass number.
        mass_number: u16,
    },
    /// CIAAW does not define an abridged standard atomic weight for an element.
    MissingStandardAtomicWeight {
        /// The atom of that element.
        atom: AtomIndex,
        /// The element without a standard atomic weight.
        element: Element,
    },
    /// CIAAW does not define a naturally occurring isotope for an element.
    MissingNaturalIsotope {
        /// The atom of that element.
        atom: AtomIndex,
        /// The element without a naturally occurring isotope.
        element: Element,
    },
    /// Formula count accumulation exceeded `u64`.
    CountOverflow {
        /// The element whose count overflowed.
        element: Element,
        /// The isotope label counted, or `None` for unlabelled atoms.
        mass_number: Option<u16>,
    },
    /// The calculated mass exceeded the finite range of `f64`.
    MassOverflow,
}

impl fmt::Display for MolecularDescriptorError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownHydrogenCount(error) => error.fmt(formatter),
            Self::UnknownIsotope {
                atom,
                element,
                mass_number,
            } => write!(
                formatter,
                "AME 2020 has no atomic mass for {mass_number}{element}, the isotope of {atom}."
            ),
            Self::MissingStandardAtomicWeight { atom, element } => write!(
                formatter,
                "CIAAW 2024 has no standard atomic weight for {element}, the element of {atom}."
            ),
            Self::MissingNaturalIsotope { atom, element } => write!(
                formatter,
                "CIAAW 2024 lists no naturally occurring isotope of {element}, the element of {atom}."
            ),
            Self::CountOverflow {
                element,
                mass_number,
            } => match mass_number {
                Some(mass_number) => write!(
                    formatter,
                    "The formula count of {mass_number}{element} is too large."
                ),
                None => write!(formatter, "The formula count of {element} is too large."),
            },
            Self::MassOverflow => formatter.write_str("The molecular mass is too large."),
        }
    }
}

impl Error for MolecularDescriptorError {}
