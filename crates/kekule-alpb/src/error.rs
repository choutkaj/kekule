//! Failures to read parameters or to prepare a potential.

use std::fmt;
use std::sync::Arc;

use kekule::molecule::AtomId;
use kekule::perception::PerceptionError;
use kekule::topology::{InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId};

use crate::kernels::lebedev;

/// A parameter file that cannot be read.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum AlpbParametersError {
    /// The text is not JSON, or has a missing, unknown or repeated field or
    /// one of the wrong type; see the source.
    Invalid {
        /// The line of the problem, from 1, or 0 where it has none.
        line: usize,
        /// The column of the problem, from 1, or 0 where it has none.
        column: usize,
        /// The reader's failure.
        source: Arc<dyn std::error::Error + Send + Sync>,
    },
    /// The file has another format than `alpb-ff/parameters`.
    UnsupportedFormat {
        /// The file's `format`.
        found: Box<str>,
    },
    /// The file has another version of the format.
    UnsupportedVersion {
        /// The file's `version`.
        found: u64,
        /// The version that this crate reads.
        supported: u64,
    },
    /// A text that must say something is empty.
    EmptyText {
        /// Its key in the file.
        key: Box<str>,
    },
    /// An atom type is not an element symbol with qualifiers of letters and
    /// digits after dots, such as `N.plus`.
    InvalidAtomType {
        /// The type's key in the file.
        key: Box<str>,
    },
    /// A value lies outside the range the model is defined for.
    OutOfRange {
        /// Its key in the file, such as `types.C.ar.born_radius_nm`. The key
        /// ends in the value's unit, if it has one.
        key: Box<str>,
        /// The value.
        value: f64,
        /// The least accepted value.
        minimum: f64,
        /// The greatest accepted value.
        maximum: f64,
    },
    /// No quadrature grid has the requested number of points.
    UnsupportedGrid {
        /// The file's `lebedev_points`.
        points: usize,
    },
}

impl fmt::Display for AlpbParametersError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid { line, column, .. } => write!(
                f,
                "Cannot read the ALPB parameters at line {line}, column {column}."
            ),
            Self::UnsupportedFormat { found } => write!(
                f,
                "The file has the format \"{found}\", not \"alpb-ff/parameters\"."
            ),
            Self::UnsupportedVersion { found, supported } => write!(
                f,
                "The ALPB parameters have version {found}. Only version {supported} is supported."
            ),
            Self::EmptyText { key } => {
                write!(f, "\"{key}\" is empty in the ALPB parameters.")
            }
            Self::InvalidAtomType { key } => write!(f, "\"{key}\" is not an ALPB atom type."),
            Self::OutOfRange {
                key,
                value,
                minimum,
                maximum,
            } => write!(
                f,
                "\"{key}\" is {value}. It must be between {minimum} and {maximum}."
            ),
            Self::UnsupportedGrid { points } => {
                write!(f, "No surface grid has {points} points. Use ")?;
                let [first @ .., last] = lebedev::SIZES;
                for (index, size) in first.iter().enumerate() {
                    let separator = if index == 0 { "" } else { ", " };
                    write!(f, "{separator}{size}")?;
                }
                write!(f, " or {last}.")
            }
        }
    }
}

impl std::error::Error for AlpbParametersError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Invalid { source, .. } => Some(source.as_ref()),
            _ => None,
        }
    }
}

/// An ALPB potential that cannot be prepared.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum AlpbError {
    /// The charges of a molecule instance come from another model than the
    /// one the parameters were fitted for, so energies would be wrong.
    ///
    /// Charge the topology with the parameters' model, or take the parameters
    /// of the charges' model, as
    /// [`AlpbParameters::for_charges`](crate::AlpbParameters::for_charges)
    /// does.
    /// [`AlpbOptions::with_any_charge_model`](crate::AlpbOptions::with_any_charge_model)
    /// accepts the charges anyway.
    ChargeModel {
        /// The first such instance.
        instance: MoleculeInstanceId,
        /// The model of its charges.
        charges: Box<str>,
        /// The charge model of the parameters.
        parameters: Box<str>,
    },
    /// No shipped parameter set is for the model that charged an instance.
    NoParameters {
        /// The instance that decided.
        instance: MoleculeInstanceId,
        /// The model of its charges.
        charge_model: Box<str>,
    },
    /// Perceiving a molecule definition failed; see the source.
    Perception {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The perception failure.
        source: Box<PerceptionError>,
    },
    /// Atoms have implicit hydrogens. The model needs every hydrogen as an
    /// atom with coordinates.
    ImplicitHydrogens {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The atoms with implicit hydrogens, in ID order.
        atoms: Box<[AtomId]>,
    },
    /// The parameter set lacks a value for an atom's type, and for the types
    /// it falls back to.
    MissingParameter {
        /// The first such atom.
        atom: InstanceAtomId,
        /// Its atom type.
        atom_type: Box<str>,
        /// The missing value's key in a parameter file.
        key: &'static str,
    },
}

impl fmt::Display for AlpbError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ChargeModel {
                instance,
                charges,
                parameters,
            } => write!(
                f,
                "The charges of {instance} come from \"{charges}\", but the ALPB parameters are \
                 for \"{parameters}\"."
            ),
            Self::NoParameters {
                instance,
                charge_model,
            } => write!(
                f,
                "There are no ALPB parameters for \"{charge_model}\", the charge model of \
                 {instance}."
            ),
            Self::Perception { definition, .. } => write!(f, "Cannot perceive {definition}."),
            Self::ImplicitHydrogens { definition, atoms } => {
                match atoms.as_ref() {
                    [atom] => write!(f, "Atom {} of {definition} has", atom.index())?,
                    atoms => write!(f, "{} atoms of {definition} have", atoms.len())?,
                }
                f.write_str(" implicit hydrogens. Add them as explicit atoms.")
            }
            Self::MissingParameter {
                atom,
                atom_type,
                key,
            } => write!(
                f,
                "The ALPB parameters have no \"{key}\" for {atom}, which has the type \
                 \"{atom_type}\"."
            ),
        }
    }
}

impl std::error::Error for AlpbError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception { source, .. } => Some(source.as_ref()),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests;
