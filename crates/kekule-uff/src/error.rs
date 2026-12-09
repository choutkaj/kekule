//! The one error type of UFF parameterization.
use std::fmt;

use kekule::molecule::{AtomId, MoleculePublicationError};
use kekule::perception::PerceptionError;
use kekule::topology::MoleculeDefinitionId;

/// Why a bond cannot be parameterized.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum UnsupportedBond {
    /// A zero-order bond, which UFF has no bond-stretch term for.
    ZeroOrder,
    /// A dative bond that does not join exactly one metal, so its acceptor is
    /// unknown.
    DativeWithoutMetal,
    /// A bond order this version of the crate does not know, from a newer
    /// `kekule`.
    UnknownOrder,
}

/// An atom typing could not match to a row of the UFF parameter table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UntypedAtom {
    pub(crate) atom: AtomId,
    pub(crate) label: Box<str>,
}

impl UntypedAtom {
    /// The atom, by its ID in the molecule definition.
    pub const fn atom(&self) -> AtomId {
        self.atom
    }

    /// The label typing built for the atom, such as `S_5+4`, which the
    /// parameter table does not contain.
    pub fn label(&self) -> &str {
        &self.label
    }
}

/// A UFF parameterization failure.
///
/// Every failure names the molecule definition it occurred in; atoms are
/// named by their IDs in that definition, shared by all its instances.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum UffError {
    /// Perceiving the definition's valence, rings, aromaticity or conjugation
    /// failed; see the source.
    Perception {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The perception failure.
        source: Box<PerceptionError>,
    },
    /// Normalizing the definition's charge-separated groups, such as a nitro
    /// group drawn with five bonds to nitrogen, produced a molecule that
    /// cannot be published; see the source.
    Normalization {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The publication failure.
        source: Box<MoleculePublicationError>,
    },
    /// Atoms have implicit hydrogens. UFF needs every hydrogen as an atom with
    /// coordinates; add them with `Molecule::add_hydrogens` or
    /// `Topology::add_hydrogens`.
    ImplicitHydrogens {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The atoms with implicit hydrogens, in ID order.
        atoms: Box<[AtomId]>,
    },
    /// A bond cannot be parameterized.
    UnsupportedBond {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The bond's atoms.
        atoms: [AtomId; 2],
        /// Why the bond is unsupported.
        reason: UnsupportedBond,
    },
    /// Atoms have no UFF atom type, as for elements or oxidation states the
    /// parameter table does not cover.
    UntypedAtoms {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
        /// The atoms without a type, in ID order.
        atoms: Box<[UntypedAtom]>,
    },
}

impl UffError {
    pub(crate) fn perception(definition: MoleculeDefinitionId, source: PerceptionError) -> Self {
        Self::Perception {
            definition,
            source: Box::new(source),
        }
    }

    pub(crate) fn normalization(
        definition: MoleculeDefinitionId,
        source: MoleculePublicationError,
    ) -> Self {
        Self::Normalization {
            definition,
            source: Box::new(source),
        }
    }

    /// The molecule definition the failure occurred in.
    pub const fn definition(&self) -> MoleculeDefinitionId {
        match self {
            Self::Perception { definition, .. }
            | Self::Normalization { definition, .. }
            | Self::ImplicitHydrogens { definition, .. }
            | Self::UnsupportedBond { definition, .. }
            | Self::UntypedAtoms { definition, .. } => *definition,
        }
    }
}

/// `atom 3`, or `atoms 3, 5 and 7`.
fn atom_list(atoms: impl ExactSizeIterator<Item = AtomId>) -> String {
    let ids: Vec<String> = atoms.map(|atom| atom.index().to_string()).collect();
    match ids.as_slice() {
        [] => "no atoms".to_owned(),
        [one] => format!("atom {one}"),
        [rest @ .., last] => format!("atoms {} and {last}", rest.join(", ")),
    }
}

/// `"a"`, or `"a", "b" and "c"`.
fn quoted_list<'a>(items: impl ExactSizeIterator<Item = &'a str>) -> String {
    let items: Vec<String> = items.map(|item| format!("\"{item}\"")).collect();
    match items.as_slice() {
        [] => String::new(),
        [one] => one.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

fn capitalized(text: &str) -> String {
    let mut characters = text.chars();
    match characters.next() {
        Some(first) => first.to_uppercase().chain(characters).collect(),
        None => String::new(),
    }
}

impl fmt::Display for UffError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Perception { definition, .. } => {
                write!(f, "Cannot perceive {definition}.")
            }
            Self::Normalization { definition, .. } => {
                write!(
                    f,
                    "Cannot normalize the charge-separated groups of {definition}."
                )
            }
            Self::ImplicitHydrogens { definition, atoms } => write!(
                f,
                "{} of {definition} {} implicit hydrogens. Add them as explicit atoms.",
                capitalized(&atom_list(atoms.iter().copied())),
                if atoms.len() == 1 { "has" } else { "have" },
            ),
            Self::UnsupportedBond {
                definition,
                atoms: [a, b],
                reason,
            } => match reason {
                UnsupportedBond::ZeroOrder => write!(
                    f,
                    "The bond between atoms {} and {} of {definition} has order zero.",
                    a.index(),
                    b.index()
                ),
                UnsupportedBond::DativeWithoutMetal => write!(
                    f,
                    "The dative bond between atoms {} and {} of {definition} does not join \
                     exactly one metal.",
                    a.index(),
                    b.index()
                ),
                UnsupportedBond::UnknownOrder => write!(
                    f,
                    "The bond between atoms {} and {} of {definition} has an unsupported order.",
                    a.index(),
                    b.index()
                ),
            },
            Self::UntypedAtoms { definition, atoms } => write!(
                f,
                "{} of {definition} {} no UFF atom type for {}.",
                capitalized(&atom_list(atoms.iter().map(UntypedAtom::atom))),
                if atoms.len() == 1 { "has" } else { "have" },
                quoted_list(atoms.iter().map(UntypedAtom::label)),
            ),
        }
    }
}

impl std::error::Error for UffError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception { source, .. } => Some(source.as_ref()),
            Self::Normalization { source, .. } => Some(source.as_ref()),
            _ => None,
        }
    }
}
