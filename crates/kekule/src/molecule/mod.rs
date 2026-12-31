//! Atoms, bonds, elements, and the represented and perceived chemistry they
//! carry.
//!
//! An [`Atom`] holds element, isotope, formal charge, [`AtomRadical`],
//! [`ImplicitHydrogens`], and atom map; a [`Bond`] joins two atoms with a
//! localized [`BondOrder`]. A [`Topology`](crate::topology::Topology) stores
//! them in flat columns addressed by [`AtomIndex`] and [`BondIndex`], and
//! its connected components are [`Molecule`](crate::topology::Molecule)
//! views. [`Element`] provides
//! element identity and reference data, including van der Waals radii
//! selected by [`VanDerWaalsRadiusSource`]; unknown symbols and atomic
//! numbers are reported as [`EditError`](crate::diagnostics::EditError).
//!
//! ```
//! use kekule::molecule::{BondOrder, Element};
//! use kekule::topology::{AtomIndex, BondIndex};
//!
//! let phenol = kekule::smiles::read("Oc1ccccc1", &Default::default())?.topology;
//! assert_eq!(phenol.atom_count(), 7);
//! assert_eq!(phenol.atom(AtomIndex::new(0)).unwrap().element(), Element::O);
//! assert_eq!(phenol.bond(BondIndex::new(0)).unwrap().order(), BondOrder::Single);
//! // Aromaticity is perceived state, not a represented bond order.
//! let perception = kekule::perception::Perception::of(&phenol)?;
//! assert_eq!(perception.atom_is_aromatic(AtomIndex::new(1)), Some(true));
//! assert_eq!(perception.implicit_hydrogens(&phenol, AtomIndex::new(0)), Some(1));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod atom_bond;
mod element;
mod element_reference;
pub(crate) mod valence_model;

pub(crate) use crate::topology::graph::Graph;
pub(crate) use crate::topology::validate_represented_stereo;
pub(crate) use crate::topology::{AtomIndex, BondIndex};
pub use atom_bond::{Atom, AtomRadical, Bond, BondOrder, ImplicitHydrogens};
pub use element::Element;
pub use element_reference::VanDerWaalsRadiusSource;

#[cfg(test)]
mod tests;
