//! Properties: annotations that never define identity, layout, or perception.
//!
//! There is one table type, [`PropertyTable`], with one row per entity of the
//! domain its row identifier ([`PropertyRow`]) names, and one scalar map,
//! [`OwnerProperties`]. A [`Topology`](crate::topology::Topology) has atom,
//! bond, residue, and chain tables and scalars
//! ([`TopologyProperties`](crate::topology::TopologyProperties)); a
//! [`Geometry`](crate::structure::Geometry) has an atom table and scalars
//! ([`GeometryProperties`](crate::structure::GeometryProperties)); a
//! [`StructureSet`](crate::structure::StructureSet) has scalars and keeps each
//! geometry scalar key at one type across its geometries.
//!
//! A key is a plain string, which core never validates; a format that cannot
//! carry a key fails when it writes it. Owners hand out reads through
//! `properties()` and writes through `properties_mut()`, whose guards never
//! change a row count. Every column has one type. Real values carry no unit
//! object: the documentation of a key states its unit. Columns whose cells
//! are all missing are not stored.
//!
//! # Example
//!
//! ```
//! use kekule::topology::AtomIndex;
//! use kekule::properties::PropertyValue;
//!
//! let mut molecule = kekule::smiles::read("CO", &Default::default())?.topology;
//! // The partial charge of each atom, in e.
//! let oxygen = AtomIndex::new(1);
//! molecule.properties_mut().atoms_mut().set_value(
//!     "partial_charge",
//!     oxygen,
//!     Some(PropertyValue::real(-0.5)?),
//! )?;
//!
//! let atoms = molecule.properties().atoms();
//! assert_eq!(atoms.len(), 2);
//! assert_eq!(atoms.value("partial_charge", oxygen)?, Some(PropertyValue::Real(-0.5)));
//! assert_eq!(atoms.value("partial_charge", AtomIndex::new(0))?, None);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`NamespacedName`] names the members of open vocabularies that packages
//! outside Kekule extend, such as charge models and energy components.

mod column;
mod domain;
mod error;
mod name;
mod owner;
pub(crate) mod rows;
mod table;
mod value;

pub use column::PropertyColumn;
pub use domain::PropertyDomain;
pub use name::NamespacedName;
pub use owner::OwnerProperties;
pub(crate) use rows::property_rows;
pub use rows::PropertyRow;
pub use table::{PropertyTable, PropertyTableMut};
pub use value::{PropertyValue, PropertyValueRef};

#[cfg(test)]
mod tests;
