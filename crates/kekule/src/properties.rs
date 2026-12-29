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
//! geometry scalar key at one type and unit across its geometries.
//!
//! Owners hand out reads through `properties()` and writes through
//! `properties_mut()`, whose guards never change a row count. Every column
//! has one type, and a real column one [`PropertyUnit`]: real values written
//! to it are converted to that unit, which must be of the same
//! [`PropertyUnitKind`]. Columns whose cells are all missing are not stored.
//!
//! # Example
//!
//! ```
//! use kekule::topology::AtomIndex;
//! use kekule::properties::{PropertyKey, PropertyUnit, PropertyValue};
//!
//! let mut molecule = kekule::smiles::to_topology("CO")?;
//! let charge = PropertyKey::new("partial_charge")?;
//! let oxygen = AtomIndex::new(1);
//! molecule.properties_mut().atoms_mut().set_value(
//!     charge.clone(),
//!     oxygen,
//!     Some(PropertyValue::real(-0.5, PropertyUnit::ElementaryCharge)?),
//! )?;
//!
//! let atoms = molecule.properties().atoms();
//! assert_eq!(atoms.len(), 2);
//! assert_eq!(
//!     atoms.value(&charge, oxygen)?,
//!     Some(PropertyValue::Real { value: -0.5, unit: PropertyUnit::ElementaryCharge }),
//! );
//! assert_eq!(atoms.value(&charge, AtomIndex::new(0))?, None);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`NamespacedName`] names the members of open vocabularies that packages
//! outside Kekule extend, such as charge models and energy components.

mod column;
mod domain;
mod error;
mod key;
mod name;
mod owner;
pub(crate) mod rows;
mod table;
mod unit;
mod value;

pub use column::PropertyColumn;
pub use domain::PropertyDomain;
pub use error::PropertyError;
pub use key::{PropertyKey, MAX_PROPERTY_KEY_LEN};
pub use name::{NamespacedName, NamespacedNameError};
pub use owner::OwnerProperties;
pub(crate) use rows::property_rows;
pub use rows::PropertyRow;
pub use table::{PropertyTable, PropertyTableMut};
pub use unit::{PropertyUnit, PropertyUnitKind};
pub use value::{PropertyValue, PropertyValueRef};

#[cfg(test)]
mod tests;
