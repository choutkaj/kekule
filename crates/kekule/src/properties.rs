//! Unified scalar and columnar annotations for canonical Kekule objects.
//!
//! Property scope follows the object that owns it, and each scope has its own
//! type: definition-invariant annotations are
//! [`MoleculeProperties`](crate::molecule::MoleculeProperties) of a
//! [`crate::molecule::Molecule`], system annotations are
//! [`TopologyProperties`](crate::topology::TopologyProperties) of a
//! [`crate::topology::Topology`], and coordinate-dependent annotations are
//! [`GeometryProperties`](crate::structure::GeometryProperties) of a [`crate::structure::Structure`], geometry,
//! or trajectory frame. Each scope holds [`OwnerProperties`] plus one
//! [`PropertyTable`] per entity domain, addressed by that domain's identifier
//! ([`PropertyRow`]).
//!
//! Owners hand out read access through `properties()` and length-preserving
//! mutable access through `properties_mut()`. Row counts are fixed by the
//! owner and can never be changed through a property guard. Every table,
//! published or draft, is written through one guard, [`PropertyTableMut`],
//! addressed by a [`TableRow`]: an identifier, or the editing handle of a
//! topology or structure draft.
//!
//! Properties are annotations, not represented graph chemistry. Changing a
//! generic property does not change molecular identity or trigger chemical
//! perception.
//!
//! Every column of a table has one type, and a real column one storage
//! [`PropertyUnit`]; [`PropertyValue::Real`] values written to it are
//! converted to that unit, which must be of the same [`PropertyUnitKind`].
//! Columns whose cells are all missing are removed rather than stored.
//!
//! # Example
//!
//! ```
//! use kekule::topology::AtomIndex;
//! use kekule::properties::{PropertyKey, PropertyUnit, PropertyValue};
//!
//! let mut molecule = kekule::smiles::to_molecules("CO")?.remove(0);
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
mod period;
mod raw_table;
pub(crate) mod rows;
mod table;
mod table_rows;
mod unit;
mod value;

pub use column::PropertyColumn;
pub use domain::PropertyDomain;
pub use error::PropertyError;
pub use key::{PropertyKey, MAX_PROPERTY_KEY_LEN};
pub use name::{NamespacedName, NamespacedNameError};
pub use owner::OwnerProperties;
pub use period::Period;
use raw_table::validate_value_for_column;
pub(crate) use raw_table::RawPropertyTable;
pub(crate) use rows::{HandleSlots, LiveRows, RowLiveness};
pub(crate) use table::live_column;
pub use table::{PropertyTable, PropertyTableMut};
pub(crate) use table_rows::property_row;
pub(crate) use table_rows::property_rows;
pub use table_rows::{PropertyRow, TableRow};
pub use unit::{PropertyUnit, PropertyUnitKind};
pub use value::{PropertyValue, PropertyValueRef};

#[cfg(test)]
mod tests;
