//! Record-oriented SDF reading and writing.
//!
//! An SDF input is a sequence of independent records. [`read`] reads an
//! input of one record; [`records`] streams the records of a longer one, one
//! at a time, so a malformed record fails alone. Sibling records are never
//! merged into one structure or read as a structure set implicitly.
//!
//! [`structure_set`] reads the records' data fields as each geometry's own
//! properties, and [`write()`] writes a geometry's own properties as data
//! fields. SDF carries no types: text that reads as a number or a boolean
//! comes back as one. In a field of numbers, an empty value, `NaN`, `N/A`,
//! or `NA` is a missing value.
//!
//! ```
//! use kekule::math::Point3;
//! use kekule::structure::{Structure, Positions};
//! use kekule::{sdf, smiles};
//!
//! let water = smiles::read("O", &Default::default())?.topology;
//! let positions = Positions::from_angstrom(vec![Point3::new(0.0, 0.0, 0.0)])?;
//! let structure = Structure::new(water, positions)?;
//!
//! let (text, report) = sdf::write([&structure, &structure], Default::default())?;
//! assert!(report.is_empty());
//! let records = sdf::records(text.as_bytes(), &Default::default())
//!     .collect::<Result<Vec<_>, _>>()?;
//! assert_eq!(records.len(), 2);
//! assert_eq!(records[0].molfile.structure.atom_count(), 1);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// SDF: reading one record or a stream of records, structure sets from
// records, and writing.
pub(crate) mod document;
pub(crate) mod entry_points;
mod structure_set;
mod write;

pub(crate) use document::parse_data_items;
pub use document::{SdfDataField, SdfRead, SdfReadOptions, SdfRecords};
pub(crate) use structure_set::sdf_structure_set;
pub(crate) use write::{write_sdf, write_sdf_to};
pub use write::{SdfRecordSource, SdfWriteInput, SdfWriteOptions, SDF_ENERGY_FIELD};

pub use self::SDF_ENERGY_FIELD as ENERGY_FIELD;
pub use entry_points::read;
pub use entry_points::records;
pub use entry_points::structure_set;
pub use entry_points::write;
pub use entry_points::write_to; // TODO visibility
