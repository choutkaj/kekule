//! SDF: reading one record or a stream of records, structure sets from
//! records, and writing.

pub(crate) mod document;
pub(crate) mod entry_points;
mod structure_set;
mod write;

pub(in crate::io) use document::parse_data_items;
pub use document::{SdfDataField, SdfRead, SdfReadOptions, SdfRecords};
pub(crate) use structure_set::sdf_structure_set;
pub(crate) use write::{write_sdf, write_sdf_to};
pub use write::{SdfRecordSource, SdfWriteInput, SdfWriteOptions, SDF_ENERGY_FIELD};
