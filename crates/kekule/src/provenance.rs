//! What the source of a structure states beyond the structure itself.
//!
//! Reading an mmCIF block or a PDB entry gives a structure and its
//! [`StructureProvenance`]: the block and coordinate model it was read from,
//! each atom's source identity, metal coordination between residues, the
//! crystal and links to its symmetry mates, polymer entities with their
//! sequences, and [biological assemblies](crate::assembly). Writers state it
//! again, the [native format](crate::native) stores it with the structure as
//! a [`SourcedStructure`], and [`StructureProvenance::follow_edit`] keeps it
//! for an edited structure. It holds facts of the source, not how well
//! reading went.

mod atoms;
mod connections;
mod entities;
mod follow_edit;
mod sourced;
mod structure;

pub use atoms::{AtomProvenance, InstanceProvenance};
pub use connections::{CoordinationProvenance, SymmetryLink};
pub use entities::{
    EntityKind, EntityMonomer, EntityPolymerType, PolymerEntity, PolymerEntityInstance,
    SequencePosition, SequenceSource,
};
pub use sourced::{SourcedStructure, SourcedStructureError, SourcedStructureSet};
pub use structure::StructureProvenance;
