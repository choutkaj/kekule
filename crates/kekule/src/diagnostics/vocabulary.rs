//! The terms of single formats that structured error details name.
use std::fmt;

#[cfg(doc)]
use crate::{
    clustering::Clustering,
    macromolecular::{SourcedStructure, SourcedStructureSet},
    mmcif::MmcifWriteErrorKind,
    molecule::Molecule,
    native::StructureSetDescription,
    statistics::Weights,
    structure::{Structure, StructureSet},
    topology::Topology,
};

/// The kind of an mmCIF entity, the `_entity.type` of a structural instance.
///
/// Matching of source values is case-insensitive.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum EntityKind {
    /// `polymer`: a polypeptide or polynucleotide chain.
    Polymer,
    /// `branched`: a branched oligosaccharide.
    Branched,
    /// `non-polymer`: a ligand, ion, or other small molecule.
    NonPolymer,
    /// `water`.
    Water,
    /// Any other `_entity.type` value, as written in the source.
    Other(String),
}

/// Writes the `_entity.type` value, such as `non-polymer`.
impl fmt::Display for EntityKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Polymer => "polymer",
            Self::Branched => "branched",
            Self::NonPolymer => "non-polymer",
            Self::Water => "water",
            Self::Other(value) => value,
        })
    }
}

/// The part of an mmCIF block that its coordinate models share, named by
/// [`MmcifWriteErrorKind::IncompatibleGeometry`].
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MmcifSharedCategory {
    /// The `_entity` representation.
    Entities,
    /// The `_struct_asym` representation.
    StructuralAsymmetry,
    /// The `_struct_conn` and `_chem_comp_bond` representation.
    Connectivity,
    /// The `_atom_site` identity columns.
    AtomSites,
}

impl fmt::Display for MmcifSharedCategory {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Entities => "entity representation",
            Self::StructuralAsymmetry => "structural asymmetry representation",
            Self::Connectivity => "connectivity representation",
            Self::AtomSites => "atom-site representation",
        })
    }
}

/// The kind of object a native input holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NativeKind {
    /// A [`Molecule`].
    Molecule,
    /// A [`Topology`].
    Topology,
    /// A [`Structure`].
    Structure,
    /// A [`Structure`] with its source's provenance, a
    /// [`SourcedStructure`].
    SourcedStructure,
    /// A [`StructureSet`], with its geometries or with only their number
    /// ([`StructureSetDescription`]).
    StructureSet,
    /// A [`StructureSet`] with one provenance per geometry, a
    /// [`SourcedStructureSet`].
    SourcedStructureSet,
    /// The [`Weights`] of a structure set's geometries.
    Weights,
    /// A [`Clustering`] of a structure set's geometries.
    Clustering,
}

impl fmt::Display for NativeKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Molecule => "molecule",
            Self::Topology => "topology",
            Self::Structure => "structure",
            Self::SourcedStructure => "structure with provenance",
            Self::StructureSet => "structure set",
            Self::SourcedStructureSet => "structure set with provenance",
            Self::Weights => "weights",
            Self::Clustering => "clustering",
        })
    }
}
