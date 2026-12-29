//! The entity domains that property tables annotate.

use std::fmt;

/// A table of per-item properties: the items each row describes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PropertyDomain {
    /// Atoms of a topology.
    TopologyAtoms,
    /// Bonds of a topology.
    TopologyBonds,
    /// Hierarchy chains.
    Chains,
    /// Hierarchy residues.
    Residues,
    /// Atoms of a geometry.
    GeometryAtoms,
    /// Bonds of a geometry.
    GeometryBonds,
}

impl fmt::Display for PropertyDomain {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::TopologyAtoms => "topology atom",
            Self::TopologyBonds => "topology bond",
            Self::Chains => "chain",
            Self::Residues => "residue",
            Self::GeometryAtoms => "geometry atom",
            Self::GeometryBonds => "geometry bond",
        })
    }
}
