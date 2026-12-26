//! The kind of an mmCIF entity.
use std::fmt;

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

impl EntityKind {
    pub(super) fn from_mmcif(value: &str) -> Self {
        match value.to_ascii_lowercase().as_str() {
            "polymer" => Self::Polymer,
            "branched" => Self::Branched,
            "non-polymer" => Self::NonPolymer,
            "water" => Self::Water,
            _ => Self::Other(value.to_owned()),
        }
    }

    pub(super) fn is_macro(&self) -> bool {
        matches!(self, Self::Polymer | Self::Branched)
    }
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
