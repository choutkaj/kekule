//! The mmCIF values of entity kinds, `_entity.type`, and of polymer types,
//! `_entity_poly.type`.
use crate::provenance::{EntityKind, EntityPolymerType};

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
}

impl EntityPolymerType {
    pub(super) fn from_mmcif(value: &str) -> Self {
        match value.to_ascii_lowercase().as_str() {
            "polypeptide(l)" => Self::PolypeptideL,
            "polypeptide(d)" => Self::PolypeptideD,
            "polydeoxyribonucleotide" => Self::Polydeoxyribonucleotide,
            "polyribonucleotide" => Self::Polyribonucleotide,
            "polydeoxyribonucleotide/polyribonucleotide hybrid" => Self::NucleotideHybrid,
            "peptide nucleic acid" => Self::PeptideNucleicAcid,
            "cyclic-pseudo-peptide" => Self::CyclicPseudoPeptide,
            "polysaccharide(d)" => Self::PolysaccharideD,
            "polysaccharide(l)" => Self::PolysaccharideL,
            _ => Self::Other(value.to_owned()),
        }
    }
}
