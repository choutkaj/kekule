//! Molecule and residue classes, and how a class was assigned.

#[cfg(doc)]
use super::{edit, Topology};
/// Broad intrinsic classification of one reusable topology molecule definition.
///
/// The class is inferred when a [`Topology`] is published, may use hierarchy
/// context, and is shared by every instance of the definition. It is distinct
/// from contextual roles such as ligand or receptor and from format-specific
/// categories such as mmCIF entity kinds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum MoleculeClass {
    /// A polypeptide.
    Protein,
    /// A DNA polymer.
    Dna,
    /// An RNA polymer.
    Rna,
    /// A saccharide or polysaccharide.
    Carbohydrate,
    /// A water molecule.
    Water,
    /// A free ion.
    Ion,
    /// Any other recognized small molecule, such as a ligand or solvent.
    SmallMolecule,
    /// Unclassified, or classified with conflicting strong evidence.
    Other,
}

named_enum! {
    /// The class as `molclass` of the selection language spells it, such as
    /// `protein` or `small_molecule`.
    MoleculeClass, "molecule class", {
        Protein => "protein",
        Dna => "dna",
        Rna => "rna",
        Carbohydrate => "carbohydrate",
        Water => "water",
        Ion => "ion",
        SmallMolecule => "small_molecule",
        Other => "other",
    }
}

/// Broad canonical classification of one topology-owned hierarchy residue.
///
/// Residue classes are inferred during topology publication and can be
/// explicitly assigned through
/// [`TopologyEditor::set_residue_class`](edit::TopologyEditor::set_residue_class). They describe component
/// identity rather than contextual roles or source-format entity semantics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ResidueClass {
    /// An amino-acid residue.
    AminoAcid,
    /// A deoxyribonucleotide residue.
    DnaNucleotide,
    /// A ribonucleotide residue.
    RnaNucleotide,
    /// A saccharide residue.
    Carbohydrate,
    /// A water residue.
    Water,
    /// An ion residue.
    Ion,
    /// Any other or unrecognized residue.
    Other,
}

named_enum! {
    /// The class as `resclass` of the selection language spells it, such as
    /// `amino_acid` or `dna`.
    ResidueClass, "residue class", {
        AminoAcid => "amino_acid",
        DnaNucleotide => "dna",
        RnaNucleotide => "rna",
        Carbohydrate => "carbohydrate",
        Water => "water",
        Ion => "ion",
        Other => "other",
    }
}

/// A published class and whether it was assigned explicitly or inferred.
///
/// Explicit assignments keep their class through later publication whatever
/// the evidence; inferred classes are reevaluated when their evidence
/// changes. Builders and editors clear an explicit assignment
/// (`clear_molecule_class`, `clear_residue_class`) to return to inference.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ClassAssignment<C> {
    /// Assigned explicitly by a builder or editor.
    Explicit(C),
    /// Inferred at publication.
    Inferred(C),
}

impl<C: Copy> ClassAssignment<C> {
    pub(crate) const fn new(class: C, explicit: bool) -> Self {
        if explicit {
            Self::Explicit(class)
        } else {
            Self::Inferred(class)
        }
    }

    /// The class, however it was assigned.
    pub const fn class(self) -> C {
        match self {
            Self::Explicit(class) | Self::Inferred(class) => class,
        }
    }

    /// Whether the class was assigned explicitly rather than inferred.
    pub const fn is_explicit(self) -> bool {
        matches!(self, Self::Explicit(_))
    }
}
