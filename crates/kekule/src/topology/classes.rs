//! Molecule and residue classes.

/// Broad intrinsic class of one molecule, derived on request
/// ([`Molecule::class`](super::Molecule::class)) from its atoms, bonds, and
/// residues. It is distinct from contextual roles such as ligand or receptor
/// and from format-specific categories such as mmCIF entity kinds.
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
    /// A free ion, with any waters it coordinates.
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

/// Broad class of one residue, derived on request
/// ([`ResidueView::class`](super::ResidueView::class)) from its component
/// identifier and atoms. It describes component identity rather than
/// contextual roles or source-format entity semantics.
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
