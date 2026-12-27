//! One-letter codes of residues and the sequences of polymer chains.
//!
//! A residue's code comes from its chemical component, the component its
//! hierarchy names (`label_comp_id`, else `auth_comp_id`, else its name):
//!
//! 1. the code a component library states for it
//!    ([`SequenceOptions::components`], then the bundled templates), else the
//!    Chemical Component Dictionary's, which Kekule bundles for every
//!    component that links into a polypeptide or a polynucleotide;
//! 2. without one, the codes of the components it derives from
//!    (`mon_nstd_parent_comp_id`), so a modified residue takes its parent's
//!    code;
//! 3. without either, the explicit unknown: `X` for a peptide-linking
//!    component or an amino acid, `N` for a nucleotide.
//!
//! Only monomers of a polymer have codes. A monomer is a residue whose
//! component links into a polypeptide or a polynucleotide, or an amino-acid or
//! nucleotide residue, that is part of a polymer:
//!
//! - its molecule holds another such residue, as when a peptide or
//!   phosphodiester bond links it to its neighbour;
//! - or the file numbers it in a polymer sequence (`label_seq_id`), as mmCIF
//!   does for a residue that chain breaks leave alone and for a one-residue
//!   polymer;
//! - or its atoms have no bonds at all, as in a Cα or phosphorus trace.
//!
//! Other residues have no code: water, ions, ligands, and free monomers such
//! as a lone `GDP` or an amino acid bound as a ligand, although the dictionary
//! states codes for their components. A PDB file numbers no residue in a
//! sequence, so a residue it leaves unbonded to its neighbours, such as a
//! terminal residue beyond bonding distance, has no code. Most codes are one
//! letter; a few components that stand for several monomers, such as the
//! chromophore of green fluorescent protein (`CRO`, `TYG`), have several.
//!
//! A code also names the components a modified monomer derives from, its
//! parents, such as `MET` for selenomethionine (`MSE`), so that a sequence
//! view can mark it ([`ResidueCode::parents`], [`ResidueCode::is_modified`]).
//!
//! A chain's sequence lists its monomers in chain order and joins their
//! codes. It is the sequence of the residues the topology holds;
//! the sequence a file states for a polymer entity, with the residues it does
//! not observe, comes with the mmCIF interpretation
//! ([`StructureProvenance::polymer_entities`](crate::macromolecular::StructureProvenance::polymer_entities)).
//!
//! [`align`] lines two chain sequences up monomer by monomer
//! ([`SequenceAlignment`]), scored by the chains'
//! [`PolymerKind`](crate::topology::polymer::PolymerKind).
//!
//! ```
//! use kekule::sequence::{self, CodeOrigin, SequenceOptions};
//!
//! let options = SequenceOptions::default();
//! let threonine = sequence::component_code("TPO", &options).expect("phosphothreonine");
//! assert_eq!(threonine.as_str(), "T");
//! assert_eq!(threonine.origin(), CodeOrigin::Component);
//! assert!(threonine.is_modified());
//! assert_eq!(threonine.parents().collect::<Vec<_>>(), ["THR"]);
//! assert!(sequence::component_code("HOH", &options).is_none());
//! ```

mod alignment;
mod chains;
mod codes;

pub(crate) use alignment::scores_alike;
pub use alignment::{align, SequenceAlignment, SequenceScoring};
pub use chains::{chain_sequences, ChainMonomer, ChainSequence};
pub use codes::{component_code, residue_code, CodeOrigin, ResidueCode, SequenceOptions};
pub(crate) use codes::{CodeSources, StatedComponent};

#[cfg(test)]
mod tests;
