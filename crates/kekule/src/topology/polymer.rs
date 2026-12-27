//! The vocabulary of polymer residues: what kind of polymer a residue is a
//! monomer of, which of its atoms form the backbone, and the atom names
//! other conventions give them.
//!
//! The backbone of an amino acid is `N CA C O`, and a C terminus adds
//! `OXT`. The backbone of a nucleotide is the phosphate `P OP1 OP2 OP3` and
//! the sugar's chain `O5' C5' C4' C3' O3'`. [`backbone_role`] also accepts
//! CHARMM's and GROMACS's names of the C-terminal oxygens and the PDB
//! format version 2 names of the phosphate and sugar atoms, and it reads
//! the atom name [`atom_name`] picks: an atom site's label atom name, else
//! its author atom name.
//!
//! A residue's [`polymer_kind`](crate::topology::ResidueView::polymer_kind),
//! [`backbone_atoms`](crate::topology::ResidueView::backbone_atoms) and
//! [`guide_atom`](crate::topology::ResidueView::guide_atom) apply this
//! vocabulary. The selection language's `backbone` and `sidechain`, DSSP's
//! backbone, sequences and residue classification use it too.
//!
//! ```
//! use kekule::topology::polymer::{backbone_role, BackboneRole, PolymerKind};
//!
//! assert_eq!(backbone_role(PolymerKind::Peptide, "CA"), Some(BackboneRole::Ca));
//! // CHARMM names a C terminus's carboxylate oxygens OT1 and OT2.
//! assert_eq!(backbone_role(PolymerKind::Peptide, "OT1"), Some(BackboneRole::O));
//! assert_eq!(BackboneRole::Oxt.name(), "OXT");
//! ```

mod residues;
mod vocabulary;

pub use residues::BackboneOptions;
pub use vocabulary::{atom_name, backbone_role, BackboneRole, PolymerKind};
