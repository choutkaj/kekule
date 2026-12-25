//! Crystal symmetry: space groups, their operations, and the symmetry mates
//! around a model.
//!
//! A crystal structure states one asymmetric unit. The crystal is that unit
//! under every operation of the space group and every translation of whole
//! cells. A model's neighbours across a crystal contact, which decide
//! hydroxyl orientations, amide flips and surface waters, are atoms of those
//! other copies: its symmetry mates.
//!
//! ```
//! use kekule::crystal::{symmetry_mates, MateScope};
//! use kekule::macromolecular::StructureInterpretOptions;
//! use kekule::pdb;
//! use kekule::units::{Quantity, ANGSTROM};
//!
//! // Two waters in P 1 21 1; the screw axis places a copy of each nearby.
//! let entry = "\
//! CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1 21 1      2
//! HETATM    1  O   HOH A   1       1.000   2.000   1.000  1.00 10.00           O
//! HETATM    2  O   HOH A   2       4.000   7.500   3.000  1.00 10.00           O
//! END
//! ";
//! let interpretation = pdb::parse_str(entry, Default::default())?
//!     .interpret(StructureInterpretOptions::default())?;
//! let crystal = interpretation.provenance().crystal().expect("the entry is a crystal");
//! let structure = interpretation.structure();
//!
//! // The environment atoms within 6 Å: source atom, copy and position.
//! let mates = symmetry_mates(structure, crystal, Quantity::new(6.0, ANGSTROM))?;
//! for mate in mates.mates() {
//!     println!("{} of copy {} at {:?}", mate.atom(), mate.copy(), mate.position());
//! }
//! assert!(mates.copies().iter().any(|copy| copy.to_string() == "2_545"));
//!
//! // The same as a structure: the model, then the residues of its mates.
//! let environment = mates.to_structure(structure, MateScope::Residues)?;
//! assert_eq!(environment.sources().len(), structure.atom_count() + mates.atom_count());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Conventions
//!
//! A [`SymmetryOperation`] acts on fractional coordinates, the coordinates
//! of a point in units of the cell's vectors from its origin: `x` goes to
//! `R·x + t`. It is written as the International Tables write it,
//! `-x+1/2,y,-z`. A [`Crystal`] is a [`PeriodicCell`](crate::math::PeriodicCell)
//! with a [`SpaceGroup`]; the cell's vectors and origin are the
//! fractionalization, so a file that states another orientation or origin
//! than the standard one (`SCALEn`, `_atom_sites.fract_transf_matrix`)
//! gives a cell so placed. A
//! [`SymmetryCopy`] is an operation followed by whole cells, written
//! `n_klm` as `_struct_conn.ptnr2_symmetry` writes it: operation `n`,
//! counted from one, and five plus the cells along a, b and c, so `1_555`
//! is the model and `2_655` operation 2 moved one cell along a.
//!
//! Operations are numbered in the order the wwPDB archive lists them in
//! `REMARK 290` for every setting the archive uses, which is the order
//! symmetry fields of `LINK` records and `_struct_conn` rows refer to. A
//! list a file states itself (`_space_group_symop.operation_xyz`,
//! `_symmetry_equiv.pos_as_xyz`) keeps the file's order.
//!
//! # Space group names
//!
//! [`SpaceGroup::from_name`] reads the Hermann-Mauguin symbol of every
//! tabulated setting of the 230 space groups, 527 settings, and the five
//! further settings the archive uses (`C 1 21 1`, `I 1 21 1`,
//! `P 21 21 2 A`, `C 4 21 2`, `F 4 2 2`). Spaces, letter case, parentheses
//! and underscores do not matter. Beyond the full symbols, such as
//! `P 1 21 1`, it reads:
//!
//! - the short monoclinic symbols for unique axis b, `P 21` and `C 2/c`;
//! - `:H` and `:R` for hexagonal and rhombohedral axes, and the archive's
//!   convention without them: `H 3` is `R 3 :H` and `R 3` is `R 3 :R`;
//! - `:1` and `:2` for the origin choice, and a symbol without one as the
//!   first choice, as the archive's `I 41/a` is;
//! - cubic symbols without the bar, `P m 3 m` for `P m -3 m`;
//! - a bar after its digit, `P 1-` for `P -1`.
//!
//! The table comes from `cctbx.sgtbx`, used as a program, and from the
//! archive's `REMARK 290` records; `tools/space-groups` generates it and
//! records both.
//!
//! # Symmetry mates
//!
//! [`symmetry_mates`] finds every atom of another copy within a distance of
//! an atom of the structure, with a cell grid over the structure's atoms: a
//! copy is searched only when the box of its atoms reaches the structure's.
//! The result does not depend on the threads that ran the search. An atom
//! on a special position, whose copy lies within 0.5 Å of the atom itself,
//! is one atom and not its own neighbour; [`SymmetryMates::special_positions`]
//! lists these. [`SymmetryMates::to_structure`] builds the structure and
//! its mates' residues as one structure, on which interaction perception
//! runs across the contact.
//!
//! Copies that a file leaves to non-crystallographic operators it does not
//! apply (`MTRIXn` records without the given flag, `_struct_ncs_oper` rows
//! with code `generate`) are not made: the mates are then those of the
//! atoms the file holds, and interpretation reports the operators.

mod environment;
mod error;
mod lattice;
mod mates;
mod operation;
mod space_group;
#[cfg(test)]
mod tests;

pub use environment::{CrystalEnvironment, MateScope};
pub use error::CrystalError;
pub use lattice::{Crystal, SymmetryCopy};
pub use mates::{
    symmetry_mates, symmetry_mates_with, SpecialPosition, SymmetryMate, SymmetryMates,
};
pub use operation::SymmetryOperation;
pub use space_group::SpaceGroup;
