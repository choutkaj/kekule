//! Universal Force Field (UFF) atom typing and parameters for Kekule.
//!
//! [`parameterize`] types every atom of a structure's topology and assigns the
//! UFF bond, angle, torsion, inversion and van der Waals parameters of Rappé
//! et al. (J. Am. Chem. Soc. 1992, 114, 10024), as RDKit implements them.
//! With the default `mm` feature, `UffParameters::to_mm_system` lowers the
//! parameters to a `kekule-mm` system, whose `MmPotential` evaluates UFF
//! energies and gradients for minimization with `kekule-potentials`.
//!
//! ```
//! use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
//! use kekule::units::{Quantity, NANOMETER};
//!
//! let topology = smiles::to_topology("[H]C([H])=O")?;
//! let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
//! let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
//! let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
//! let labels: Vec<_> = parameters.atom_types().iter().map(|t| t.label()).collect();
//! assert_eq!(labels, ["H_", "C_2", "H_", "O_2"]);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Compatibility with RDKit
//!
//! Typing and parameters follow RDKit Release_2026_03_3, the benchmark
//! reference, rule for rule: its sanitization's normalization of
//! nitrogen and phosphorus oxides drawn with five bonds (Kekule molecules
//! already hold halogen oxides charge-separated), its hybridization and
//! conjugation rules, its atom labels, and its special cases for small rings,
//! trigonal bipyramids, group 6 torsions and group 15 inversions. Typing runs
//! on a private copy perceived with Kekule's RDKit-like valence, ring,
//! aromaticity and conjugation models, and reads hybridization from
//! [`kekule::perception::hybridization`], so it inherits their documented
//! differences from RDKit. Beyond those, the parameterization differs from
//! RDKit's force field builder only where this crate chooses:
//!
//! - Every atom must be typed, every hydrogen must be an atom, and zero-order
//!   bonds are rejected; RDKit omits untyped atoms, counts implicit
//!   hydrogens, and rejects zero-order bonds only when it builds a bond term.
//! - An atom whose label has no row takes a row of its element, where RDKit
//!   leaves it untyped. Examples are the `Zn1+2` of `C[Zn]C`, the `S_6+6` of
//!   SF6 and free metal ions. The row has the label's oxidation-state flag
//!   if the element has such a row. Among those, it has the hybridization
//!   digit nearest the atom's (`R` counts as 2, s as 0 and more than six
//!   orbitals as 7); a tie goes to the first in table order. Rows that
//!   typing never builds (`H_b`, `O_3_z`, `P_3+q`) are never taken. Angle
//!   forms still follow the atom's hybridization, so `C[Zn]C` stays linear.
//!   [`UffParameters::approximated_atoms`] lists these atoms if they have
//!   bonds. [`UffError::UntypedAtoms`] remains for elements without a row:
//!   atomic number 0 and beyond lawrencium.
//! - Lawrencium's row is labelled `Lr6+3`, by its symbol. RDKit's table
//!   keeps the old symbol, `Lw6+3`, so RDKit never types lawrencium.
//! - Every pair of atoms that is not bonded or bonded to a common atom has a
//!   van der Waals interaction, also across molecule instances. As in RDKit's
//!   evaluation, a pair contributes only while it is within ten times its
//!   minimum-energy distance. RDKit by default also leaves out pairs in
//!   different fragments, and pairs that are beyond that distance when it
//!   builds the force field, even if they come closer later.
//! - A neutral nitrogen with five bonds is normalized at most once. RDKit
//!   separates both the N=O and the N#N of `O=N#N`, which leaves a net charge
//!   and adds a hydrogen; here it becomes nitrous oxide, `[O-][N+]#N`.
//! - A dative bond's acceptor is its metal, since Kekule's dative bonds have
//!   no direction.
//! - Chiral tags, which RDKit lets fix the hybridization of some centers, are
//!   not read.
//! - There are no electrostatics, as in RDKit's builder.
//!
//! Atom typing, hydrogen handling and the parameter table are ports of RDKit
//! (BSD-3-Clause); see THIRD_PARTY.md.
#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

mod atom_types;
mod error;
#[cfg(feature = "mm")]
mod mm;
mod parameterize;
mod parameters;
mod preparation;
mod terms;
mod typing;

pub use atom_types::UffAtomType;
pub use error::{UffError, UnsupportedBond, UntypedAtom};
pub use parameterize::parameterize;
pub use parameters::{UffAngle, UffBond, UffInversion, UffParameters, UffTorsion};
