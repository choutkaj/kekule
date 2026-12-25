//! Universal Force Field (UFF) atom typing and parameters for Kekule.
//!
//! [`parameterize`] types every atom of a structure's topology and assigns the
//! UFF bond, angle, torsion, inversion and van der Waals parameters of Rappé
//! et al. (J. Am. Chem. Soc. 1992, 114, 10024), as RDKit implements them
//! except at some coordination centers (below).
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
//! - Some centers take their angles from their coordination geometry, because
//!   the natural angle of their type is of another coordination. RDKit uses
//!   that angle, in a form that then has no minimum or a singular one.
//!   - Transition metals, lanthanides and actinides are linear with two
//!     neighbors, trigonal planar with three and octahedral with six. With
//!     four they are square planar if their formal oxidation state leaves
//!     eight d electrons, or if UFF types the element as square planar
//!     (nickel, palladium, platinum, gold) and its d shell is not full, and
//!     tetrahedral otherwise: PtCl4(2-) is flat, OsO4 is not. With five they
//!     are trigonal bipyramids if perceived as sp3d, as in RDKit, and square
//!     pyramids otherwise. A macrocycle such as a porphyrin keeps its four
//!     donors in a plane with any metal.
//!   - Halogens and noble gases with four electron pairs are tetrahedral with
//!     four neighbors, have the 103.2 degrees of `S_3+4` with three, and with
//!     two the angle of the chalcogen in their period, whose hydride is
//!     isoelectronic with H2X+. Their own 180 degrees come from hydrides
//!     without an angle.
//!   - Main-group centers with five electron pairs and two to four neighbors
//!     are trigonal bipyramids with equatorial lone pairs (XeF2, ICl3, SF4),
//!     and those with six pairs and four neighbors are square planar (XeF4).
//!     Halogens with six pairs and five neighbors are square pyramids (IF5).
//!   - Opposite neighbors have a linear term, and all other pairs the general
//!     form about their one natural angle. The fourfold cosine that the UFF
//!     paper gives square-planar and octahedral centers has false minima, such
//!     as four neighbors on an octahedron with two adjacent vertices empty. It
//!     remains where RDKit applies it, at centers perceived as sp3d2.
//!     Coordinates decide which neighbors are opposite. If they do not, as
//!     when all atoms coincide, a bipyramid's more electronegative neighbors
//!     are, and other pairs are arbitrary.
//!
//!   Ligand fields finer than this are not modelled: tetrahedral nickel(II),
//!   as in NiCl4(2-), comes out square planar, and chlorite, whose angle is
//!   about 110 degrees, has that of H2S.
//! - The inversion of bismuth has no `cos(omega)` term. Its natural angle is
//!   90 degrees, where RDKit's rounded cosine leaves a residue and with it an
//!   undefined gradient at the minimum.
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
mod coordination;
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
