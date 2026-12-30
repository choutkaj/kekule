//! Structure validation: what an edit, a build, or a file left wrong in a
//! structure's chemistry and geometry.
//!
//! [`validate`] reads a [`StructureView`] and checks every atom, or the atoms
//! of a selection, against [`ValidationOptions`]. It reports a
//! [`ValidationReport`] of [`ValidationIssue`]s, each a value measured
//! against what Kekule's builder would make:
//!
//! - **Valence**: an atom whose bond orders, implicit hydrogens, and radical
//!   electrons add up to a valence its element and charge do not take in the
//!   builder's table ([`builder_valences`]). Atoms of polymers (proteins,
//!   nucleic acids, carbohydrates) are reported only above every valence:
//!   chain ends and breaks leave atoms short where a residue or atom is
//!   missing from the file.
//!   [`ValidationOptions::with_open_polymer_valences_reported`] reports
//!   them at any valence outside the table, for a structure meant to be
//!   complete.
//!   Implicit hydrogens are an atom's fixed count, or those the valence
//!   model infers from its bonds.
//! - **Charge**: a formal charge the builder's table does not give the
//!   element ([`builder_charges`]). Elements outside the table, metals among
//!   them, have no valence or charge issues.
//! - **Bond length**: a bond longer or shorter than its ideal length
//!   ([`ideal_bond_length`]) by more than
//!   [`ValidationOptions::bond_tolerance`] of it. Dative bonds, metal
//!   coordination whose length depends on the metal's environment, have no
//!   ideal length.
//! - **Clash**: two atoms, neither bonded nor bonded to a common atom, closer
//!   than [`ValidationOptions::clash_fraction`] of the sum of their van der
//!   Waals radii (Bondi's as Mantina completes them, else Bondi's, else
//!   Alvarez's; see [`VanDerWaalsRadiusSource`]). Where one is a metal
//!   ([`Element::is_metal`]), which coordinates closer than van der Waals
//!   radii allow, the least distance is
//!   [`ValidationOptions::metal_clash_fraction`] of the sum of their covalent
//!   radii ([`Element::covalent_radius`]). With
//!   [`ValidationOptions::hydrogen_bond_allowance`] set, a hydrogen-bond
//!   donor and acceptor may come that much closer, as in MolProbity's Probe
//!   (Word et al., *J. Mol. Biol.* 285, 1711 (1999)).
//! - **Angle**: two bonds at an atom more than
//!   [`ValidationOptions::angle_tolerance`] from the nearest ideal angle of
//!   the atom's shape ([`atom_domains`]). Coordination bonds (zero-order and
//!   dative) make no angles, nor do metals, atoms with a valence or charge
//!   the builder's table does not give, atoms of more than six domains, or
//!   pairs of bonds within three- and four-membered rings, whose strain is
//!   chemistry.
//!
//! An issue is reported when one of its atoms is validated, so validating
//! the atoms an edit touched finds what the edit did to its surroundings.
//! Distances are Cartesian; periodic cells are ignored. No perception is
//! needed or installed.
//!
//! Validation reads each validated atom and its neighbors, and bins every
//! atom once into a grid as wide as the largest least distance, so it is
//! linear in the atoms and a few atoms of a large structure cost little more
//! than binning it.
//!
//! ```
//! use kekule::{math::Point3, smiles};
//! use kekule::structure::{Positions, Structure};
//! use kekule::structure::validation::{validate, ValidationIssue, ValidationOptions};
//!
//! // Water with one hydrogen 2 Å from its oxygen.
//! let topology = smiles::to_topology("[H]O[H]")?;
//! let positions = Positions::from_angstrom([Point3::new(0.96, 0.0, 0.0), Point3::origin(), Point3::new(-0.5, 1.9, 0.0)])?;
//! let structure = Structure::new(topology, positions)?;
//! let report = validate(structure.as_structure_view(), None, &ValidationOptions::default())?;
//! assert_eq!(report.issues().len(), 1);
//! let ValidationIssue::BondLength { atoms, length, ideal, .. } = &report.issues()[0] else {
//!     panic!("a bond length issue");
//! };
//! assert_eq!(atoms.map(|atom| atom.index()), [1, 2]);
//! assert!((length.as_angstrom() - 1.96).abs() < 0.01);
//! assert!((ideal.as_angstrom() - 0.96).abs() < 1e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod checks;
mod issues;
mod options;

pub use checks::validate;
pub use issues::{ValidationIssue, ValidationIssueKind, ValidationReport};
pub use options::{ValidationError, ValidationOption, ValidationOptions};

#[cfg(doc)]
use crate::build::placement::{atom_domains, builder_charges, builder_valences, ideal_bond_length};
#[cfg(doc)]
use crate::molecule::{Element, VanDerWaalsRadiusSource};
#[cfg(doc)]
use crate::structure::StructureView;
