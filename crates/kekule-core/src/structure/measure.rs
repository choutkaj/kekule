//! Checked measurements of stored Cartesian coordinates through [`StructureView`].
//!
//! Cells are ignored: these operations never wrap, image, unwrap, or align
//! coordinates. Apply the desired preprocessing before measuring. Angles use
//! radians and distances are in nm, as typed [`Angle`](crate::units::Angle)
//! and [`Length`](crate::units::Length) scalars. No structural ownership is
//! materialized.
//!
//! [`distance`], [`angle`], and [`dihedral`] measure any atoms, including
//! atoms in different molecule instances. [`distance_with`], [`angle_with`],
//! and [`dihedral_with`] take a [`ConnectivityCheck`]:
//! [`ConnectivityCheck::ConsecutiveBonds`] requires direct bonds between
//! consecutive atoms. Connectivity comes from the topology,
//! never from coordinate proximity; geometric validity is checked separately.
//! Bond dihedrals, which choose their quartets by chemistry, are
//! `kekule-chem`'s: `kekule::structure::measure::bond_dihedral` selects a
//! deterministic quartet for one bond, and a
//! `kekule::structure::measure::BondDihedral` prepared once reuses its
//! topology-bound references across frames.
//! [`within`] selects atoms near others, and a [`NeighborSearch`] bins atoms
//! once for many searches within a cutoff: the atoms near a point, or every
//! close pair.
//!
//! ```
//! use kekule::{math::Point3, smiles};
//! use kekule::structure::{measure::{self, ConnectivityCheck}, Structure, Positions};
//!
//! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.125, 0.0, 0.0)])?;
//! let structure = Structure::new(smiles::read("CO")?, positions)?;
//! let [c, o] = <[_; 2]>::try_from(structure.topology().atom_indices().collect::<Vec<_>>()).unwrap();
//! assert_eq!(measure::distance(&structure, c, o)?.as_nm(), 0.125);
//! // The same, requiring that C and O are bonded.
//! let bond = measure::distance_with(&structure, c, o, ConnectivityCheck::ConsecutiveBonds)?;
//! assert_eq!(bond.as_nm(), 0.125);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! A whole-residue pocket around one source-identified ligand:
//! ```
//! use kekule::{
//!     molecule::Element,
//!     structure::{measure, Structure},
//!     units::Length,
//! };
//! # fn pocket(structure: &Structure) -> Result<Structure, Box<dyn std::error::Error>> {
//! let topology = structure.topology();
//! let ligand = topology.residue_by_author_id("A", "215", None)?.index();
//! let reference = topology.select_residues(|residue| residue.index() == ligand);
//! let hydrogen = topology.select_atoms(|_, atom| atom.element() == Element::H);
//! let candidates = hydrogen.complement();
//! let atoms = measure::within(
//!     structure, &candidates, &reference, Length::from_angstrom(5.0),
//! )?.expand_to_residues();
//! let pocket = structure.subset(&atoms)?;
//! # Ok(pocket)
//! # }
//! ```

mod measurements;
mod neighbors;

pub use measurements::{
    angle, angle_with, dihedral, dihedral_with, distance, distance_with, within, ConnectivityCheck,
};
pub(super) use measurements::{angle_points, dihedral_points, norm, normalized};
pub use neighbors::NeighborSearch;

#[cfg(doc)]
use crate::structure::StructureView;
