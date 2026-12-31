//! Checked measurements of stored Cartesian coordinates through [`StructureView`].
//!
//! Cells are ignored: these operations never wrap, image, unwrap, or align
//! coordinates. Apply the desired preprocessing before measuring. Angles use
//! radians and distances are in nm, as typed [`Angle`](crate::units::Angle)
//! and [`Length`](crate::units::Length) scalars. No structural ownership is
//! materialized.
//!
//! [`distance`], [`angle`], and [`dihedral`] take a [`ConnectivityCheck`]:
//! [`ConnectivityCheck::Unrestricted`] accepts arbitrary atoms, including atoms
//! in different molecule instances, and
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
//! let structure = Structure::new(smiles::read("CO", &Default::default())?.topology, positions)?;
//! let [c, o] = <[_; 2]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>()).unwrap();
//! let length = measure::distance(
//!     structure.as_structure_view(), c, o, ConnectivityCheck::ConsecutiveBonds,
//! )?;
//! assert_eq!(length.as_nm(), 0.125);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! A whole-residue pocket around one source-identified ligand:
//! ```
//! use kekule::{
//!     molecule::Element,
//!     structure::{measure, Structure},
//!     topology::AtomSelection,
//!     units::Length,
//! };
//! # fn pocket(structure: &Structure) -> Result<Structure, Box<dyn std::error::Error>> {
//! let topology = structure.shared_topology();
//! let ligand = topology.residue_by_author("A", "215", None)?;
//! let reference = AtomSelection::for_residues(topology.clone(), [ligand.index()])?;
//! let hydrogen = AtomSelection::for_elements(
//!     topology.clone(), [Element::from_symbol("H").unwrap()],
//! );
//! let candidates = AtomSelection::all(topology.clone()).difference(&hydrogen)?;
//! let atoms = measure::within(
//!     structure.as_structure_view(), &candidates, &reference, Length::from_angstrom(5.0),
//! )?.expand_to_residues();
//! let pocket = structure.subset(&atoms)?;
//! # Ok(pocket)
//! # }
//! ```

mod measurements;
mod neighbors;

pub use measurements::{angle, dihedral, distance, within, ConnectivityCheck};
pub(super) use measurements::{angle_points, dihedral_points, norm, normalized};
pub use neighbors::NeighborSearch;

#[cfg(doc)]
use crate::structure::StructureView;
