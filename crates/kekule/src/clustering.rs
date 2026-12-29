//! Groupings of a structure set's geometries into clusters of similar
//! structures: [`Clustering`].
//!
//! Every method clusters the members of a set. With per-geometry log
//! weights (`Option<&[Option<f64>]>`, one optional natural-log weight per
//! geometry), the members are the geometries that have one, by increasing
//! index; without, every geometry, each weighing the same. A
//! [`DistanceMatrix`] is indexed by member position, the `i`th member; a
//! [`Clustering`] is indexed by geometry, and geometries that are not
//! members are in no cluster. Errors name geometry indices. Clustering
//! never changes the set, and a set over a file clusters as one in memory
//! does: each member is lent or read once and only its fitted atoms are
//! kept. Log weights that do not fit the set fail with
//! [`ClusteringError::LogWeights`].
//!
//! A clustering's populations are the exact sums of its members' weights
//! ([`Clustering::log_populations`]), so they follow the members whatever
//! the method.
//!
//! [`StructureSet::cluster_hierarchical`] cuts the [`Dendrogram`] of a
//! [`DistanceMatrix`], such as [`fitted_rmsd`](crate::alignment::fitted_rmsd)
//! over [`AllPairs`] of the same members, at a
//! height or into a number of clusters, and represents each cluster by its
//! weighted medoid. Complete linkage cut at height `h` bounds every
//! cluster's diameter by `h`. [`Dendrogram::clustering`] cuts a kept
//! dendrogram again without the distances, each cluster represented by its
//! heaviest member.
//!
//! The `_with` RMSD functions over [`AllPairs`] and
//! [`StructureSet::cluster_by_radius_with`] take a
//! [`Run`](crate::parallel::Run): fits run on its executor in contiguous
//! ranges whose results combine in a fixed order, so every executor and
//! thread count returns exactly the single-threaded result, including which
//! error is reported. Too few fits for two ranges of a few milliseconds each
//! run on the calling thread.
//!
//! [`StructureSet::cluster_k_medoids`] finds a given number of clusters
//! directly, choosing medoid members that minimize the weight-summed
//! distance from every member to its nearest medoid, so heavy members
//! attract medoids.
//!
//! [`StructureSet::cluster_by_radius`] is leader clustering on fitted RMSD.
//! It needs no matrix, so it scales to larger sets. With a
//! [`SymmetricSelection`](crate::alignment::SymmetricSelection) and a small
//! radius it merges rotamers, copies of one conformer that differ only by
//! exchanged equivalent atoms. Weighted by energy, the merged cluster gains
//! the population of every rotamer, its degeneracy:
//!
//! ```
//! use std::error::Error;
//!
//! use kekule::alignment::SymmetricSelection;
//! use kekule::math::Point3;
//! use kekule::structure::{Geometry, Positions, StructureSet};
//! use kekule::topology::AtomSelection;
//! use kekule::units::{Length, Quantity, ANGSTROM};
//!
//! // Acetate, then a rotamer with its oxygens exchanged, then a distinct
//! // conformer 5 kJ/mol higher.
//! let topology = kekule::smiles::to_topology("CC(=O)[O-]")?;
//! let mut conformers = StructureSet::new(topology.clone());
//! for (o2, o3) in [(1.1, -1.1), (-1.1, 1.1), (1.1, -0.3)] {
//!     let points = [
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(1.5, 0.0, 0.0),
//!         Point3::new(2.2, o2, 0.5),
//!         Point3::new(2.2, o3, 0.5),
//!     ];
//!     let positions = Positions::new(Quantity::new(points, ANGSTROM))?;
//!     conformers.push(Geometry::new(positions), None)?;
//! }
//! // Boltzmann log weights, -E / RT, at 298.15 K.
//! let rt = 8.314_462_618e-3 * 298.15;
//! let log_weights = [0.0, 0.0, 5.0].map(|energy: f64| Some(-energy / rt));
//!
//! let atoms = SymmetricSelection::new(&AtomSelection::all(topology))?;
//! let radius = Length::from_angstrom(0.125);
//! let rotamers =
//!     conformers.cluster_by_radius(radius, &atoms, Some(&log_weights), Default::default())?;
//! assert_eq!(rotamers.sizes(), [2, 1]);
//!
//! // Two rotamers at 0 kJ/mol lie RT ln 2 lower than one would.
//! let populations = rotamers.log_populations(&log_weights)?;
//! let difference = rt * (populations[0].unwrap() - populations[1].unwrap());
//! assert!((difference - 5.0 - rt * 2.0_f64.ln()).abs() < 1e-9);
//! # Ok::<(), Box<dyn Error>>(())
//! ```

mod clusters;
mod driver;
mod hierarchical;
mod medoids;
mod run;

pub use clusters::Clustering;
pub use driver::ClusteringError;
pub use hierarchical::{AllPairs, Cut, Dendrogram, DendrogramMerge, DistanceMatrix, Linkage};

#[cfg(doc)]
use crate::structure::StructureSet;
