//! Pure-Rust foundations for molecular graphs, chemical perception, structure
//! I/O, structural bioinformatics, and molecular modelling.
//!
//! # Object model
//!
//! Kekule keeps represented chemistry and geometry separate:
//!
//! - [`topology::Topology`] is the represented chemistry of a system: atoms,
//!   bonds, represented stereo, an optional residue and chain hierarchy,
//!   topology properties, and installed [`perception::Perception`]. A SMILES
//!   string, a salt, and a solvated protein are each one topology. Atoms and
//!   bonds are addressed by dense index.
//! - [`topology::Molecule`] is a borrowed view of one connected component of
//!   a topology. Molecules are derived, never stored:
//!   [`topology::Topology::molecules`] computes them, and
//!   [`topology::Topology::unique_molecules`] groups equal ones so that work
//!   is done once per unique molecule.
//! - [`structure::Structure`] is a topology plus one geometry of it: positions,
//!   an optional periodic cell, and geometry properties.
//! - [`structure::StructureSet`] stores [`structure::Geometry`]s of one shared
//!   topology, each with positions and optional cell, velocities, forces,
//!   time, and step, and its own properties, such as the energy of an
//!   optimization step or the coordinate of a scan point. Trajectory codecs,
//!   streaming, and indexed trajectories live in the `kekule-traj` crate.
//! - A [`clustering::Clustering`] groups the geometries of a set into
//!   clusters, a value beside the set, indexed by geometry.
//!
//! Geometry and numeric arrays address atoms by the same dense topology
//! index.
//!
//! # Modules
//!
//! | Domain | Modules |
//! | --- | --- |
//! | Foundations | [`units`], [`math`], [`properties`], [`diagnostics`] |
//! | Chemistry | [`molecule`], [`stereo`] ([`cip`](stereo::cip), [`coordinates`](stereo::coordinates), [`cleanup`](stereo::cleanup)), [`perception`] ([`valence`](perception::valence), [`rings`](perception::rings), [`aromaticity`](perception::aromaticity), [`conjugation`](perception::conjugation), [`resonance`](perception::resonance), [`hybridization`](perception::hybridization)), [`hydrogens`], [`descriptors`], [`sequence`] |
//! | Queries | [`query`], [`smarts`], [`substructure`], [`select`] |
//! | Standard forms | [`tautomers`], [`standardization`] |
//! | Systems and structures | [`topology`] ([`polymer`](topology::polymer)), [`structure`] ([`measure`](structure::measure), [`validation`](structure::validation)), [`build`] ([`placement`](build::placement)), [`charges`], [`bond_orders`], [`crystal`], [`assembly`], [`provenance`] |
//! | Analysis | [`alignment`], [`clustering`], [`dssp`], [`interactions`] |
//! | Formats | [`formats`], [`smiles`], [`molfile`], [`sdf`], [`mmcif`], [`pdb`], [`xyz`], [`components`], [`native`] |
//!
//! Names in parentheses are submodules of the module before them:
//! `stereo` (`cip`) is `kekule::stereo::cip`.
//!
//! [`prelude`] re-exports the most used items.
//!
//! Before 1.0, any minor release may break the API; the CHANGELOG marks each
//! such change **Breaking:**.
//!
//! # Typical workflow
//!
//! Format APIs deliberately separate parsing from chemical interpretation.
//! Interpretation publishes represented chemistry but does not run perception
//! implicitly. Geometry is supplied only when constructing a structure.
//!
//! ```
//! use kekule::{
//!     math::Point3,
//!     smiles,
//!     structure::{Positions, Structure},
//! };
//!
//! let ethanol = smiles::read("CCO", &Default::default())?.topology;
//!
//! let positions = Positions::from_angstrom(vec![
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(1.5, 0.0, 0.0),
//!         Point3::new(2.8, 0.0, 0.0),
//!     ])?;
//! let structure = Structure::new(ethanol, positions)?;
//!
//! assert_eq!(structure.topology().molecule_count(), 1);
//! assert_eq!(structure.topology().atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Explicit operations
//!
//! Kekule avoids hidden chemistry changes. Parsing, interpretation,
//! perception, hydrogen transforms, coordinate stereo materialization, and
//! force-field preparation are separate operations. Structural mutation uses
//! transactional editors so published values retain their invariants.
//!
//! [`topology::TopologyEditor`] is the one way to build or change a
//! topology. `TopologyEditor::new()` starts an empty one and
//! [`topology::Topology::edit`] starts one from a topology; `finish()`
//! validates the draft and publishes a new topology with the
//! [`topology::EditMap`] from old indices to new ones. A structure is edited
//! by editing its topology and remapping its geometry through that map.
//!
//! Coordinate-dependent algorithms consume [`structure::StructureView`]. A
//! structure, a geometry of a structure set, or a streamed trajectory frame can
//! therefore share kernels without copying coordinates. APIs that address atoms
//! by index accept any topology snapshot sharing their layout
//! ([`topology::Topology::shares_layout`]), so perception never detaches
//! selections, buffers, or prepared potentials.
//!
//! # Features
//!
//! `parallel` (off by default) runs independent work, such as the unique
//! molecules of a perception, clustering fits, DSSP, symmetry mates and
//! selection distances, on [rayon](https://docs.rs/rayon)'s current thread
//! pool. Every result equals the single-threaded one, bit for bit, for every
//! thread count; a host picks the threads by running the call inside its own
//! `rayon::ThreadPool`.
//!
//! An operation a user waits for (enumerating tautomers or resonance forms,
//! reading a large file) takes a [`diagnostics::Cancellation`] and a
//! [`diagnostics::ProgressCallback`] in its options; nothing else does.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

#[macro_use]
#[doc(hidden)]
pub mod fixed_u32_id;
#[macro_use]
mod named_enum;

pub mod alignment;
pub mod assembly;
pub mod bond_orders;
pub mod build;
pub mod charges;
pub mod clustering;
pub mod components;
pub mod crystal;
pub mod descriptors;
pub mod diagnostics;
mod draft;
pub mod dssp;
pub mod formats;
pub mod hydrogens;
pub mod interactions;
pub mod math;
pub mod mmcif;
pub mod molecule;
pub mod molfile;
pub mod native;
#[doc(hidden)]
pub mod normalization;
#[doc(hidden)]
pub mod par;
pub mod pdb;
pub mod perception;
pub mod prelude;
pub mod properties;
pub mod provenance;
pub mod query;
pub mod sdf;
pub mod select;
pub mod sequence;
pub mod smarts;
pub mod smiles;
pub mod standardization;
pub mod stereo;
pub mod structure;
pub mod substructure;
pub mod tautomers;
pub mod topology;
pub mod units;
pub mod xyz;

pub use draft::DraftError;

#[cfg(test)]
mod test_fixtures;

// Compile and run the README examples so they cannot drift from the API. The
// README is the workspace root's in the repository and the package root's once
// packaged; `CARGO_PKG_README` names it relative to the manifest in both.
#[cfg(doctest)]
#[doc = include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/", env!("CARGO_PKG_README")))]
struct ReadmeExamples;
