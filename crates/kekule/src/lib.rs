//! Pure-Rust foundations for molecular graphs, chemical perception, structure
//! I/O, structural bioinformatics, and molecular modelling.
//!
//! # Object model
//!
//! Kekule keeps chemical identity, system organization, and geometry separate:
//!
//! - [`molecule::Molecule`] is one non-empty connected molecular graph. It owns
//!   represented chemistry, derived [`perception::Perception`], and
//!   geometry-independent properties.
//! - [`topology::Topology`] is one coordinate-free system containing one or
//!   more explicit molecule instances plus an optional biological hierarchy.
//! - [`structure::Structure`] is a topology plus one geometry of it: positions,
//!   an optional periodic cell, and geometry properties.
//! - [`structure::StructureSet`] stores [`structure::Geometry`]s of one shared
//!   topology, each with positions and optional cell, velocities, and forces.
//!   An optional [`structure::Order`] places them in time, as the frames of a
//!   trajectory, or at steps or coordinate values, as the points of an
//!   optimization or a scan. File codecs and streaming analysis for
//!   trajectories live in [`traj`].
//! - A [`clustering::Clustering`] groups the geometries of a set into
//!   clusters, a value beside the set, indexed by geometry.
//!
//! A disconnected salt, solvent box, or protein-ligand complex is therefore a
//! [`topology::Topology`] containing several connected molecules, not one
//! disconnected [`molecule::Molecule`]. Instances may explicitly share one
//! reusable molecule definition. Geometry and numeric arrays address atoms by
//! dense topology index in the topology's stored layout order; molecule atom
//! IDs and hierarchy IDs are separate semantic identities.
//!
//! # Modules
//!
//! | Domain | Modules |
//! | --- | --- |
//! | Foundations | [`units`] ([`constants`](units::constants)), [`math`], [`properties`], [`diagnostics`], [`parallel`] |
//! | Chemistry | [`molecule`], [`stereo`] ([`cip`](stereo::cip), [`coordinates`](stereo::coordinates), [`cleanup`](stereo::cleanup)), [`perception`] ([`valence`](perception::valence), [`rings`](perception::rings), [`aromaticity`](perception::aromaticity), [`conjugation`](perception::conjugation), [`resonance`](perception::resonance), [`hybridization`](perception::hybridization)), [`hydrogens`], [`descriptors`], [`sequence`] |
//! | Queries | [`query`], [`smarts`], [`substructure`], [`select`] |
//! | Standard forms | [`tautomers`], [`standardization`] |
//! | Systems and structures | [`topology`] ([`edit`](topology::edit), [`polymer`](topology::polymer)), [`structure`] ([`measure`](structure::measure), [`placement`](structure::placement), [`validation`](structure::validation)), [`build`], [`charges`], [`bond_orders`], [`crystal`], [`assembly`], [`provenance`] |
//! | Analysis | [`alignment`], [`clustering`], [`dssp`], [`interactions`] |
//! | Formats | [`formats`], [`smiles`], [`molfile`], [`sdf`], [`mmcif`], [`pdb`], [`xyz`], [`macromolecular`], [`components`], [`native`] |
//! | Trajectories | [`traj`] ([`io`](traj::io), [`periodic`](traj::periodic)) |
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
//!     structure::{Structure, Positions},
//!     units::{Quantity, ANGSTROM},
//! };
//!
//! let mut molecules = smiles::to_molecules("CCO")?;
//! let mut ethanol = molecules.pop().expect("one connected component");
//! ethanol.perceive()?;
//!
//! let positions = Positions::new(Quantity::new(
//!     vec![
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(1.5, 0.0, 0.0),
//!         Point3::new(2.8, 0.0, 0.0),
//!     ],
//!     ANGSTROM,
//! ))?;
//! let structure = Structure::from_molecule(ethanol, &positions)?;
//!
//! assert_eq!(structure.topology().instance_count(), 1);
//! assert_eq!(structure.atom_count(), 3);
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
//! | Task | Interface | Publication |
//! | --- | --- | --- |
//! | Construct or edit one connected molecule | [`molecule::MoleculeEditor`] | `finish()` |
//! | Build or edit system atoms, bonds, components, and hierarchy | [`topology::edit::TopologyEditor`] | `finish()` |
//! | Build or edit a system together with its coordinates | [`structure::StructureEditor`] | `finish()` |
//! | Change geometry or structure annotations | [`structure::Structure`] setters | Immediate checked update |
//!
//! Editors offer non-consuming `validate()` and recoverable `try_finish()`.
//! `new()` starts an empty editor. Use `to_editor()` for a detached draft or
//! `into_editor()` to move an owner into one. System editors resolve source IDs
//! to stable draft-only editing handles and publish completed values through
//! `finish()`. A bond deletion can split a system molecule;
//! a bond addition can join two instances. New structure atoms require
//! coordinates.
//!
//! Coordinate-dependent algorithms consume [`structure::StructureView`]. A
//! structure, a geometry of a structure set, or a streamed trajectory frame can
//! therefore share kernels without copying coordinates. APIs that address atoms
//! by index accept any topology snapshot sharing their layout
//! ([`topology::Topology::shares_layout`]), so perception never detaches
//! selections, buffers, or prepared potentials. Use
//! [`topology::Topology::same_layout`] only when complete static layout equality
//! between independent publications is intended.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

#[macro_use]
mod fixed_u32_id;
#[macro_use]
mod named_enum;

mod algorithms;
pub mod alignment;
pub mod assembly;
pub mod bond_orders;
pub mod build;
mod ccd;
pub mod charges;
mod cif;
pub mod clustering;
pub mod components;
mod crc32;
pub mod crystal;
pub mod descriptors;
pub mod diagnostics;
mod draft;
pub mod dssp;
mod failure;
pub mod formats;
pub mod hydrogens;
pub mod interactions;
mod io;
pub mod macromolecular;
pub mod math;
pub mod mmcif;
pub mod molecule;
pub mod molfile;
pub mod native;
pub mod parallel;
pub mod pdb;
pub mod perception;
pub mod prelude;
pub mod properties;
pub mod provenance;
pub mod query;
pub mod sdf;
pub mod select;
mod selection_language;
pub mod sequence;
pub mod smarts;
pub mod smiles;
pub mod standardization;
pub mod stereo;
pub mod structure;
pub mod substructure;
pub mod tautomers;
pub mod topology;
pub mod traj;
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
