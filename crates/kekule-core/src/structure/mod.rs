//! Geometry-bearing structures of coordinate-free topologies.
//!
//! - Dense per-atom arrays: [`Positions`] (nm), [`Velocities`] (nm/ps) and
//!   [`Forces`] (kJ/(mol·nm)). They carry no atom identity and are validated
//!   against a topology by their owner.
//! - [`Geometry`]: the one owned coordinate payload, one arrangement of a
//!   topology's atoms: positions, an optional periodic cell, optional
//!   occupancies, B-factors, velocities, and forces, and geometry properties,
//!   shared and copied on write. Owners that keep a geometry at its
//!   topology's atom count lend a [`GeometryMut`] to edit it.
//! - [`Structure`]: one shared, immutable [`Topology`](crate::topology::Topology)
//!   plus one geometry of it, read through `Deref` and edited through
//!   [`Structure::geometry_mut`].
//! - Editing: a structure is edited by editing its topology
//!   ([`TopologyEditor`](crate::topology::TopologyEditor)) and carrying its
//!   geometry through the [`EditMap`](crate::topology::EditMap) of the edit
//!   ([`Geometry::remap`], [`Structure::edited`]); [`Structure::subset`]
//!   keeps the atoms of a selection. `kekule::build` places the atoms an
//!   edit adds.
//! - [`StructureSet`]: many geometries of one shared topology in a stable
//!   order, with set properties; its operations fail with an
//!   [`EditError`](crate::diagnostics::EditError). A trajectory, a scan, and
//!   the conformers of a search are structure sets. Times, steps, and
//!   per-geometry scalars are each geometry's own, and [`StructureSet::column`]
//!   reads one scalar across the set. A [`GeometryBuilder`] validates a decoded
//!   frame and refills a geometry in place. Trajectory codecs, streaming, and
//!   out-of-core access live in the `kekule-traj` crate.
//! - [`MultiTopologySet`]: geometries of the same atoms whose bonds differ,
//!   such as the path of a reaction: several topologies, and the one each
//!   geometry belongs to. It converts to a [`StructureSet`] for the
//!   operations that take one.
//! - Weighted reductions: a set's RMSF
//!   (`kekule::alignment::RmsfAccumulator`), contact occupancy
//!   (`kekule::interactions::ContactOccupancyAccumulator`), and clustering
//!   (`kekule::clustering`) take one optional natural-log weight per
//!   geometry; accumulators, and weights that do not fit the set, fail with
//!   a [`GeometryError`](crate::diagnostics::GeometryError).
//! - Borrowed access: [`StructureView`] is the common input of
//!   coordinate-dependent kernels. Structures, the geometries of a set, and
//!   trajectory frames all borrow as one without copying
//!   ([`AsStructureView`]).
//! - [`measure`]: checked distances, angles, dihedrals, bond dihedrals,
//!   distance-based selections, and neighbor searches within a cutoff.
//! - `kekule::structure::validation`: valences, charges, bond lengths, clashes,
//!   and angles a structure's atoms hold against what the builder would make.
//! - [`periodic`]: molecules made whole, imaged around anchors, or imaged
//!   onto a reference, on a set, a structure, or one geometry at a time.
//! - Geometry edits: [`DistanceEdit`], [`AngleEdit`] and [`DihedralEdit`] (see
//!   below), rigid motions with [`GeometryMut::apply_rigid_transform`] and
//!   [`Structure::transform_atoms`].
//!
//! Owners address atoms by [`AtomIndex`](crate::topology::AtomIndex) and
//! check every array's length. An
//! [`EditError`](crate::diagnostics::EditError) reports invalid geometry
//! state and failed set operations, and a
//! [`GeometryError`](crate::diagnostics::GeometryError) failed measurements
//! and geometry edits.
//!
//! ```
//! use kekule::{math::Point3, smiles};
//! use kekule::structure::{Structure, Positions};
//!
//! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.125, 0.0, 0.0)])?;
//! let structure = Structure::new(smiles::read("CO")?, positions)?;
//! assert_eq!(structure.atom_count(), 2);
//! let oxygen = structure.topology().atom_indices().nth(1).unwrap();
//! let position = structure.position(oxygen).unwrap();
//! assert_eq!(position, Point3::new(0.125, 0.0, 0.0));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Geometry editing and scans
//!
//! [`Structure::set_distance`], [`Structure::set_angle`], and
//! [`Structure::set_dihedral`] move connected fragments. Prepare a
//! [`DihedralEdit`] (or [`DistanceEdit`] / [`AngleEdit`]) once for repeated
//! absolute targets on the same topology:
//! ```
//! use kekule::{smiles, math::Point3, structure::{Structure, Positions, DihedralEdit},
//!     units::{Angle, Length}};
//! let topology = smiles::read("CCCC")?;
//! let positions = Positions::from_angstrom([
//!     Point3::new(0.0, 1.0, 0.0), Point3::origin(),
//!     Point3::new(1.5, 0.0, 0.0), Point3::new(1.5, 1.0, 1.0),
//! ])?;
//! let mut structure = Structure::new(topology, positions)?;
//! let [a, b, c, d] = structure.topology().atom_indices().collect::<Vec<_>>().try_into().unwrap();
//! structure.set_distance(b, c, Length::from_angstrom(1.6))?;
//! let edit = DihedralEdit::new(structure.shared_topology(), [a, b, c, d])?;
//! for degrees in [-180.0, -60.0, 60.0, 180.0] {
//!     let mut scanned = structure.clone();
//!     edit.apply(&mut scanned, Angle::from_degrees(degrees))?;
//!     // Evaluate or collect scanned; structure remains the scan baseline.
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Explicit selections can intentionally deform rings or boundary bonds:
//! ```
//! use kekule::{structure::{AngleEdit, Structure}, topology::AtomSelection,
//!     units::Angle};
//! # fn example(structure: &mut Structure) -> Result<(), Box<dyn std::error::Error>> {
//! let atoms = structure.topology().atom_indices().collect::<Vec<_>>();
//! let [a, b, c] = atoms[..3].try_into().unwrap();
//! let topology = structure.shared_topology();
//! let moving = AtomSelection::from_atoms(topology.clone(), [c])?;
//! let edit = AngleEdit::with_moving_atoms(topology.clone(), [a, b, c], &moving)?;
//! edit.apply(structure, Angle::from_degrees(120.0))?;
//! // Only C moves; bonds to other unselected neighbors can deform.
//! # Ok(())
//! # }
//! ```
//!
//! Geometry edits are atomic, use stored Cartesian coordinates, and preserve
//! topology, properties, and cell. Apply periodic preprocessing explicitly:
//! [`periodic`] rejoins molecules split across the periodic boundary, in a set,
//! a structure, or one geometry. [`Structure::translate`],
//! [`Structure::rotate`], and [`Structure::transform_atoms`] also support rigid
//! selection manipulation and keep the cell;
//! [`GeometryMut::apply_rigid_transform`] moves the whole structure, its cell
//! included. No relaxation is performed.

mod append;
mod dynamics;
mod error;
mod geometry;
mod geometry_builder;
mod geometry_edit;
mod geometry_validation;
pub mod measure;
#[doc(hidden)]
pub mod observation;
mod owned;
pub mod periodic;
mod positions;
mod properties;
pub(crate) mod scalars;
mod structure_set;
mod view;

pub use append::{StructurePart, StructureSources};
pub use dynamics::{Forces, Velocities};
pub(crate) use geometry::GeometryData;
pub use geometry::{Geometry, GeometryMut};
pub use geometry_builder::GeometryBuilder;
pub use geometry_edit::{AngleEdit, DihedralEdit, DistanceEdit};
pub use observation::MergeMismatch;
pub use owned::Structure;
pub use positions::Positions;
pub use properties::{GeometryProperties, GeometryPropertiesMut, OwnerPropertiesMut};
pub use structure_set::{GeometryIter, MultiTopologyIter, MultiTopologySet, StructureSet};
pub use view::{AsStructureView, StructureView};
