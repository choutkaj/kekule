//! Geometry-bearing structures of coordinate-free topologies.
//!
//! - Dense per-atom arrays: [`Positions`] (nm),
//!   [`Velocities`] (nm/ps) and [`Forces`] (kJ/(mol·nm)). They carry no atom
//!   identity and are validated against a topology by their owner.
//! - [`Geometry`]: the one owned coordinate payload, one arrangement of a
//!   topology's atoms: positions, an optional periodic cell, optional
//!   occupancies, B-factors, velocities, and forces, and geometry properties,
//!   shared and copied on write. Owners that keep a geometry bound to a
//!   topology lend a [`GeometryMut`] to edit it.
//! - [`Structure`]: one shared, immutable [`Topology`](crate::topology::Topology)
//!   plus one geometry of it, read through `Deref` and edited through
//!   [`Structure::geometry_mut`].
//! - Editing: a structure is edited by editing its topology
//!   ([`TopologyEditor`](crate::topology::TopologyEditor)) and carrying its
//!   geometry through the [`EditMap`](crate::topology::EditMap) of the edit
//!   ([`Geometry::remap`], [`Structure::edited`]); [`Structure::subset`]
//!   keeps the atoms of a selection. [`crate::build`] places the atoms an
//!   edit adds.
//! - [`StructureSet`]: many geometries of one shared topology, with an
//!   optional [`Order`] that places every geometry ([`TimeAxis`], steps, or
//!   coordinate values; [`OrderPlace`]). A trajectory, a scan, and the conformers of
//!   a search are structure sets. Its columns ([`StructureSet::columns`],
//!   [`SetColumnsMut`]) hold one value per geometry ([`GeometryIndex`]), such
//!   as a bias energy, and [`ColumnRef`] names one to read as numbers.
//!   [`GeometryView`] and [`SetGeometryMut`] read and edit the geometries, and
//!   [`RowView`] reads one geometry's row; the set's
//!   operations fail with a [`StructureSetError`]. A set holds its geometries
//!   in memory, or reads them on demand from a file
//!   ([`crate::traj::io::IndexedFile`]). Every set, and a host's own readers,
//!   read through
//!   [`StructureSetRead`], which fails with [`StructureSetReadError`];
//!   [`StructureSet::from_reader`] loads chosen geometries of any reader into
//!   memory. File codecs and streaming live in [`crate::traj`]. A
//!   [`StructureSetDescription`] is a set without its geometries, for a set
//!   whose geometries are kept elsewhere.
//! - Weighted reductions: a set's RMSF
//!   ([`crate::alignment::RmsfAccumulator`]), contact occupancy
//!   ([`crate::interactions::ContactOccupancyAccumulator`]), and clustering
//!   ([`crate::clustering`]) take one optional natural-log weight per
//!   geometry; accumulators fail with [`ObservationError`], and weights that
//!   do not fit the set with [`LogWeightError`].
//! - Borrowed access: [`StructureView`] is the common input of coordinate-dependent
//!   kernels. Structures, geometries ([`GeometryView`]), and codec frames
//!   ([`crate::traj::FrameView`]) all borrow as one without copying
//!   ([`AsStructureView`]). [`StructureView::kind`] says whether a view borrows a structure
//!   or a geometry of a set ([`StructureKind`]); a geometry's [`SetContext`]
//!   reports its place, so that state is never silently dropped.
//! - [`measure`]: checked distances, angles, dihedrals, bond dihedrals,
//!   distance-based selections, and neighbor searches within a cutoff.
//! - [`validation`]: valences, charges, bond lengths, clashes, and angles a
//!   structure's atoms hold against what the builder would make.
//! - Geometry edits: [`DistanceEdit`], [`AngleEdit`] and [`DihedralEdit`] (see
//!   below), rigid motions with [`GeometryMut::apply_rigid_transform`] and
//!   [`Structure::transform_atoms`], and [`Structure::make_molecules_whole`].
//!
//! Owners address atoms by [`AtomIndex`](crate::topology::AtomIndex) and
//! check every array's length. [`StructureError`] and [`DenseArrayError`]
//! report invalid geometry state, [`StructureSetError`] failed set
//! operations, and [`CoordinateError`] failed measurements and geometry
//! edits.
//!
//! ```
//! use kekule::{math::Point3, smiles};
//! use kekule::structure::{Structure, Positions};
//!
//! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.125, 0.0, 0.0)])?;
//! let structure = Structure::new(smiles::to_topology("CO")?, positions)?;
//! assert_eq!(structure.atom_count(), 2);
//! let oxygen = structure.topology().atom_ids().nth(1).unwrap();
//! let position = structure.position(oxygen).unwrap();
//! assert_eq!(position, Point3::new(0.125, 0.0, 0.0));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Geometry editing and scans
//!
//! [`Structure::set_distance`], [`Structure::set_angle`], and [`Structure::set_dihedral`]
//! move connected fragments. Prepare a [`DihedralEdit`] (or [`DistanceEdit`] /
//! [`AngleEdit`]) once for repeated absolute targets on the same topology:
//! ```
//! use kekule::{smiles, math::Point3, structure::{Structure, Positions, DihedralEdit},
//!     units::{Angle, Length}};
//! let topology = smiles::to_topology("CCCC")?;
//! let positions = Positions::from_angstrom([
//!     Point3::new(0.0, 1.0, 0.0), Point3::origin(),
//!     Point3::new(1.5, 0.0, 0.0), Point3::new(1.5, 1.0, 1.0),
//! ])?;
//! let mut structure = Structure::new(topology, positions)?;
//! let [a, b, c, d] = structure.topology().atom_ids().collect::<Vec<_>>().try_into().unwrap();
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
//! let atoms = structure.topology().atom_ids().collect::<Vec<_>>();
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
//! [`Structure::make_molecules_whole`] rejoins molecules split across the
//! periodic boundary.
//! [`Structure::translate`], [`Structure::rotate`], and [`Structure::transform_atoms`] also
//! support rigid selection manipulation and keep the cell;
//! [`GeometryMut::apply_rigid_transform`] moves the whole structure, its cell included.
//! No relaxation is performed.

mod coordinate_error;
mod dynamics;
mod error;
mod geometry;
mod geometry_edit;
mod geometry_validation;
pub mod measure;
pub(crate) mod observation;
mod owned;
mod positions;
mod properties;
pub(crate) mod scalars;
mod structure_set;
pub mod validation;
mod view;
mod whole_molecules;

pub use coordinate_error::CoordinateError;
pub use dynamics::{Forces, Velocities};
pub use error::StructureError;
pub(crate) use geometry::GeometryData;
pub use geometry::{Geometry, GeometryMut};
pub use geometry_edit::{AngleEdit, DihedralEdit, DistanceEdit};
pub use observation::{LogWeightError, MergeMismatch, ObservationError};
pub use owned::Structure;
pub use positions::{DenseArrayError, Positions};
pub use properties::{GeometryProperties, GeometryPropertiesMut};
pub(crate) use structure_set::{check_bound, visit_geometry, FileGeometries, Periods, Storage};
pub use structure_set::{
    ColumnRef, GeometryIndex, GeometryIter, GeometryView, Order, OrderPlace, RowView,
    SetColumnsMut, SetContext, SetGeometryMut, SetRequirement, StructureSet,
    StructureSetDescription, StructureSetError, StructureSetRead, StructureSetReadError, TimeAxis,
};
pub(crate) use view::sealed::Sealed as StructureViewSealed;
pub use view::{AsStructureView, StructureKind, StructureView};
pub(crate) use whole_molecules::MoleculePlan;
