//! Geometry-bearing structures of coordinate-free topologies.
//!
//! - Dense per-atom arrays: [`Positions`] (canonical length unit, nm),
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
//! - Publication: [`StructureBuilder`] assembles a new topology and its positions
//!   together; [`StructureEditor`] edits a detached draft of a structure whose
//!   positions follow atoms through structural edits, and
//!   [`StructureEditor::append_structure`] imports another structure
//!   ([`StructureAppend`], [`StructureAppendReport`]). Both drafts read their
//!   topology draft through `topology()`, and `topology_mut()`
//!   ([`StructureBuilderTopologyMut`], [`StructureEditorTopologyMut`]) reaches
//!   the topology edits that need no coordinates; [`StructureEditor::properties_mut`]
//!   ([`StructureEditorPropertiesMut`]) edits structure annotations.
//! - [`StructureSet`]: many geometries of one shared topology, with an
//!   optional [`Order`] that places every geometry ([`TimeAxis`], steps, or
//!   coordinate values; [`OrderPlace`]). A trajectory, a scan, and the conformers of
//!   a search are structure sets. Its columns ([`StructureSet::columns`],
//!   [`SetColumnsMut`]) hold one value per geometry ([`GeometryIndex`]), such
//!   as a bias energy, and [`ColumnRef`] names one to read as numbers.
//!   [`GeometryView`] and [`SetGeometryMut`] read and edit the geometries, and
//!   [`RowView`] reads one geometry's row; the set's
//!   operations fail with a [`StructureSetError`]. Its storage ([`GeometryStorage`]) is a type
//!   parameter: [`InMemory`] by default, or a file's
//!   ([`crate::traj::io::IndexedFile`]), whose geometries are read on demand.
//!   Sets of either storage, and a host's own readers, read through
//!   [`StructureSetRead`], which fails with [`StructureSetReadError`];
//!   [`StructureSet::from_reader`] loads chosen geometries of any reader into
//!   memory. File codecs and streaming live in [`crate::traj`]. A
//!   [`StructureSetDescription`] is a set without its geometries, for a set
//!   whose geometries are kept elsewhere.
//! - [`ThermodynamicState`]: a temperature and, in the isothermal-isobaric
//!   ensemble, a pressure; the state a weight refers to. Weights and
//!   clusters of a set's geometries are values beside it
//!   ([`crate::statistics::Weights`], [`crate::clustering::Clustering`]).
//! - [`Sampling`]: a set's sampling record, the state its geometries sample
//!   from a step on and the columns of their potential energy and bias.
//! - Borrowed access: [`StructureView`] is the common input of coordinate-dependent
//!   kernels. Structures, geometries ([`GeometryView`]), and codec frames
//!   ([`crate::traj::FrameView`]) all borrow as one without copying
//!   ([`AsStructureView`]); [`StructureAtomView`] pairs one topology atom with its
//!   geometry state. [`StructureView::kind`] says whether a view borrows a structure
//!   or a geometry of a set ([`StructureKind`]); a geometry's [`SetContext`]
//!   reports its place, so that state is never silently dropped.
//! - [`measure`]: checked distances, angles, dihedrals, bond dihedrals,
//!   distance-based selections, and neighbor searches within a cutoff.
//! - [`placement`]: builder geometry on a [`StructureEditor`] draft: hydrogens
//!   completed at ideal positions or collapsed back into counts, an atom's
//!   ideal shape and free directions, atoms attached to existing ones or
//!   placed as new molecules, and names for the atoms placement adds.
//! - [`validation`]: valences, charges, bond lengths, clashes, and angles a
//!   structure's atoms hold against what the builder would make.
//! - Geometry edits: [`DistanceEdit`], [`AngleEdit`] and [`DihedralEdit`] (see
//!   below), rigid motions with [`GeometryMut::apply_rigid_transform`] and
//!   [`Structure::transform_atoms`], and [`Structure::make_molecules_whole`].
//!
//! Owners accept semantic atom and bond IDs (and, in `*_at` methods, dense
//! indexes), translate IDs to dense indexes, and check every array's length.
//! Each owner has its own error type ([`StructureError`], [`StructureBuildError`],
//! [`StructureEditError`], [`StructureSetError`]);
//! [`GeometryError`] and [`DenseArrayError`] report invalid geometry state
//! shared by all of them, and [`CoordinateError`] reports failed
//! measurements and geometry edits.
//!
//! ```
//! use kekule::{math::Point3, smiles, units::{Quantity, NANOMETER}};
//! use kekule::structure::{Structure, Positions};
//!
//! let positions = Positions::new(Quantity::new(
//!     [Point3::origin(), Point3::new(0.125, 0.0, 0.0)], NANOMETER,
//! ))?;
//! let structure = Structure::new(smiles::to_topology("CO")?, positions)?;
//! assert_eq!(structure.atom_count(), 2);
//! let oxygen = structure.topology().atom_ids()[1];
//! let position = structure.position(oxygen).unwrap().into_unit(NANOMETER)?;
//! assert_eq!(position.into_value(), Point3::new(0.125, 0.0, 0.0));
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
//!     units::{Quantity, ANGSTROM, DEGREE}};
//! let topology = smiles::to_topology("CCCC")?;
//! let positions = Positions::new(Quantity::new([
//!     Point3::new(0.0, 1.0, 0.0), Point3::origin(),
//!     Point3::new(1.5, 0.0, 0.0), Point3::new(1.5, 1.0, 1.0),
//! ], ANGSTROM))?;
//! let mut structure = Structure::new(topology, positions)?;
//! let [a, b, c, d] = structure.topology().atom_ids().try_into().unwrap();
//! structure.set_distance(b, c, Quantity::new(1.6, ANGSTROM))?;
//! let edit = DihedralEdit::new(structure.shared_topology(), [a, b, c, d])?;
//! for degrees in [-180.0, -60.0, 60.0, 180.0] {
//!     let mut scanned = structure.clone();
//!     edit.apply(&mut scanned, Quantity::new(degrees, DEGREE))?;
//!     // Evaluate or collect scanned; structure remains the scan baseline.
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Explicit selections can intentionally deform rings or boundary bonds:
//! ```
//! use kekule::{structure::{AngleEdit, Structure}, topology::AtomSelection,
//!     units::{Quantity, DEGREE}};
//! # fn example(structure: &mut Structure) -> Result<(), Box<dyn std::error::Error>> {
//! let [a, b, c] = structure.topology().atom_ids()[..3].try_into().unwrap();
//! let topology = structure.shared_topology();
//! let moving = AtomSelection::from_atoms(topology.clone(), [c])?;
//! let edit = AngleEdit::with_moving_atoms(topology.clone(), [a, b, c], &moving)?;
//! edit.apply(structure, Quantity::new(120.0, DEGREE))?;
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

mod builder;
mod coordinate_error;
mod dynamics;
mod geometry;
mod geometry_edit;
mod geometry_validation;
pub mod measure;
mod owned;
pub mod placement;
mod positions;
mod properties;
pub(crate) mod sampling;
pub(crate) mod scalars;
mod structure_editor;
mod structure_set;
mod thermodynamics;
pub mod validation;
mod view;
mod whole_molecules;

pub use builder::{StructureBuildError, StructureBuilder, StructureBuilderTopologyMut};
pub use coordinate_error::CoordinateError;
pub use dynamics::{Forces, Velocities};
pub(crate) use geometry::{subset_rows, GeometryData};
pub use geometry::{Geometry, GeometryError, GeometryMut};
pub use geometry_edit::{AngleEdit, DihedralEdit, DistanceEdit};
pub use owned::{Structure, StructureError};
pub use positions::{DenseArrayError, Positions};
pub use properties::{GeometryProperties, GeometryPropertiesMut};
pub use sampling::Sampling;
pub use structure_editor::{
    StructureAppend, StructureAppendReport, StructureEditError, StructureEditor,
    StructureEditorProperties, StructureEditorPropertiesMut, StructureEditorTopologyMut,
};
pub(crate) use structure_set::{check_bound, sealed as geometry_storage, visit_geometry, Periods};
pub use structure_set::{
    ColumnRef, GeometryIndex, GeometryIter, GeometryStorage, GeometryView, InMemory, Order,
    OrderPlace, RowView, SetColumnsMut, SetContext, SetGeometryMut, SetRequirement, StructureSet,
    StructureSetDescription, StructureSetError, StructureSetRead, StructureSetReadError, TimeAxis,
};
pub use thermodynamics::ThermodynamicState;
pub(crate) use view::sealed::Sealed as StructureViewSealed;
pub use view::{AsStructureView, StructureAtomView, StructureKind, StructureView};
pub(crate) use whole_molecules::MoleculePlan;

#[cfg(test)]
mod tests;
