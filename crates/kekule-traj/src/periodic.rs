//! Unwrapping a trajectory through time, on a set or frame by frame.
//!
//! Unwrapping changes positions only, in place. The shared topology, cells,
//! velocities, forces, times, steps, and all properties are retained.
//! [`unwrap_trajectory`] publishes only after every geometry succeeds; clone
//! the set first to keep the original. Every processed geometry must have a
//! periodic cell. Unwrapping uses continuity in fractional cell coordinates.
//!
//! Making molecules whole and imaging them, which need no frame order, are in
//! [`kekule::structure::periodic`](kekule_core::structure::periodic).
//!
//! # Examples
//!
//! Reading a file, then reconstructing, unwrapping and imaging:
//!
//! ```no_run
//! use kekule::alignment::superpose;
//! use kekule::structure::periodic;
//! use kekule_traj::{io::read_structure_set, periodic::unwrap_trajectory};
//! use kekule::{mmcif, topology::AtomSelection};
//!
//! let document = mmcif::parse_str(&std::fs::read_to_string("system.cif")?, Default::default())?;
//! let topology = document.interpret(Default::default())?.into_topology();
//! let mut trajectory = read_structure_set("trajectory.xtc", topology.clone(), Default::default())?;
//! periodic::make_molecules_whole(&mut trajectory)?;
//!
//! // A continuous path through time, retaining the initial molecular images.
//! let mut continuous = trajectory.clone();
//! unwrap_trajectory(&mut continuous)?;
//!
//! // A separate per-frame view with molecules centered around selected anchors.
//! let anchors = AtomSelection::all(topology.clone()); // Or select the solute's atoms.
//! periodic::image_molecules(&mut trajectory, &anchors)?;
//! superpose(&mut trajectory, 0, &anchors, Default::default())?;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! For a large trajectory, retain the bond plan and temporal state across reads:
//!
//! ```no_run
//! use kekule::mmcif;
//! use kekule::structure::periodic::MoleculeImager;
//! use kekule_traj::{io::open_trajectory, periodic::TrajectoryUnwrapper, TrajectoryReader};
//! let topology = mmcif::parse_str(&std::fs::read_to_string("system.cif")?, Default::default())?
//!     .interpret(Default::default())?.into_topology();
//! let mut reader = open_trajectory("trajectory.xtc", topology.clone(), Default::default())?;
//! let mut frame = kekule::structure::Geometry::default();
//! let imager = MoleculeImager::new(topology.clone());
//! let mut unwrapper = TrajectoryUnwrapper::new(topology);
//! let mut index = 0;
//! while reader.read_next(&mut frame)? {
//!     imager.make_whole(index, &mut frame)?;
//!     unwrapper.unwrap(index, &mut frame)?;
//!     // Analyze or write this frame here. Downsample only after unwrapping.
//!     index += 1;
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod unwrap;

pub use unwrap::{unwrap_trajectory, TrajectoryUnwrapper, UnwrapError, UnwrapErrorKind};
