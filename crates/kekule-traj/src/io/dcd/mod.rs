//! Strict common-profile CHARMM/NAMD/OpenMM DCD trajectory I/O.
//!
//! [`DcdReader`] and [`IndexedDcdReader`] read 32-bit-record `CORD` files in
//! either byte order, with optional unit cells and fixed atoms. They read
//! every complete frame in the file, as VMD and MDAnalysis do, whatever
//! frame count `NSET` the header declares; an indexed reader's open report
//! notes a count that differs ([`TrajectoryOpenNote::DcdFrameCount`]).
//! [`DcdWriter`]
//! writes canonical all-atom files. DCD stores f32 coordinates in angstrom and
//! one step per frame on the `ISTART`/`NSAVC` sequence; time is derived from
//! the header `DELTA` only under an explicit [`DcdTimePolicy`]. The writer
//! rejects frame state DCD cannot carry (velocities, forces, occupancies,
//! B-factors, times under [`DcdTimePolicy::Absent`], cells without
//! [`DcdWriteOptions::unit_cells`], and properties) unless
//! [`DcdWriteOptions::geometry_metadata`], [`DcdWriteOptions::cell`], and
//! [`DcdWriteOptions::properties`] omit it, and reports what it leaves out
//! in [`DcdWriter::report`]. Under [`FrameTimingPolicy::Number`] it numbers
//! frames whose steps or times are missing or off the header's sequence, and
//! reports the steps and times it replaced.
//!
//! The scratch limit bounds the combined capacities of the coordinates, the
//! record bytes, and the fixed-atom buffers.
//!
//! [`TrajectoryOpenNote::DcdFrameCount`]: super::TrajectoryOpenNote::DcdFrameCount
//!
//! # Examples
//!
//! ```
//! use std::io::Cursor;
//! use std::sync::Arc;
//!
//! use kekule::math::Point3;
//! use kekule::units::Length;
//! use kekule::smiles;
//! use kekule_traj::io::dcd::{DcdReadOptions, DcdReader, DcdWriteOptions, DcdWriter};
//! use kekule::structure::{Geometry, Positions, StructureView};
//! use kekule_traj::{TrajectoryReader, TrajectoryWriter};
//!
//! let topology = Arc::new(smiles::read("[He]", &Default::default())?.topology);
//!
//! // Frame steps must follow the writer's step sequence exactly.
//! let options = DcdWriteOptions {
//!     start_step: 10,
//!     step_interval: 10,
//!     ..DcdWriteOptions::default()
//! };
//! let stream = Cursor::new(Vec::new());
//! let mut writer = DcdWriter::new(stream, Arc::clone(&topology), options)?;
//! let mut frame = Geometry::new(Positions::zeros(topology.atom_count()));
//! for step in [10, 20] {
//!     let x = step as f64;
//!     let points = [Point3::new(x, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm())];
//!     frame.set_positions(&points)?;
//!     frame.set_step(Some(step));
//!     writer.write_frame(StructureView::new(&topology, &frame)?)?;
//! }
//! let mut stream = writer.finish()?;
//! stream.set_position(0);
//!
//! let mut reader = DcdReader::new(stream, topology, DcdReadOptions::default())?;
//! let mut frame = Geometry::default();
//! assert!(reader.read_next(&mut frame)?);
//! assert_eq!(frame.step(), Some(10));
//! assert_eq!(frame.time(), None);
//! assert!(reader.read_next(&mut frame)?);
//! assert_eq!(frame.step(), Some(20));
//! // DCD stores f32 angstrom; compare at that precision.
//! let position = frame.positions().get(0).unwrap().scaled(Length::from_nm(1.0).as_angstrom());
//! assert_eq!([position.x as f32, position.y as f32, position.z as f32], [20.0, 0.0, 0.0]);
//! assert!(!reader.read_next(&mut frame)?);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use kekule_core::structure::{Geometry, StructureView};
use std::fmt;
use std::io::{Read, Seek, SeekFrom, Write};
use std::sync::Arc;

use crate::io::DecodedGeometry;
use crate::{
    TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation,
    TrajectoryReader, TrajectoryWriter,
};
use header::{ANGSTROM_PER_NM, NM_PER_ANGSTROM};
use kekule_core::diagnostics::{
    GeometryField, LimitExceeded, Resource, WriteOmission, WriteReport,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::structure::GeometryBuilder;
use kekule_core::topology::Topology;
use kekule_core::units::LengthUnit;

use super::cell::standard_orientation;
use super::codec::{
    frame_error, header_error, limit_error, read_exact, require_atoms, stream_error,
    validate_atom_count, writer_limit,
};
use super::frame_state::{check_frame_state, record};
use super::indexed_reader::{
    indexed_reader_traits, IndexFacts, IndexedCodec, IndexedReader, IndexedSource,
};
use super::limits::{exceeded_bytes, filled_bytes, reserve_scratch, scratch_bytes};
use super::options::ReadSource;
use super::TrajectoryWriteOptions;
use super::{
    codec_context, frame_offset_context, io_context, probe_seekable_eof, require_no_partial_frame,
    require_nonempty_writer, validation_cause, FrameOffsets, FrameStamp, FrameTimingPolicy,
    IndexBuildControl, TrajectoryIoLimits, TrajectoryOpenOptions,
};

mod fields;
mod header;
mod indexed;
mod options;
mod read;
mod write;

pub(super) use fields::FIELDS;
use fields::FORMAT;
pub(crate) use header::DcdHeader;
use header::{
    checked_coordinate_bytes, nonnegative_u64, nonnegative_usize, positive_u64, CELL_BYTES,
    HEADER_BYTES,
};
pub use indexed::IndexedDcdReader;
use options::{header_delta_unit, validate_time_policy};
pub use options::{DcdEndian, DcdReadOptions, DcdTimePolicy, DcdWriteOptions};
pub use read::DcdReader;
use read::*;
pub(crate) use write::check_append_header;
pub use write::DcdWriter;
