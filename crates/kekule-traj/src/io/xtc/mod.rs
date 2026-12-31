//! Bounded GROMACS XTC trajectories with a checked reader and writer.
//!
//! [`XtcReader`] and [`IndexedXtcReader`] read GROMACS magic 1995 and 2023
//! frames; [`XtcWriter`] writes them at an explicit lossy precision. XTC
//! stores positions, a box, a step and a time in picoseconds; frames of more
//! than nine atoms are compressed with nominal resolution `1 / precision`
//! nanometres, smaller frames are stored as plain f32. A box of zeros
//! follows a [`ZeroBoxPolicy`], and the writer writes cells in the GROMACS
//! orientation only: vector a along +x, b in the xy plane. The step field
//! holds the low 32 bits of the GROMACS step and reads as an unsigned
//! number. A frame without a time or step can be numbered under
//! [`XtcWriteOptions::frame_timing`]; the velocities, forces, occupancies,
//! B-factors, and properties XTC cannot carry are rejected unless
//! [`XtcWriteOptions::geometry_metadata`] and
//! [`XtcWriteOptions::properties`] omit them, as [`XtcWriter::report`] then
//! reports.
//!
//! The scratch limit bounds the combined capacities of the encoded bytes,
//! the decoded scalar coordinates, and the dense positions.
//!
//! # Examples
//!
//! ```
//! use std::io::Cursor;
//! use std::sync::Arc;
//!
//! use kekule::math::Point3;
//! use kekule::units::Time;
//! use kekule::smiles;
//! use kekule_traj::io::xtc::{
//!     XtcReadOptions, XtcReader, XtcWriteOptions, XtcWriter,
//! };
//! use kekule_traj::io::ZeroBoxPolicy;
//! use kekule::structure::{Geometry, Positions, StructureView};
//! use kekule_traj::{TrajectoryReader, TrajectoryWriter};
//!
//! let topology = Arc::new(smiles::read("[He]", &Default::default())?.topology);
//! let mut frame = Geometry::new(Positions::zeros(topology.atom_count()));
//! let points = vec![Point3::new(0.25, 0.5, 0.0)];
//! frame.set_positions(&points)?;
//! frame.set_step(Some(100));
//! frame.set_time(Some(Time::from_ps(0.5)))?;
//!
//! // A frame without a cell is written as the GROMACS zero box.
//! let options = XtcWriteOptions {
//!     zero_box: ZeroBoxPolicy::NoCell,
//!     ..XtcWriteOptions::default()
//! };
//! let mut writer = XtcWriter::new(Vec::new(), Arc::clone(&topology), options)?;
//! writer.write_frame(StructureView::new(&topology, &frame)?)?;
//! let bytes = writer.finish()?;
//!
//! let read_options = XtcReadOptions {
//!     zero_box: ZeroBoxPolicy::NoCell,
//! };
//! let mut reader = XtcReader::new(Cursor::new(bytes), topology, read_options)?;
//! let mut buffer = Geometry::default();
//! assert!(reader.read_next(&mut buffer)?);
//! assert_eq!(buffer.step(), Some(100));
//! assert_eq!(buffer.time().unwrap().as_ps(), 0.5);
//! assert!(buffer.cell().is_none());
//! let position = buffer.positions().get(0).unwrap();
//! assert_eq!(position, Point3::new(0.25, 0.5, 0.0));
//! assert!(!reader.read_next(&mut buffer)?);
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
use kekule_core::diagnostics::{LimitExceeded, Resource, WriteReport};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::structure::GeometryBuilder;
use kekule_core::topology::Topology;
use kekule_core::units::LengthUnit;

use super::cell::{gromacs_cell, standard_orientation};
use super::codec::{
    frame_error, header_error, limit_error, read_exact, require_atoms, stream_error,
    validate_atom_count,
};
use super::frame_state::{check_frame_state, frame_interval, record};
use super::indexed_reader::{indexed_reader_traits, IndexedCodec, IndexedReader, IndexedSource};
use super::limits::{exceeded_bytes, reserve_scratch, scratch_bytes};
use super::options::ReadSource;
use super::TrajectoryWriteOptions;
use super::{
    codec_context, frame_offset_context, io_context, probe_seekable_eof, require_no_partial_frame,
    require_nonempty_writer, validation_cause, FrameOffsets, FrameStamp, IndexBuildControl,
    TrajectoryIoLimits, TrajectoryOpenOptions, ZeroBoxPolicy,
};

mod fields;
mod header;
mod indexed;
mod options;
mod read;
mod write;

pub(super) use fields::FIELDS;
use fields::FORMAT;
pub(crate) use header::XtcFrameInfo;
use header::{
    nonnegative_xdr_count, XTC_1995_MAX_ATOMS, XTC_COMPRESSED_PRELUDE_BYTES, XTC_FIRST_SMALL_INDEX,
    XTC_HEADER_BYTES, XTC_MAGIC_INTS, XTC_MAX_SCALED,
};
pub use indexed::IndexedXtcReader;
use options::{finite_f32, validate_precision};
pub use options::{XtcMagic, XtcReadOptions, XtcWriteOptions};
pub use read::XtcReader;
use read::*;
pub(crate) use write::check_append_frames;
pub use write::XtcWriter;

mod encode;
