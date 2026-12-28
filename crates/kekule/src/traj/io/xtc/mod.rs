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
//! use kekule::units::{Quantity, NANOMETER, PICOSECOND};
//! use kekule::{smiles, topology::Topology};
//! use kekule::traj::io::xtc::{
//!     XtcReadOptions, XtcReader, XtcWriteOptions, XtcWriter,
//! };
//! use kekule::traj::io::ZeroBoxPolicy;
//! use kekule::traj::{FrameBuffer, TrajectoryReader, TrajectoryWriter};
//!
//! let molecule = smiles::to_molecules("[He]")?.pop().unwrap();
//! let topology = Arc::new(Topology::from_molecule(molecule)?);
//! let mut frame = FrameBuffer::new(Arc::clone(&topology));
//! let points = vec![Point3::new(0.25, 0.5, 0.0)];
//! frame.geometry_mut().set_positions(Quantity::new(points, NANOMETER))?;
//! frame.set_step(Some(100));
//! frame.set_time(Some(Quantity::new(0.5, PICOSECOND)))?;
//!
//! // A frame without a cell is written as the GROMACS zero box.
//! let options = XtcWriteOptions::default().with_zero_box(ZeroBoxPolicy::NoCell);
//! let mut writer = XtcWriter::new(Vec::new(), Arc::clone(&topology), options)?;
//! writer.write_frame(frame.frame_view())?;
//! let bytes = writer.finish()?;
//!
//! let read_options = XtcReadOptions::default().with_zero_box(ZeroBoxPolicy::NoCell);
//! let mut reader = XtcReader::new(Cursor::new(bytes), topology, read_options)?;
//! let mut buffer = reader.frame_buffer();
//! assert!(reader.read_next(&mut buffer)?);
//! assert_eq!(buffer.step(), Some(100));
//! assert_eq!(buffer.time().unwrap().value_in(PICOSECOND)?, 0.5);
//! assert!(buffer.cell().is_none());
//! let position = buffer.positions().get(0).unwrap().value_in(NANOMETER)?;
//! assert_eq!(position, Point3::new(0.25, 0.5, 0.0));
//! assert!(!reader.read_next(&mut buffer)?);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use crate::traj::FrameView;
use std::fmt;
use std::io::{Read, Seek, SeekFrom, Write};
use std::sync::Arc;

use crate::diagnostics::{LimitExceeded, Resource, WriteReport};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::topology::Topology;
use crate::traj::io::DecodedGeometry;
use crate::traj::{
    FrameBuffer, FrameData, TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind,
    TrajectoryIoOperation, TrajectoryReader, TrajectoryWriter,
};
use crate::units::{Quantity, NANOMETER, PICOSECOND};

use super::cell::{gromacs_cell, standard_orientation};
use super::codec::{
    frame_error, header_error, limit_error, read_exact, stream_error, validate_atom_count,
};
use super::frame_state::{check_frame_state, record};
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
