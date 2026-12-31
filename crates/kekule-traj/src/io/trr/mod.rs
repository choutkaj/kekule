//! Pure-Rust GROMACS TRR/XDR trajectory I/O.
//!
//! [`TrrReader`] and [`IndexedTrrReader`] read big-endian XDR frames with f32
//! or f64 position, box, velocity and force blocks; [`TrrWriter`] writes them
//! at one explicit [`TrrScalarPrecision`]. Every frame carries a step and a
//! time; GROMACS nanometre, picosecond and kJ/(mol nm) units are converted at
//! the codec boundary. The step field holds the low 32 bits of the GROMACS
//! step and reads as an unsigned number. The lambda scalar follows a
//! [`TrrLambdaPolicy`], a box of zeros follows a [`ZeroBoxPolicy`], and the
//! frames without positions follow
//! [`TrrReadOptions::frames_without_positions`]. The writer writes cells in
//! the GROMACS orientation only: vector a along +x, b in the xy plane. A
//! frame without a time or step can be numbered under
//! [`TrrWriteOptions::frame_timing`]; the occupancies, B-factors, and
//! properties TRR cannot carry are rejected unless
//! [`TrrWriteOptions::geometry_metadata`] and
//! [`TrrWriteOptions::properties`] omit them, as [`TrrWriter::report`] then
//! reports.
//!
//! The scratch limit bounds the three dense decode arrays, one vector per
//! atom each, and the reusable raw record buffer.
//!
//! # Examples
//!
//! ```
//! use std::io::Cursor;
//! use std::sync::Arc;
//!
//! use kekule::math::{Point3, Vector3};
//! use kekule::units::Time;
//! use kekule::smiles;
//! use kekule_traj::io::trr::{
//!     TrrLambdaPolicy, TrrReadOptions, TrrReader, TrrWriteOptions, TrrWriter,
//! };
//! use kekule::structure::{Geometry, Positions, StructureView};
//! use kekule_traj::{TrajectoryReader, TrajectoryWriter};
//!
//! let topology = Arc::new(smiles::read("[He]", &Default::default())?.topology);
//! let mut frame = Geometry::new(Positions::zeros(topology.atom_count()));
//! let points = vec![Point3::new(0.25, 0.5, 0.0)];
//! frame.set_positions(&points)?;
//! let velocity = Vector3::new(1.0, 0.0, 0.0);
//! frame.set_velocities(Some(kekule::structure::Velocities::new([velocity])?))?;
//! frame.set_step(Some(500));
//! frame.set_time(Some(Time::from_ps(1.0)))?;
//!
//! // Frames without a lambda property need the RequireZero policy.
//! let options = TrrWriteOptions {
//!     lambda_policy: TrrLambdaPolicy::RequireZero,
//!     ..TrrWriteOptions::default()
//! };
//! let mut writer = TrrWriter::new(Vec::new(), Arc::clone(&topology), options)?;
//! writer.write_frame(StructureView::new(&topology, &frame)?)?;
//! let bytes = writer.finish()?;
//!
//! let read_options = TrrReadOptions {
//!     lambda_policy: TrrLambdaPolicy::RequireZero,
//!     ..TrrReadOptions::default()
//! };
//! let mut reader = TrrReader::new(Cursor::new(bytes), topology, read_options)?;
//! let mut buffer = Geometry::default();
//! assert!(reader.read_next(&mut buffer)?);
//! assert_eq!(buffer.step(), Some(500));
//! assert_eq!(buffer.time().unwrap().as_ps(), 1.0);
//! let position = buffer.positions().get(0).unwrap();
//! assert_eq!(position, Point3::new(0.25, 0.5, 0.0));
//! let read_velocities = buffer.velocities().unwrap().clone().into_values();
//! let read_velocities = read_velocities;
//! assert_eq!(read_velocities, [velocity]);
//! assert!(buffer.forces().is_none());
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
use kekule_core::diagnostics::{
    GeometryField, LimitExceeded, Resource, UnrepresentablePolicy, UnsupportedContent,
    WriteOmission, WriteReport,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::properties::PropertyUnit;
use kekule_core::properties::{OwnerProperties, PropertyValue};
use kekule_core::structure::GeometryBuilder;
use kekule_core::topology::Topology;
use kekule_core::units::LengthUnit;

use super::cell::{gromacs_cell, standard_orientation};
use super::codec::{
    frame_error, header_error, limit_error, read_exact, read_operation, require_atoms,
    validate_atom_count, writer_limit,
};
use super::frame_state::{check_frame_state, frame_interval, record, writer_field_error};
use super::indexed_reader::{
    end_full_index, full_index_error, indexed_reader_traits, IndexFacts, IndexedCodec,
    IndexedReader, IndexedSource,
};
use super::limits::{exceeded_bytes, filled_bytes};
use super::options::ReadSource;
use super::TrajectoryWriteOptions;
use super::{
    codec_context, frame_offset_context, index_mismatch, io_context, probe_seekable_eof,
    require_no_partial_frame, require_nonempty_writer, validation_cause, FrameOffsets, FrameStamp,
    IndexBuildControl, TrajectoryIoLimits, TrajectoryOpenOptions, ZeroBoxPolicy,
};

mod fields;
mod header;
mod indexed;
mod options;
mod read;
mod write;

pub(super) use fields::FIELDS;
use fields::FORMAT;
pub(crate) use header::TrrFrameHeader;
use header::{TRR_MAGIC, TRR_VERSION};
pub use indexed::IndexedTrrReader;
use options::trr_lambda_key;
pub use options::{
    TrrLambdaPolicy, TrrReadOptions, TrrScalarPrecision, TrrWriteOptions, TRR_LAMBDA_PROPERTY,
};
pub use read::TrrReader;
use read::*;
pub(crate) use write::check_append_frames;
pub use write::TrrWriter;
