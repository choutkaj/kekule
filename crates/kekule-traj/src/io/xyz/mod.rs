//! Strict bounded multi-frame XYZ trajectory I/O, the only reader of
//! multi-frame XYZ.
//!
//! [`XyzReader`] and [`IndexedXyzReader`] read constant-count
//! element/x/y/z frames whose atom lines follow the topology's dense order and
//! elements; [`XyzWriter`] streams trajectory frames, one per structure view,
//! each in the text [`kekule::xyz::write`](kekule_io::xyz::write) writes for
//! a structure, and
//! [`write_structure_set`](crate::io::write_structure_set) writes the
//! geometries of a structure set as its frames. XYZ stores positions only:
//! the writer rejects a frame's velocities, forces, time, step, occupancies,
//! B-factors and properties, and its cell, unless its options omit them, and
//! reports everything it leaves out, such as bonds, charges and omitted
//! cells, in [`XyzWriter::report`].
//!
//! To obtain a topology from an XYZ file itself, read one of its frames with
//! [`kekule::xyz::read`](kekule_io::xyz::read) and
//! [`XyzFrameSelection::First`](kekule_io::xyz::XyzFrameSelection::First),
//! which keeps atom-line order as dense order and infers bonds from
//! distances, then read the file's frames against it, for example with
//! [`read_structure_set`](crate::io::read_structure_set). The frames are not
//! interpreted again: each must list the topology's elements, but its
//! distances may imply other bonds. These readers read atom lines with the
//! frame grammar of [`kekule::xyz::frame`](kekule_io::xyz::frame), as
//! [`kekule::xyz::read`](kekule_io::xyz::read) does: an element symbol in
//! any letter case or an atomic number, three coordinates, and columns after
//! them as [`XyzReadOptions::extra_columns`] allows. Lines end with LF,
//! CRLF, or CR, and blank lines may trail the last frame.
//!
//! The scratch limit bounds the dense position array, one point per atom,
//! and the reusable line buffer, which grows to hold the longest line read so
//! far, terminator included.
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
//! use kekule_traj::io::xyz::{XyzReadOptions, XyzReader, XyzWriter};
//! use kekule::xyz::XyzWriteOptions;
//! use kekule::structure::{Geometry, Positions, StructureView};
//! use kekule_traj::{TrajectoryReader, TrajectoryWriter};
//!
//! let topology = Arc::new(smiles::read("[He]", &Default::default())?.topology);
//! let mut frame = Geometry::new(Positions::zeros(topology.atom_count()));
//! frame.set_positions(&[Point3::new(0.15, 0.0, 0.0)])?;
//!
//! let options = XyzWriteOptions {
//!     decimal_places: 3,
//!     comment: "helium".into(),
//!     ..XyzWriteOptions::default()
//! };
//! let mut writer = XyzWriter::new(Vec::new(), Arc::clone(&topology), None, options)?;
//! writer.write_frame(StructureView::new(&topology, &frame)?)?;
//! let bytes = writer.finish()?;
//! assert_eq!(String::from_utf8(bytes.clone())?, "1\nhelium\nHe 1.500 0.000 0.000\n");
//!
//! let mut reader = XyzReader::new(Cursor::new(bytes), topology, XyzReadOptions::default())?;
//! let mut frame = Geometry::default();
//! assert!(reader.read_next(&mut frame)?);
//! let position = frame.positions().get(0).unwrap().scaled(Length::from_nm(1.0).as_angstrom());
//! assert_eq!(position, Point3::new(1.5, 0.0, 0.0));
//! assert!(!reader.read_next(&mut frame)?);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use kekule_core::diagnostics::{
    LimitExceeded, Resource, UnsupportedContent, WriteOmission, WriteReport,
};
use kekule_core::structure::{Geometry, StructureView};
use std::fmt;
use std::io::{self, BufRead, Seek, SeekFrom, Write};
use std::sync::Arc;

use crate::io::DecodedGeometry;
use crate::{
    TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation,
    TrajectoryReader, TrajectoryWriter,
};
use kekule_core::math::Point3;
use kekule_core::structure::GeometryBuilder;
use kekule_core::structure::Positions;
use kekule_core::topology::Topology;

use super::codec::{frame_error, require_atoms};
use super::frame_state::{check_frame_state, record};
use super::indexed_reader::{
    indexed_reader_traits, IndexFacts, IndexedCodec, IndexedReader, IndexedSource,
};
use super::limits::{exceeded_bytes, filled_bytes, reserve_scratch};
use super::options::ReadSource;
use super::TrajectoryWriteOptions;
use super::{
    codec_context, io_context, require_no_partial_frame, require_nonempty_writer, FrameOffsets,
    FrameStamp, IndexBuildControl, TrajectoryIoLimits, TrajectoryOpenOptions,
};

mod fields;
mod indexed;
mod options;
mod read;
mod write;

pub(super) use fields::FIELDS;
use fields::FORMAT;
pub use indexed::IndexedXyzReader;
pub use options::XyzReadOptions;
use read::ScanPoll;
pub use read::XyzReader;
pub use write::XyzWriter;

pub(crate) use kekule_io::xyz::XyzWriteOptions;
