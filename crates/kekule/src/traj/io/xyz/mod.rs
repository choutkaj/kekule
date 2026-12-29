//! Strict bounded multi-frame XYZ trajectory I/O.
//!
//! [`XyzReader`] and [`IndexedXyzReader`] read constant-count
//! element/x/y/z frames whose atom lines follow the topology's dense order and
//! elements; [`XyzWriter`] streams trajectory frames in the text
//! [`kekule::xyz::write`](crate::xyz::write) writes for a structure or a
//! structure set. XYZ stores positions only: the writer rejects a frame's
//! velocities, forces, time, step, occupancies, B-factors and properties,
//! and its cell, unless its options omit them, and reports everything it
//! leaves out, such as bonds, charges and omitted cells, in
//! [`XyzWriter::report`]. To
//! obtain a topology from an XYZ file itself, interpret one of its frames
//! with `kekule::xyz`, which keeps atom-line order as dense order and infers
//! bonds from distances. These readers read atom lines as `kekule::xyz`
//! parses them: an element symbol in any letter case or an atomic number,
//! three coordinates, and columns after them as
//! [`XyzReadOptions::extra_columns`] allows. Lines end with LF, CRLF, or CR,
//! and blank lines may trail the last frame.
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
//! use kekule::{smiles, topology::Topology};
//! use kekule::traj::io::xyz::{XyzReadOptions, XyzReader, XyzWriter};
//! use kekule::xyz::XyzWriteOptions;
//! use kekule::structure::{Geometry, Positions, StructureView};
//! use kekule::traj::{TrajectoryReader, TrajectoryWriter};
//!
//! let molecule = smiles::to_molecules("[He]")?.pop().unwrap();
//! let topology = Arc::new(Topology::from_molecule(molecule)?);
//! let mut frame = Geometry::new(Positions::zeros(topology.atom_count()));
//! frame.set_positions(&[Point3::new(0.15, 0.0, 0.0)])?;
//!
//! let options = XyzWriteOptions::default().with_decimal_places(3)?.with_comment("helium")?;
//! let mut writer = XyzWriter::new(Vec::new(), Arc::clone(&topology), options)?;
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

use crate::diagnostics::{LimitExceeded, Resource, UnsupportedContent, WriteOmission, WriteReport};
use crate::io::xyz::atom_line::element_of_token;
use crate::structure::{Geometry, StructureView};
use std::fmt;
use std::io::{self, BufRead, Seek, SeekFrom, Write};
use std::sync::Arc;

use crate::math::Point3;
use crate::structure::Positions;
use crate::topology::Topology;
use crate::traj::io::DecodedGeometry;
use crate::traj::{
    FrameData, TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation,
    TrajectoryReader, TrajectoryWriter,
};

use super::codec::frame_error;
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

pub(crate) use crate::io::XyzWriteOptions;
