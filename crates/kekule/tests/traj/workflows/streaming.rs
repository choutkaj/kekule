//! Implementing the streaming traits outside kekule, readers filling a
//! reused geometry without stale state, and error chains of streamed
//! frames.

use std::error::Error;
use std::io::Cursor;
use std::sync::Arc;

use kekule::math::{Point3, Vector3};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::structure::{Geometry, Positions, StructureError, StructureView, Velocities};
use kekule::topology::Topology;
use kekule::traj::io::xyz::{XyzReadOptions, XyzReader};
use kekule::traj::{
    SeekableTrajectoryReader, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryReader,
    TrajectoryWriter,
};
use kekule::units::Time;

use crate::support::{self, FrameExt};
use support::topology as build_topology;

fn topology() -> Arc<Topology> {
    build_topology(&["C"], &[])
}

struct CompanionSequential {
    topology: Arc<Topology>,
}

impl TrajectoryReader for CompanionSequential {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    fn read_next(&mut self, _destination: &mut Geometry) -> Result<bool, TrajectoryIoError> {
        Ok(false)
    }
}

struct CompanionIndexed {
    topology: Arc<Topology>,
}

impl TrajectoryReader for CompanionIndexed {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    fn read_next(&mut self, _destination: &mut Geometry) -> Result<bool, TrajectoryIoError> {
        Ok(false)
    }
}

impl SeekableTrajectoryReader for CompanionIndexed {
    fn frame_count(&self) -> Option<usize> {
        Some(0)
    }

    fn read_frame(
        &mut self,
        index: usize,
        _destination: &mut Geometry,
    ) -> Result<(), TrajectoryIoError> {
        Err(TrajectoryIoError::frame_index_out_of_range(index))
    }
}

struct CompanionWriter {
    topology: Arc<Topology>,
}

impl TrajectoryWriter for CompanionWriter {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    fn write_frame(&mut self, frame: StructureView<'_>) -> Result<(), TrajectoryIoError> {
        if !std::ptr::eq(self.topology.as_ref(), frame.topology()) {
            return Err(TrajectoryIoError::new(
                TrajectoryIoErrorKind::TopologyMismatch,
            ));
        }
        Ok(())
    }
}

fn assert_sequential<T: TrajectoryReader>(_reader: &mut T) {}
fn assert_seekable<T: SeekableTrajectoryReader>(_reader: &mut T) {}
fn assert_writer<T: TrajectoryWriter>(_writer: &mut T) {}

#[test]
fn companion_crate_can_publish_frames_and_implement_all_streaming_traits() {
    let topology = topology();

    let points = [Point3::new(1.0, 2.0, 3.0)];
    let frame = Geometry::new(Positions::from_angstrom(points).unwrap()).bound(&topology);

    let mut sequential = CompanionSequential {
        topology: Arc::clone(&topology),
    };
    let mut indexed = CompanionIndexed {
        topology: Arc::clone(&topology),
    };
    let mut writer = CompanionWriter {
        topology: Arc::clone(&topology),
    };
    assert_sequential(&mut sequential);
    assert_seekable(&mut indexed);
    assert_writer(&mut writer);
    writer.write_frame(frame.view(&topology)).unwrap();
}

const TWO_FRAMES: &str = "2
first
C 0.0 1.0 2.0
H 3.0 4.0 5.0
2
second
C 1.0 2.0 3.0
H 4.0 5.0 6.0
";

fn two_frames(topology: &Arc<Topology>) -> XyzReader<Cursor<&'static [u8]>> {
    XyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(topology),
        XyzReadOptions::default(),
    )
    .unwrap()
}

/// A reader decodes into the geometry's own storage, bound to its topology,
/// and leaves a clone taken before the next read as it was.
#[test]
fn decoded_frames_reuse_the_geometry_and_spare_its_clones() {
    let topology = support::topology(&["C", "H"], &[(0, 1)]);
    let mut reader = two_frames(&topology);
    let mut frame = Geometry::default();
    assert!(reader.read_next(&mut frame).unwrap());
    let decoded = frame.positions().values().as_ptr();
    assert_eq!(frame.properties().bonds().len(), topology.bond_count());
    let view = StructureView::new(&topology, &frame).unwrap();
    assert!((view.positions().values()[1].x - 0.3).abs() < 1.0e-12);

    // The next frame decodes into the same allocation.
    assert!(reader.read_next(&mut frame).unwrap());
    assert_eq!(frame.positions().values().as_ptr(), decoded);
    let xs = support::x_coordinates(&frame);
    assert!((xs[0] - 0.1).abs() < 1.0e-12 && (xs[1] - 0.4).abs() < 1.0e-12);

    // A kept clone shares the frame until the reader fills the geometry.
    let mut reader = two_frames(&topology);
    assert!(reader.read_next(&mut frame).unwrap());
    let first = frame.clone();
    assert!(first.shares_storage_with(&frame));
    assert!(reader.read_next(&mut frame).unwrap());
    assert!(!first.shares_storage_with(&frame));
    assert_eq!(support::x_coordinates(&first)[0], 0.0);
    assert!((support::x_coordinates(&frame)[0] - 0.1).abs() < 1.0e-12);
}

/// Occupancies, B-factors, velocities, forces, owner properties, the cell,
/// time and step are frame state like any other: a decoded frame that lacks
/// them clears what the geometry had.
#[test]
fn readers_keep_no_stale_state_of_an_earlier_frame() {
    let topology = support::topology(&["C", "H"], &[(0, 1)]);
    let mut stale = Geometry::new(Positions::zeros(2)).bound(&topology);
    stale.set_occupancies(Some(vec![Some(0.5), None])).unwrap();
    stale.set_b_factors(Some(vec![None, Some(0.2)])).unwrap();
    stale
        .set_velocities(Some(
            Velocities::new([Vector3::new(1.0, 0.0, 0.0); 2]).unwrap(),
        ))
        .unwrap();
    stale
        .set_forces(Some(
            kekule::structure::Forces::new([Vector3::new(0.0, 1.0, 0.0); 2]).unwrap(),
        ))
        .unwrap();
    stale
        .properties_mut()
        .owner_mut()
        .insert(PropertyKey::new("energy").unwrap(), PropertyValue::Int(3))
        .unwrap();
    stale.set_cell(Some(
        kekule::math::PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap(),
    ));
    stale.set_time(Some(Time::from_ps(4.0))).unwrap();
    stale.set_step(Some(40));

    let mut reader = two_frames(&topology);
    let mut frame = stale.clone();
    assert!(reader.read_next(&mut frame).unwrap());
    assert_eq!(frame.occupancies(), None);
    assert_eq!(frame.b_factors(), None);
    assert!(frame.velocities().is_none());
    assert!(frame.forces().is_none());
    assert!(frame.properties().owner().is_empty());
    assert!(frame.cell().is_none());
    assert_eq!((frame.time(), frame.step()), (None, None));
    // The frame equals one decoded into a fresh geometry.
    let mut fresh = Geometry::default();
    assert!(two_frames(&topology).read_next(&mut fresh).unwrap());
    assert_eq!(frame, fresh);
}

/// A geometry of another atom count is replaced by one of the reader's
/// atoms, bound to its topology.
#[test]
fn a_geometry_of_another_atom_count_is_replaced_and_bound() {
    let topology = support::topology(&["C", "H"], &[(0, 1)]);
    let mut frame = Geometry::new(Positions::zeros(3));
    assert!(two_frames(&topology).read_next(&mut frame).unwrap());
    assert_eq!(frame.atom_count(), 2);
    assert_eq!(frame.properties().bonds().len(), 1);
    assert!(StructureView::new(&topology, &frame).is_ok());
}

#[test]
fn errors_retain_nested_causes() {
    let position_error = Positions::from_nm([Point3::new(f64::NAN, 0.0, 0.0)]).unwrap_err();
    let frame_error = StructureError::from(position_error);
    let trajectory_error = TrajectoryIoError::from(frame_error.clone());
    assert_eq!(
        trajectory_error.kind(),
        TrajectoryIoErrorKind::InvalidGeometry
    );
    assert_eq!(
        trajectory_error
            .source()
            .unwrap()
            .downcast_ref::<StructureError>()
            .map(ToString::to_string),
        Some(frame_error.to_string())
    );
}
