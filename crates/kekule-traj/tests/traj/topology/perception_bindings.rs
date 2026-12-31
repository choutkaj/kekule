//! Bindings made from a topology keep working with a set that shares it.
//! Perception is a separate value, so it never replaces the set's topology.

use std::fs;
use std::path::PathBuf;
use std::sync::Arc;

use kekule::alignment::{superpose, RmsfAccumulator};
use kekule::math::Point3;
use kekule::smiles;
use kekule::structure::{Geometry, Positions, StructureView};
use kekule::topology::AtomSelection;
use kekule_traj::io::{open_trajectory, write_structure_set};
use kekule_traj::TrajectoryReader;

use crate::support::{time_ordered, Frame};

struct TemporaryPath(PathBuf);

impl Drop for TemporaryPath {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn ring_frame(offset: f64) -> Frame {
    let points = (0..6)
        .map(|i| {
            let angle = f64::from(i) * std::f64::consts::FRAC_PI_3;
            Point3::new(1.4 * angle.cos() + offset, 1.4 * angle.sin(), 0.1 * offset)
        })
        .collect::<Vec<_>>();
    Frame::new(Positions::from_angstrom(points).unwrap())
}

#[test]
fn selections_frames_and_accumulators_bind_to_the_set_topology() {
    let topology = Arc::new(
        smiles::read("c1ccccc1", &Default::default())
            .unwrap()
            .topology,
    );
    let mut set = time_ordered(Arc::clone(&topology), [ring_frame(0.0), ring_frame(0.5)]);
    let selection = AtomSelection::all(Arc::clone(&topology));
    let mut rmsf = RmsfAccumulator::new(&selection).unwrap();
    let mut streamed = RmsfAccumulator::new(&selection).unwrap();

    assert!(set.topology().shares_layout(&topology));

    // In-memory analysis accepts the selection made from the topology.
    let shared = set.shared_topology();
    superpose(&mut set, 0, &selection, Default::default()).unwrap();
    assert!(Arc::ptr_eq(&shared, &set.shared_topology()));
    for (index, frame) in set.iter().enumerate() {
        rmsf.observe(index, &frame, 1.0).unwrap();
    }
    assert_eq!(rmsf.finish().unwrap().observation_count(), 2);

    // A reader bound to the set's topology fills a geometry that the
    // original topology views, and the accumulator made from it observes it.
    let path = TemporaryPath(std::env::temp_dir().join(format!(
        "kekule-perception-bindings-{}.xyz",
        std::process::id()
    )));
    write_structure_set(&path.0, &set, Default::default()).unwrap();
    let mut reader = open_trajectory(&path.0, set.shared_topology(), Default::default()).unwrap();
    let mut frame = Geometry::default();
    let mut frames = 0;
    while reader.read_next(&mut frame).unwrap() {
        let view = StructureView::new(&topology, &frame).unwrap();
        streamed.observe(frames, &view, 1.0).unwrap();
        frames += 1;
    }
    assert_eq!(frames, 2);
    assert_eq!(streamed.finish().unwrap().observation_count(), 2);

    // An independently published equal topology is still a different layout,
    // so an accumulator of its atoms refuses a geometry of the set.
    let independent = smiles::read("c1ccccc1", &Default::default())
        .unwrap()
        .topology;
    assert_eq!(independent, *topology);
    assert!(!independent.shares_layout(&topology));
    let mut unrelated = RmsfAccumulator::new(&AtomSelection::all(independent)).unwrap();
    assert!(unrelated.observe(0, &set.get(0).unwrap(), 1.0).is_err());
}
