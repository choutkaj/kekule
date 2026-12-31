use std::sync::Arc;

use kekule_analysis::alignment::{self, RmsfAccumulator};
use kekule_analysis::interactions::{contact_occupancy, ContactOccupancyAccumulator};
use kekule_core::math::Point3;
use kekule_core::structure::{Geometry, Positions, StructureView};
use kekule_core::topology::AtomSelection;
use kekule_core::units::Length;

use crate::frames::{linear_carbon_topology, time_ordered, Frame};

#[test]
fn reused_streaming_buffers_agree_with_loaded_trajectory_statistics() {
    let top = linear_carbon_topology(3);
    let ids = top.atom_indices().collect::<Vec<_>>();
    let pairs = [(ids[0], ids[1]), (ids[1], ids[2])];
    let all = AtomSelection::all(Arc::clone(&top));
    let cutoff = Length::from_nm(2.0);
    let rows = [[0.0, 1.0, 20.0], [2.0, 5.0, 20.0], [4.0, 6.0, 20.0]];
    let t = time_ordered(
        top.clone(),
        rows.iter().map(|row| {
            let points = row.map(|x| Point3::new(x, 0.0, 0.0));
            Frame::new(Positions::from_nm(points).unwrap())
        }),
    );

    let mut rmsf = RmsfAccumulator::new(&all).unwrap();
    let mut contacts = ContactOccupancyAccumulator::new(&top, pairs, cutoff).unwrap();
    let topology = t.shared_topology();
    let mut buffer = Geometry::default();
    for (index, frame) in t.iter().enumerate() {
        buffer.clone_from(frame.geometry());
        let view = StructureView::new(&topology, &buffer).unwrap();
        rmsf.observe(index, &view, 1.0).unwrap();
        contacts.observe(index, &view, 1.0).unwrap();
    }
    assert_eq!(
        rmsf.finish().unwrap().values(),
        alignment::rmsf(&t, &all, None).unwrap().values()
    );
    let contacts = contacts.finish().unwrap();
    assert_eq!(contacts.contact_weights(), &[2.0, 0.0]);
    assert_eq!(
        contacts.contact_weights(),
        contact_occupancy(&t, pairs, cutoff, None)
            .unwrap()
            .contact_weights()
    );
}
