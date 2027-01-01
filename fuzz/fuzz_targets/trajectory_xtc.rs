#![no_main]

use std::io::Cursor;
use std::sync::{Arc, OnceLock};

use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::Geometry;
use kekule::topology::Topology;
use kekule::topology::TopologyEditor;
use kekule_traj::io::xtc::XtcReader;
use kekule_traj::io::TrajectoryIoLimits;
use kekule_traj::io::TrajectoryOpenOptions;
use kekule_traj::TrajectoryReader;
use libfuzzer_sys::fuzz_target;

fn topology() -> &'static Arc<Topology> {
    static TOPOLOGY: OnceLock<Arc<Topology>> = OnceLock::new();
    TOPOLOGY.get_or_init(|| {
        let mut graph = TopologyEditor::new();
        let mut previous = None;
        for _ in 0..12 {
            let atom = graph
                .add_atom(Atom::new(Element::from_symbol("C").expect("element")))
                .expect("atom");
            if let Some(previous) = previous {
                graph
                    .add_bond(previous, atom, BondOrder::Single)
                    .expect("bond");
            }
            previous = Some(atom);
        }
        let (topology, _) = graph.finish().expect("topology");
        Arc::new(topology)
    })
}

fuzz_target!(|data: &[u8]| {
    let topology = topology();
    let limits = TrajectoryIoLimits {
        max_atoms: 16,
        max_frames: 8,
        max_frame_bytes: 8192,
        max_record_bytes: 8192,
        max_scratch_bytes: 8192,
        max_index_entries: 8,
        max_index_bytes: 64,
        ..TrajectoryIoLimits::default()
    };
    if let Ok(mut reader) = XtcReader::new_with(
        Cursor::new(data),
        Arc::clone(topology),
        &TrajectoryOpenOptions {
            limits,
            source_label: Some("fuzz-input.xtc".to_owned()),
            ..TrajectoryOpenOptions::default()
        },
    ) {
        let mut buffer = Geometry::default();
        for _ in 0..8 {
            match reader.read_next(&mut buffer) {
                Ok(true) => {}
                Ok(false) | Err(_) => break,
            }
        }
    }
});
