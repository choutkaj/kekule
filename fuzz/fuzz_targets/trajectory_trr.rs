#![no_main]

use std::io::Cursor;
use std::sync::{Arc, OnceLock};

use kekule::molecule::{Atom, BondOrder, Element};
use kekule::topology::TopologyEditor;
use kekule::topology::Topology;
use kekule::traj::io::trr::TrrReader;
use kekule::traj::io::TrajectoryIoLimits;
use kekule::traj::io::TrajectoryOpenOptions;
use kekule::traj::{FrameBuffer, TrajectoryReader};
use libfuzzer_sys::fuzz_target;

fn topology() -> &'static Arc<Topology> {
    static TOPOLOGY: OnceLock<Arc<Topology>> = OnceLock::new();
    TOPOLOGY.get_or_init(|| {
        let mut graph = TopologyEditor::new();
        let mut previous = None;
        for symbol in ["C", "H", "O"] {
            let atom = graph
                .add_atom(Atom::new(Element::from_symbol(symbol).expect("element")))
                .expect("atom");
            if let Some(previous) = previous {
                graph
                    .add_bond(previous, atom, BondOrder::Single)
                    .expect("bond");
            }
            previous = Some(atom);
        }
        let molecule = graph.finish().expect("molecule");
        Arc::new(Topology::from_molecule(molecule).expect("topology"))
    })
}

fuzz_target!(|data: &[u8]| {
    let topology = topology();
    let limits = TrajectoryIoLimits::default()
        .with_max_atoms(8)
        .with_max_frames(8)
        .with_max_frame_bytes(4096)
        .with_max_record_bytes(4096)
        .with_max_scratch_bytes(4096)
        .with_max_index_entries(8)
        .with_max_index_bytes(64)
        .with_max_text_line_bytes(256);
    if let Ok(mut reader) = TrrReader::new(
        Cursor::new(data),
        Arc::clone(topology),
        TrajectoryOpenOptions::default()
            .with_limits(limits)
            .with_source_label("fuzz-input.trr"),
    ) {
        let mut buffer = FrameBuffer::new(Arc::clone(topology));
        for _ in 0..8 {
            match reader.read_next(&mut buffer) {
                Ok(true) => {}
                Ok(false) | Err(_) => break,
            }
        }
    }
});
