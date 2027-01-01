//! Writes a compressed XTC file for independent-reader validation.

use std::error::Error;
use std::path::PathBuf;
use std::sync::Arc;

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::{Geometry, Positions, StructureView};
use kekule::topology::TopologyEditor;
use kekule::units::Time;
use kekule_traj::io::xtc::XtcWriteOptions;
use kekule_traj::io::{create_trajectory_writer_with, OverwritePolicy, TrajectoryWriteOptions};
use kekule_traj::{TrajectoryFormat, TrajectoryWriter};

fn main() -> Result<(), Box<dyn Error>> {
    let output = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .ok_or("usage: xtc_interop_writer OUTPUT.xtc")?;
    let mut editor = TopologyEditor::new();
    let mut previous = None;
    for _ in 0..12 {
        let atom = editor.add_atom(Atom::new(
            Element::from_symbol("C").ok_or("unknown element")?,
        ))?;
        if let Some(parent) = previous {
            editor.add_bond(parent, atom, BondOrder::Single)?;
        }
        previous = Some(atom);
    }
    let (topology, _) = editor.finish()?;
    let topology = Arc::new(topology);
    let options = TrajectoryWriteOptions {
        overwrite_policy: OverwritePolicy::Replace,
        xtc_options: XtcWriteOptions {
            precision: 1000.0,
            ..Default::default()
        },
        ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
    };
    let mut writer = create_trajectory_writer_with(&output, Arc::clone(&topology), &options)?;
    let cell = PeriodicCell::new(
        [
            Vector3::new(2.0, 0.0, 0.0),
            Vector3::new(0.1, 2.1, 0.0),
            Vector3::new(0.2, 0.3, 2.2),
        ],
        [true; 3],
    )?;
    for (step, shift) in [(0, 0.0), (1, 0.01)] {
        let positions = (0..12)
            .map(|index| {
                let index = index as f64;
                Point3::new(
                    0.1 * index + shift,
                    0.2 * index + shift,
                    0.3 * index + shift,
                )
            })
            .collect::<Vec<_>>();
        let mut frame = Geometry::new(Positions::from_nm(positions)?).with_cell(cell);
        frame.set_time(Some(Time::from_ps(step as f64 * 0.25)))?;
        frame.set_step(Some(step));
        writer.write_frame(StructureView::new(&topology, &frame)?)?;
    }
    writer.finish()?;
    Ok(())
}
