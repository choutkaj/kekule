//! Writes a small canonical DCD file for independent-reader validation.

use std::error::Error;
use std::path::PathBuf;
use std::sync::Arc;

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::{Geometry, Positions, StructureView};
use kekule::topology::TopologyEditor;
use kekule::units::Length;
use kekule_traj::io::dcd::DcdWriteOptions;
use kekule_traj::io::{create_trajectory_writer_with, OverwritePolicy, TrajectoryWriteOptions};
use kekule_traj::{TrajectoryFormat, TrajectoryWriter};

fn main() -> Result<(), Box<dyn Error>> {
    let output = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .ok_or("usage: dcd_interop_writer OUTPUT.dcd")?;
    let mut editor = TopologyEditor::new();
    let mut atoms = Vec::new();
    for symbol in ["C", "H", "O"] {
        atoms.push(editor.add_atom(Atom::new(
            Element::from_symbol(symbol).ok_or("unknown element")?,
        ))?);
    }
    editor.add_bond(atoms[0], atoms[1], BondOrder::Single)?;
    editor.add_bond(atoms[0], atoms[2], BondOrder::Single)?;
    let (topology, _) = editor.finish()?;
    let topology = Arc::new(topology);
    let options = TrajectoryWriteOptions {
        overwrite_policy: OverwritePolicy::Replace,
        dcd_options: DcdWriteOptions {
            unit_cells: true,
            start_step: 0,
            step_interval: 1,
            ..Default::default()
        },
        ..TrajectoryWriteOptions::new(TrajectoryFormat::Dcd)
    };
    let mut writer = create_trajectory_writer_with(&output, Arc::clone(&topology), &options)?;
    let cell = PeriodicCell::new(
        ([
            Vector3::new(10.0, 0.0, 0.0),
            Vector3::new(1.0, 11.0, 0.0),
            Vector3::new(2.0, 3.0, 12.0),
        ])
        .map(|vector| vector * Length::from_angstrom(1.0).as_nm()),
        [true; 3],
    )?;
    for (step, shift) in [(0, 0.0), (1, 1.0)] {
        let mut frame = Geometry::new(Positions::from_angstrom([
            Point3::new(0.0 + shift, 1.0, 2.0),
            Point3::new(3.0 + shift, 4.0, 5.0),
            Point3::new(6.0 + shift, 7.0, 8.0),
        ])?)
        .with_cell(cell);
        frame.set_step(Some(step));
        writer.write_frame(StructureView::new(&topology, &frame)?)?;
    }
    writer.finish()?;
    Ok(())
}
