//! Writes a small strict XYZ file for independent-reader validation.

use std::error::Error;
use std::path::PathBuf;
use std::sync::Arc;

use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::{Geometry, Positions, StructureView};
use kekule::topology::TopologyEditor;
use kekule::xyz::XyzWriteOptions;
use kekule_traj::io::{create_trajectory_writer_with, OverwritePolicy, TrajectoryWriteOptions};
use kekule_traj::{TrajectoryFormat, TrajectoryWriter};

fn main() -> Result<(), Box<dyn Error>> {
    let output = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .ok_or("usage: xyz_interop_writer OUTPUT.xyz")?;
    let mut editor = TopologyEditor::new();
    let mut atoms = Vec::new();
    for symbol in ["O", "H", "H"] {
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
        xyz_options: XyzWriteOptions {
            decimal_places: 8,
            comment: "Kekule XYZ interoperability fixture".into(),
            ..Default::default()
        },
        ..TrajectoryWriteOptions::new(TrajectoryFormat::Xyz)
    };
    let mut writer = create_trajectory_writer_with(&output, Arc::clone(&topology), &options)?;
    for shift in [0.0, 0.1] {
        let frame = Geometry::new(Positions::from_angstrom([
            Point3::new(shift, 0.0, 0.0),
            Point3::new(0.9572 + shift, 0.0, 0.0),
            Point3::new(-0.239_987_2 + shift, 0.927_297, 0.0),
        ])?);
        writer.write_frame(StructureView::new(&topology, &frame)?)?;
    }
    writer.finish()?;
    Ok(())
}
