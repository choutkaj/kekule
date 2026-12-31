//! Coordinate files address topology atoms in source atom-row order.

use std::fs;
use std::path::PathBuf;
use std::sync::Arc;

use kekule::math::Point3;
use kekule::mmcif;
use kekule::structure::Positions;
use kekule_traj::io::{read_structure_set, write_structure_set};

use crate::support::{time_ordered, Frame};

// A covalent link joins the first and third atom-site rows into one molecule,
// so molecule-major numbering would move the water between the carbons.
const LINKED_ROWS: &str = r#"
data_linked_rows
loop_
_entity.id
_entity.type
1 non-polymer
2 water
3 non-polymer
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
C 3
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
HETATM 1 C C1 LIG A 1 . 0.0 0.0 0.0
HETATM 2 O O HOH B 2 . 10.0 0.0 0.0
HETATM 3 C C1 LG2 C 3 . 1.5 0.0 0.0
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_atom_id
link-1 covale A C1 C C1
"#;

const ROW_ELEMENTS: [&str; 3] = ["C", "O", "C"];
const ROW_X: [f64; 3] = [0.0, 10.0, 1.5];

struct TemporaryPath(PathBuf);

impl Drop for TemporaryPath {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn row_x(points: &[Point3]) -> Vec<f64> {
    points
        .iter()
        .map(|point| (point.x * 1.0e4).round() / 1.0e3)
        .collect()
}

#[test]
fn mmcif_topology_reads_external_coordinates_in_atom_site_order() {
    let interpretation = (mmcif::parse_str(LINKED_ROWS, Default::default()).unwrap())
        .interpret(Default::default())
        .unwrap();
    let topology = interpretation.structure().shared_topology();
    assert_eq!(topology.molecule_count(), 2);
    let molecules = topology
        .atom_ids()
        .map(|atom| topology.molecule_of(atom).unwrap().index())
        .collect::<Vec<_>>();
    assert_eq!(molecules[0], molecules[2]);
    assert_ne!(molecules[0], molecules[1]);
    assert_eq!(
        topology
            .atoms()
            .map(|(_, atom)| atom.element().symbol())
            .collect::<Vec<_>>(),
        ROW_ELEMENTS
    );
    assert_eq!(
        row_x(interpretation.structure().positions().values()),
        ROW_X
    );

    // An engine writes coordinates in the structure file's row order. DCD
    // carries no atom identity, so write it through an unrelated topology.
    let external = kekule::smiles::read("C.O.C", &Default::default())
        .unwrap()
        .topology;
    let rows = ROW_X.map(|x| Point3::new(x, 0.0, 0.0)).to_vec();
    let mut frame = Frame::new(Positions::from_angstrom(rows).unwrap());
    frame.set_step(Some(0));
    let path = TemporaryPath(
        std::env::temp_dir().join(format!("kekule-atom-order-{}.dcd", std::process::id())),
    );
    write_structure_set(
        &path.0,
        &time_ordered(external, [frame]),
        Default::default(),
    )
    .unwrap();

    let loaded = read_structure_set(&path.0, Arc::clone(&topology), Default::default()).unwrap();
    let frame = loaded.get(0).unwrap();
    assert_eq!(row_x(frame.positions().values()), ROW_X);
    for (atom, element) in topology.atom_ids().zip(ROW_ELEMENTS) {
        assert_eq!(
            frame.topology().atom(atom).unwrap().element().symbol(),
            element
        );
    }
}
