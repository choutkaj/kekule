use kekule_chem::{perception::Perception, smiles, structure::measure::BondDihedral};
use kekule_core::{
    math::Point3,
    structure::{Positions, Structure},
};

use crate::frames::{time_ordered, Frame};

#[test]
fn trajectory_frames_keep_the_same_tied_references_through_degenerate_geometry() {
    let molecule = smiles::read("CC(C)C(C)C", &Default::default())
        .unwrap()
        .topology;
    let perception = Perception::of(&molecule).unwrap();
    let points = [
        Point3::new(1.0, 0.0, 0.0),
        Point3::origin(),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 1.0),
        Point3::new(1.0, 1.0, 0.0),
    ];
    let structure = Structure::new(molecule, Positions::from_nm(points).unwrap()).unwrap();
    let topology = structure.shared_topology();
    let axis = structure.topology().bond_ids().nth(2).unwrap();
    let definition =
        BondDihedral::new(topology.clone(), &perception, axis, Default::default()).unwrap();
    let atoms = definition.atoms().unwrap();
    assert_eq!(
        atoms,
        [
            structure.topology().atom_ids().next().unwrap(),
            structure.topology().atom_ids().nth(1).unwrap(),
            structure.topology().atom_ids().nth(3).unwrap(),
            structure.topology().atom_ids().nth(4).unwrap()
        ]
    );
    let mut degenerate = points;
    degenerate[0] = Point3::new(0.0, -1.0, 0.0);
    let mut rotated = points;
    rotated[0] = Point3::new(-1.0, 0.0, 0.0);
    let frames =
        [points, degenerate, rotated].map(|points| Frame::new(Positions::from_nm(points).unwrap()));
    let trajectory = time_ordered(topology, frames);
    let angles = trajectory
        .iter()
        .map(|frame| {
            let view = frame;
            let prepared = definition.measure(view).unwrap();
            assert_eq!(
                prepared,
                kekule_chem::structure::measure::bond_dihedral(view, &perception, axis).unwrap()
            );
            assert_eq!(
                BondDihedral::new(
                    view.shared_topology(),
                    &perception,
                    axis,
                    Default::default()
                )
                .unwrap()
                .atoms(),
                Some(atoms)
            );
            prepared.map(|q| q.as_radians())
        })
        .collect::<Vec<_>>();
    assert!((angles[0].unwrap() + std::f64::consts::FRAC_PI_2).abs() < 1e-12);
    assert_eq!(angles[1], None);
    assert!((angles[2].unwrap() - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
}
