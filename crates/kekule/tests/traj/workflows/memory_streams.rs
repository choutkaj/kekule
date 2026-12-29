//! Sampling a trajectory held in memory: frames chosen by index and cut to
//! an atom subset keep each frame's state.

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule::structure::{Forces, Geometry, Positions, StructureSet, Velocities};
use kekule::topology::{AtomSelection, TopologyAtomIndex, TopologyBondIndex};
use kekule::units::Time;

use crate::support::{linear_carbon_topology, time_ordered};

/// Four frames of a three-carbon chain carrying every kind of frame state,
/// at times `0.5 i` ps and steps `10 i`, with the first atom at x = i nm.
fn annotated() -> StructureSet {
    let topology = linear_carbon_topology(3);
    let frames = (0..4_u32).map(|index| {
        let mut geometry = Geometry::new(
            Positions::from_nm([
                Point3::new(f64::from(index), 0.0, 0.0),
                Point3::new(0.1, 0.0, 0.0),
                Point3::new(0.0, 0.1, 0.0),
            ])
            .unwrap(),
        );
        geometry.bind(&topology).unwrap();
        geometry.set_velocities(Some(Velocities::zeros(3))).unwrap();
        geometry.set_forces(Some(Forces::zeros(3))).unwrap();
        geometry.set_cell(Some(
            PeriodicCell::orthorhombic(Vector3::new(2.0, 2.0, 2.0), [true; 3]).unwrap(),
        ));
        geometry
            .set_time(Some(Time::from_ps(f64::from(index) * 0.5)))
            .unwrap();
        geometry.set_step(Some(u64::from(index) * 10));
        let mut properties = geometry.properties_mut();
        properties
            .owner_mut()
            .insert(
                PropertyKey::new("frame").unwrap(),
                PropertyValue::Int(index.into()),
            )
            .unwrap();
        properties
            .atoms_mut()
            .insert(
                PropertyKey::new("atom").unwrap(),
                PropertyColumn::Int(vec![Some(1), None, Some(3)]),
            )
            .unwrap();
        properties
            .bonds_mut()
            .insert(
                PropertyKey::new("bond").unwrap(),
                PropertyColumn::Int(vec![Some(4), Some(5)]),
            )
            .unwrap();
        geometry
    });
    let mut set = time_ordered(topology.clone(), frames.collect::<Vec<_>>());
    set.properties_mut()
        .insert(PropertyKey::new("run").unwrap(), PropertyValue::Int(7))
        .unwrap();
    set
}

#[test]
fn strided_frames_cut_to_atoms_keep_their_state() {
    let set = annotated();
    let ids = set.topology().atom_ids();
    let atoms = AtomSelection::from_atoms(set.shared_topology(), [ids[0], ids[1]]).unwrap();
    let loaded = set
        .select((1..4).step_by(2))
        .unwrap()
        .subset(&atoms)
        .unwrap();

    // Frames 1 and 3, with the first two atoms of each, in their own box,
    // with their own time and step.
    let cell = PeriodicCell::orthorhombic(Vector3::new(2.0, 2.0, 2.0), [true; 3]).unwrap();
    assert_eq!(loaded.len(), 2);
    for (geometry, frame) in loaded.iter().zip([1_u32, 3]) {
        assert_eq!(
            geometry.positions().values().to_vec(),
            [
                Point3::new(f64::from(frame), 0.0, 0.0),
                Point3::new(0.1, 0.0, 0.0)
            ]
        );
        assert_eq!(geometry.cell(), Some(&cell));
        // A subset keeps each geometry's own properties.
        let owner = geometry.properties().owner();
        assert_eq!(owner.len(), 1);
        assert_eq!(
            owner.get(&PropertyKey::new("frame").unwrap()),
            Some(&PropertyValue::Int(frame.into()))
        );
        assert_eq!(
            geometry.velocities().map(|velocities| velocities.len()),
            Some(2)
        );
        assert_eq!(geometry.forces().map(|forces| forces.len()), Some(2));
        assert_eq!(geometry.time(), Some(Time::from_ps(f64::from(frame) * 0.5)));
        assert_eq!(geometry.step(), Some(u64::from(frame) * 10));
    }
    // A subset drops the set's properties.
    assert!(loaded.properties().is_empty());

    // The first two carbons of the chain and the bond between them.
    assert_eq!(loaded.topology().atom_count(), 2);
    assert_eq!(loaded.topology().bond_count(), 1);
    let view = loaded.get(0).unwrap();
    let carbons = view.atoms().collect::<Vec<_>>();
    assert!(carbons.iter().all(|atom| atom.element().symbol() == "C"));
    assert_eq!(
        carbons[0]
            .neighbors()
            .map(|atom| atom.id())
            .collect::<Vec<_>>(),
        [carbons[1].id()]
    );

    // The atom and bond rows of the kept atoms and bond.
    let geometry = loaded.get(1).unwrap();
    let atom_key = PropertyKey::new("atom").unwrap();
    let atom_values = [0, 1].map(|index| {
        geometry
            .properties()
            .atoms()
            .value(&atom_key, TopologyAtomIndex::new(index))
            .unwrap()
    });
    assert_eq!(atom_values, [Some(PropertyValue::Int(1)), None]);
    let bond = geometry
        .properties()
        .bonds()
        .value(
            &PropertyKey::new("bond").unwrap(),
            TopologyBondIndex::new(0),
        )
        .unwrap();
    assert_eq!(bond, Some(PropertyValue::Int(4)));
}
