//! Structure sets: error texts, geometry times and steps, columns of
//! geometry properties, empty selections, selecting from another set, and
//! copy on write.

use std::sync::Arc;

use crate::support::{dense_array_failure, edit_cause, edit_failure, edit_result};
use kekule_core::diagnostics::{
    Countable, EditErrorKind, IndexOutOfRange, LengthMismatch, TopologyMismatch,
};
use kekule_core::math::{Lattice, Matrix3, PeriodicCell, Point3, RigidTransform, Vector3};
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::structure::{Forces, Geometry, Positions, Structure, StructureSet, Velocities};
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_core::units::{Area, Length, Time};

const ATOM0: AtomIndex = AtomIndex::new(0);

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// Carbon monoxide at the origin and 1 nm along x, its carbon, and its bond.
fn carbon_monoxide() -> (Structure, AtomIndex, BondIndex) {
    let mut editor = TopologyEditor::new();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    let bond = editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let topology = Arc::new(editor.finish().unwrap().0);
    let positions = Positions::from_nm([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap();
    (Structure::new(topology, positions).unwrap(), carbon, bond)
}

fn single_atom_topology() -> Topology {
    let mut editor = TopologyEditor::new();
    editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    editor.finish().unwrap().0
}

fn single_position(x: f64) -> Positions {
    Positions::from_nm([Point3::new(x, 0.0, 0.0)]).unwrap()
}

/// Geometries of a one-atom topology at these x positions, unordered.
fn set_at(xs: &[f64]) -> StructureSet {
    StructureSet::from_geometries(
        single_atom_topology(),
        xs.iter().map(|x| Geometry::new(single_position(*x))),
    )
    .unwrap()
}

fn x(set: &StructureSet, geometry: usize) -> f64 {
    set.get(geometry).unwrap().positions().values()[0].x
}

fn xs(set: &StructureSet) -> Vec<f64> {
    (0..set.len()).map(|geometry| x(set, geometry)).collect()
}

fn velocities(x: f64) -> Velocities {
    Velocities::new([Vector3::new(x, 0.0, 0.0)]).unwrap()
}

fn cell() -> PeriodicCell {
    PeriodicCell::orthorhombic(
        (Vector3::new(10.0, 10.0, 10.0)) * Length::from_angstrom(1.0).as_nm(),
        [true; 3],
    )
    .unwrap()
}

fn shares_every_geometry(a: &StructureSet, b: &StructureSet) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b.iter())
            .all(|(a, b)| a.payload().shares_storage_with(b.payload()))
}

#[test]
fn any_geometry_may_carry_site_fields_and_dynamics() {
    let mut set = set_at(&[0.0]);
    let mut geometry = set.get_mut(0).unwrap();
    geometry.set_step(Some(0));
    geometry.set_occupancies(Some(vec![Some(0.5)])).unwrap();
    geometry.set_velocities(Some(velocities(1.0))).unwrap();
    assert_eq!(
        edit_result(geometry.set_forces(Some(Forces::zeros(2)))),
        Err(dense_array_failure(EditErrorKind::LengthMismatch(
            LengthMismatch::new(Countable::Row, 1, 2)
        )))
    );
    let view = set.get(0).unwrap();
    assert_eq!(view.occupancy(ATOM0), Some(0.5));
    assert_eq!(view.step(), Some(0));
    assert_eq!(view.velocities(), Some(&velocities(1.0)));
    assert_eq!(view.forces(), None);
    // A structure keeps the whole geometry, its step and velocities included.
    let structure = view.to_structure();
    assert_eq!(structure.step(), Some(0));
    assert_eq!(structure.occupancy(ATOM0), Some(0.5));
    assert_eq!(structure.velocities(), Some(&velocities(1.0)));
    // A rigid motion rotates the velocities with the positions.
    let turn = Matrix3::from_columns(
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(-1.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    let transform = RigidTransform::new(turn, Vector3::zero()).unwrap();
    let mut geometry = set.get_mut(0).unwrap();
    geometry.apply_rigid_transform(&transform).unwrap();
    assert_eq!(
        geometry.velocities().unwrap().values(),
        &[Vector3::new(0.0, 1.0, 0.0)]
    );
    assert!(set.get_mut(0).unwrap().take_velocities().is_some());
    assert_eq!(set.get(0).unwrap().velocities(), None);
}

/// A V2000 record of one carbon atom at `x` Å, followed by `data`.
fn carbon_record(x: &str, data: &str) -> String {
    format!(
        "\n  kekule            2D\n\n  1  0  0  0  0  0            999 V2000\n\
         {x:>10}    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n\
         {data}$$$$\n"
    )
}

#[test]
fn geometry_views_write_the_sdf_records_they_always_wrote() {
    let options = kekule_io::sdf::SdfWriteOptions::default();
    // One carbon at x = 0 and 0.1 nm: flat, so 2D, with coordinates in Å
    // and no data fields.
    let set = set_at(&[0.0, 0.1]);
    let views = set.iter().collect::<Vec<_>>();
    let written = kekule_io::sdf::write(
        views.iter().map(kekule_io::sdf::SdfRecordSource::structure),
        options,
    )
    .unwrap()
    .0;
    assert_eq!(
        written,
        carbon_record("0.0000", "") + &carbon_record("1.0000", "")
    );

    // A geometry writes its own properties, a real with its unit, as data
    // fields.
    let mut scan = set_at(&[0.0]);
    scan.get_mut(0)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(
            key("angle"),
            PropertyValue::Real {
                value: 30.0,
                unit: PropertyUnit::Degree,
            },
        )
        .unwrap();
    let views = scan.iter().collect::<Vec<_>>();
    let written = kekule_io::sdf::write(
        views.iter().map(kekule_io::sdf::SdfRecordSource::structure),
        options,
    )
    .unwrap()
    .0;
    assert_eq!(
        written,
        carbon_record("0.0000", ">  <angle>\n30.0\n\n>  <angle.unit>\ndeg\n\n")
    );
}

#[test]
fn replacing_a_geometry_replaces_its_time_and_step_too() {
    let mut set = set_at(&[0.0, 1.0]);
    set.get_mut(1).unwrap().set_step(Some(4));
    let mut replacement = Geometry::new(single_position(5.0));
    replacement.set_time(Some(Time::from_ps(2.0))).unwrap();
    let previous = set.replace(1, replacement).unwrap();
    assert_eq!(previous.step(), Some(4));
    assert_eq!(xs(&set), [0.0, 5.0]);
    assert_eq!(set.get(1).unwrap().step(), None);
    assert_eq!(set.get(1).unwrap().time(), Some(Time::from_ps(2.0)));

    let before = set.clone();
    // Two atoms do not bind to a one-atom topology.
    assert_eq!(
        set.replace(0, Geometry::new(Positions::zeros(2)))
            .unwrap_err()
            .kind(),
        &EditErrorKind::InvalidGeometry
    );
    assert_eq!(
        set.replace(2, Geometry::new(single_position(0.0)))
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(
            Countable::Geometry,
            2,
            2
        )))
    );
    assert!(shares_every_geometry(&set, &before));
}

#[test]
fn empty_selections() {
    let mut frames = set_at(&[0.0, 1.0]);
    frames
        .properties_mut()
        .insert(key("run"), PropertyValue::Int(7))
        .unwrap();
    let none = frames.select([]).unwrap();
    assert!(none.is_empty());
    assert_eq!(none.properties(), frames.properties());
    assert_eq!(none.column(&key("run")), None);
    frames.remove(1).unwrap();
    frames.remove(0).unwrap();
    assert!(frames.is_empty());
    assert_eq!(
        frames.remove(0).map_err(|error| error.kind().clone()),
        Err(EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(
            Countable::Geometry,
            0,
            0
        )))
    );
}

#[test]
fn every_error_reads_as_a_sentence() {
    let mut one = set_at(&[0.0]);
    let mut three = set_at(&[0.0, 1.0, 2.0]);
    let (structure, _, _) = carbon_monoxide();
    let other = Structure::new(Arc::new(single_atom_topology()), single_position(0.0)).unwrap();
    let mut energies = StructureSet::from_geometries(
        Arc::new(single_atom_topology()),
        [
            with_energy(0.0, kilojoules(0.0)),
            with_energy(1.0, kilojoules(1.0)),
        ],
    )
    .unwrap();
    let foreign = kekule_core::topology::AtomSelection::all(Arc::new(single_atom_topology()));
    let empty = StructureSet::from_structures(Vec::<Structure>::new()).unwrap_err();
    let invalid = one
        .replace(0, Geometry::new(Positions::zeros(2)))
        .unwrap_err();
    let errors = [
        (
            empty.clone(),
            EditErrorKind::EmptySource,
            "There are no structures to collect.",
        ),
        (
            one.remove(3).unwrap_err(),
            EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Geometry, 3, 1)),
            "Geometry 3 does not exist. There is 1 geometry.",
        ),
        (
            StructureSet::from_structures([structure, other]).unwrap_err(),
            EditErrorKind::TopologyMismatch(TopologyMismatch::Structure),
            "The structure has a different topology layout.",
        ),
        (
            three
                .replace_positions([single_position(0.0)])
                .unwrap_err(),
            EditErrorKind::LengthMismatch(LengthMismatch::new(Countable::Geometry, 3, 1)),
            "There is 1 geometry instead of 3.",
        ),
        (
            energies
                .push(with_energy(2.0, PropertyValue::Int(3)))
                .unwrap_err(),
            EditErrorKind::SetPropertyTypeMismatch {
                key: key("energy"),
                geometry: Some(2),
            },
            "The property \"energy\" of geometry 2 has another type or unit than in the other geometries.",
        ),
        (
            invalid.clone(),
            EditErrorKind::InvalidGeometry,
            "A geometry is invalid.",
        ),
        (
            one.subset(&foreign).unwrap_err(),
            EditErrorKind::Subset,
            "Cannot subset the structure set.",
        ),
    ];
    for (error, kind, text) in errors {
        assert_eq!(error.kind(), &kind, "{error:?}");
        assert_eq!(error.to_string(), text, "{error:?}");
    }
    // Wrapped causes are the error's source.
    use std::error::Error;
    assert!(invalid.source().is_some());
    assert!(empty.source().is_none());
}

#[test]
fn geometry_replacement_rejects_incompatible_geometries_without_changing_state() {
    let (structure, _, _) = carbon_monoxide();
    let topology = structure.shared_topology();
    let mut set = StructureSet::from_geometries(
        Arc::clone(&topology),
        [Geometry::new(structure.positions().clone())],
    )
    .unwrap();
    let original = set.get(0).unwrap().payload().clone();

    let replacement = Geometry::new(Positions::zeros(1));
    let expected = dense_array_failure(EditErrorKind::LengthMismatch(LengthMismatch::new(
        Countable::Row,
        2,
        1,
    )));
    for error in [
        set.replace(0, replacement.clone()).unwrap_err(),
        set.push(replacement).unwrap_err(),
    ] {
        assert_eq!(
            edit_failure(&error),
            (
                EditErrorKind::InvalidGeometry,
                "A geometry is invalid.".to_owned()
            )
        );
        assert_eq!(edit_failure(edit_cause(&error)), expected);
    }
    assert_eq!(set.len(), 1);
    let member = set.get(0).unwrap();
    assert_eq!(member.payload(), &original);
    assert_eq!(member.positions().len(), topology.atom_count());

    for index in [1, usize::MAX] {
        assert_eq!(
            set.replace(index, original.clone())
                .map_err(|error| error.kind().clone()),
            Err(EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(
                Countable::Geometry,
                index,
                1
            )))
        );
        assert!(set.get_mut(index).is_none());
    }
    let mut empty = StructureSet::new(topology);
    assert_eq!(
        empty
            .replace(0, original.clone())
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(
            Countable::Geometry,
            0,
            0
        )))
    );
    assert!(empty.is_empty());
    assert_eq!(set.replace(0, original.clone()).unwrap(), original);
}

#[test]
fn geometry_replacement_publishes_the_whole_geometry() {
    let (structure, _, _) = carbon_monoxide();
    let topology = structure.shared_topology();
    let original = Geometry::new(structure.positions().clone());
    let mut set =
        StructureSet::from_geometries(Arc::clone(&topology), [original.clone(), original]).unwrap();
    let score = key("score");
    set.properties_mut()
        .insert(score.clone(), PropertyValue::Int(9))
        .unwrap();
    let set_properties = set.properties().clone();
    let original = set.get(0).unwrap().payload().clone();
    let mut replacement = Geometry::new(Positions::zeros(2));
    replacement.set_cell(Some(cell()));
    replacement
        .properties_mut()
        .owner_mut()
        .insert(score.clone(), PropertyValue::Int(1))
        .unwrap();
    replacement
        .properties_mut()
        .atoms_mut()
        .set_value(score, ATOM0, Some(PropertyValue::Int(2)))
        .unwrap();

    assert_eq!(set.replace(1, replacement.clone()).unwrap(), original);
    assert_eq!(set.len(), 2);
    assert_eq!(set.properties(), &set_properties);
    assert_eq!(set.get(0).unwrap().payload(), &original);
    let member = set.get(1).unwrap();
    assert!(Arc::ptr_eq(&member.shared_topology(), &topology));
    assert_eq!(member.positions(), replacement.positions());
    assert_eq!(member.cell(), replacement.cell());
    assert_eq!(
        member.properties().owner(),
        replacement.properties().owner()
    );
    assert_eq!(
        member.properties().atoms(),
        replacement.properties().atoms()
    );
    assert_eq!(member.to_structure().positions(), replacement.positions());
}

#[test]
fn sets_select_chosen_geometries_of_another_set_without_consuming_it() {
    let (structure, carbon, _) = carbon_monoxide();
    let frames = (0..5).map(|index| {
        let mut geometry = Geometry::new(
            Positions::from_nm([Point3::new(index as f64, 0.0, 0.0), Point3::origin()]).unwrap(),
        );
        geometry.set_velocities(Some(Velocities::zeros(2))).unwrap();
        geometry
    });
    let mut trajectory =
        StructureSet::from_geometries(structure.shared_topology(), frames).unwrap();
    trajectory
        .properties_mut()
        .insert(key("run"), PropertyValue::Int(7))
        .unwrap();
    // The copy keeps the set properties.
    assert_eq!(
        trajectory.select([2]).unwrap().properties(),
        trajectory.properties()
    );

    // Leave out equilibration and take every second geometry.
    let sampled = trajectory.select((1..5).step_by(2)).unwrap();
    assert_eq!(trajectory.len(), 5);
    let geometries = sampled
        .iter()
        .map(|geometry| geometry.positions().values()[0].x)
        .collect::<Vec<_>>();
    assert_eq!(geometries, [1.0, 3.0]);
    assert!(sampled
        .get(0)
        .unwrap()
        .shares_storage_with(&trajectory.get(1).unwrap()));

    let atoms =
        kekule_core::topology::AtomSelection::from_atoms(structure.shared_topology(), [carbon])
            .unwrap();
    let subset = trajectory.select([4]).unwrap().subset(&atoms).unwrap();
    assert_eq!(subset.topology().atom_count(), 1);
    assert_eq!(subset.get(0).unwrap().positions().len(), 1);

    assert_eq!(
        trajectory.select([5]).unwrap_err().kind(),
        &EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Geometry, 5, 5))
    );
}

#[test]
fn editing_one_geometry_of_a_shared_set_copies_that_geometry_alone() {
    let original = StructureSet::from_geometries(
        single_atom_topology(),
        (0..3).map(|_| Geometry::new(single_position(0.0))),
    )
    .unwrap();
    let mut copy = original.clone();
    let moved = Point3::new(5.0, 0.0, 0.0);
    copy.get_mut(1)
        .unwrap()
        .set_position_at(ATOM0, moved)
        .unwrap();
    copy.get_mut(2)
        .unwrap()
        .set_b_factor(ATOM0, Some(Area::from_angstrom2(1.0)))
        .unwrap();

    assert_eq!(x(&copy, 1), 5.0);
    assert_eq!(x(&original, 1), 0.0);
    assert!(original.get(2).unwrap().b_factors().is_none());
    assert!(copy.get(2).unwrap().b_factors().is_some());
    for (geometry, shared) in [(0, true), (1, false), (2, false)] {
        assert_eq!(
            copy.get(geometry)
                .unwrap()
                .payload()
                .shares_storage_with(original.get(geometry).unwrap().payload()),
            shared,
            "geometry {geometry}"
        );
    }

    // Transforms and position replacement leave the original unchanged.
    let mut transformed = original.clone();
    let shift = RigidTransform::new(Matrix3::identity(), Vector3::new(2.0, 0.0, 0.0)).unwrap();
    transformed
        .get_mut(0)
        .unwrap()
        .apply_rigid_transform(&shift)
        .unwrap();
    assert_eq!(x(&transformed, 0), 2.0);
    let mut replaced = original.clone();
    replaced
        .replace_positions((0..3).map(|index| single_position(f64::from(index) + 7.0)))
        .unwrap();
    assert_eq!(x(&replaced, 2), 9.0);
    assert_eq!(
        (0..3)
            .map(|geometry| x(&original, geometry))
            .collect::<Vec<_>>(),
        [0.0; 3]
    );

    // An edit that fails after copying changes neither set.
    let mut failed = original.clone();
    assert!(failed
        .get_mut(0)
        .unwrap()
        .set_positions(&[Point3::origin(); 2])
        .is_err());
    assert_eq!(
        failed.get(0).unwrap().payload(),
        original.get(0).unwrap().payload()
    );
}

#[test]
fn a_rigid_move_carries_the_cell_so_atoms_keep_their_fractional_coordinates() {
    let topology = Arc::new(
        kekule_chem::smiles::read("O.O.O.O.O.O", &Default::default())
            .unwrap()
            .topology,
    );
    let points = vec![
        Point3::new(0.3, 0.4, 0.5),
        Point3::new(1.7, -0.2, 2.1),
        Point3::new(-0.6, 1.1, 0.9),
        Point3::new(2.4, 2.0, -0.3),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.2, 1.3, 1.4),
    ];
    let cell = PeriodicCell::new(
        [
            Vector3::new(2.0, 0.0, 0.0),
            Vector3::new(0.4, 1.8, 0.0),
            Vector3::new(-0.3, 0.5, 2.2),
        ],
        [true; 3],
    )
    .unwrap()
    .with_origin(Point3::new(0.5, -1.0, 0.25))
    .unwrap();
    let mut structure = Structure::new(topology, Positions::from_nm(points.clone()).unwrap())
        .unwrap()
        .with_cell(cell);
    let fractional = |structure: &Structure| {
        let lattice = Lattice::new(*structure.cell().unwrap()).unwrap();
        structure
            .positions()
            .values()
            .iter()
            .map(|point| lattice.fractional_point(*point).unwrap())
            .collect::<Vec<_>>()
    };
    let before = fractional(&structure);
    let (sin, cos) = 0.7_f64.sin_cos();
    let transform = RigidTransform::new(
        Matrix3::from_columns(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, cos, sin),
            Vector3::new(0.0, -sin, cos),
        ),
        Vector3::new(-3.0, 1.25, 4.5),
    )
    .unwrap();
    structure
        .geometry_mut()
        .apply_rigid_transform(&transform)
        .unwrap();
    let moved = *structure.cell().unwrap();
    let origin = transform.transform_point(Point3::new(0.5, -1.0, 0.25));
    assert!((moved.origin() - origin).norm() < 1e-12);
    for (after, before) in fractional(&structure).iter().zip(&before) {
        for axis in 0..3 {
            assert!(
                (after[axis] - before[axis]).abs() < 1e-12,
                "{after:?}, {before:?}"
            );
        }
    }
}

fn ps(value: f64) -> Time {
    Time::from_ps(value)
}

/// The times and steps of the geometries of `set`.
fn times_and_steps(set: &StructureSet) -> Vec<(Option<Time>, Option<u64>)> {
    set.iter()
        .map(|geometry| (geometry.time(), geometry.step()))
        .collect()
}

#[test]
fn each_geometry_carries_its_own_time_and_step() {
    let mut set = set_at(&[0.0, 1.0, 2.0]);
    for (index, (time, step)) in [(0.0, 0), (2.0, 10), (4.0, 20)].into_iter().enumerate() {
        let mut geometry = set.get_mut(index).unwrap();
        geometry.set_time(Some(ps(time))).unwrap();
        geometry.set_step(Some(step));
    }
    // A time must be finite; a refused time changes nothing.
    for time in [f64::NAN, f64::INFINITY] {
        assert_eq!(
            edit_result(set.get_mut(0).unwrap().set_time(Some(ps(time)))),
            Err((
                EditErrorKind::NonFinite { index: None },
                "The time is not finite.".to_owned()
            ))
        );
    }
    assert_eq!(set.get(0).unwrap().time(), Some(ps(0.0)));
    // Selecting and removing carry each geometry's time and step along.
    let reversed = set.select([2, 0]).unwrap();
    assert_eq!(xs(&reversed), [2.0, 0.0]);
    assert_eq!(
        times_and_steps(&reversed),
        [(Some(ps(4.0)), Some(20)), (Some(ps(0.0)), Some(0))]
    );
    let removed = set.remove(1).unwrap();
    assert_eq!((removed.time(), removed.step()), (Some(ps(2.0)), Some(10)));
    assert_eq!(
        times_and_steps(&set),
        [(Some(ps(0.0)), Some(0)), (Some(ps(4.0)), Some(20))]
    );
    // A new geometry states whatever it has, each geometry on its own.
    let mut untimed = Geometry::new(single_position(3.0));
    untimed.set_step(Some(30));
    assert_eq!(set.push(untimed), Ok(2));
    assert_eq!(set.get(2).unwrap().time(), None);
    set.get_mut(2).unwrap().set_step(None);
    assert_eq!(set.get(2).unwrap().step(), None);
    // A time and a step are part of the geometry.
    let mut timed = Geometry::new(single_position(0.0));
    timed.set_time(Some(ps(1.0))).unwrap();
    assert_ne!(timed, Geometry::new(single_position(0.0)));
}

/// A one-atom geometry at `x` with its own property `energy`.
fn with_energy(x: f64, value: PropertyValue) -> Geometry {
    let mut geometry = Geometry::new(single_position(x));
    geometry
        .properties_mut()
        .owner_mut()
        .insert(key("energy"), value)
        .unwrap();
    geometry
}

fn kilojoules(value: f64) -> PropertyValue {
    PropertyValue::Real {
        value,
        unit: PropertyUnit::KilojoulePerMole,
    }
}

#[test]
fn each_own_property_key_has_one_type_and_unit_across_the_set() {
    let energy = key("energy");
    let topology = Arc::new(single_atom_topology());
    let mut set = StructureSet::from_geometries(
        Arc::clone(&topology),
        [
            with_energy(0.0, kilojoules(0.0)),
            Geometry::new(single_position(1.0)),
            with_energy(2.0, kilojoules(2.0)),
        ],
    )
    .unwrap();
    // A column reads the key across the set; a geometry without it is a gap.
    assert_eq!(
        set.column(&energy),
        Some(PropertyColumn::Real {
            unit: PropertyUnit::KilojoulePerMole,
            values: vec![Some(0.0), None, Some(2.0)],
        })
    );
    // Set properties are no geometry properties.
    set.properties_mut()
        .insert(key("run"), PropertyValue::Int(7))
        .unwrap();
    assert_eq!(set.column(&key("run")), None);

    // An edit to another type or unit, even a convertible one, is refused
    // and changes nothing.
    let before = format!("{set:?}");
    let kilocalories = PropertyValue::Real {
        value: 1.0,
        unit: PropertyUnit::KilocaloriePerMole,
    };
    for value in [PropertyValue::Int(3), kilocalories.clone()] {
        for index in [0, 1] {
            assert_eq!(
                set.get_mut(index)
                    .unwrap()
                    .properties_mut()
                    .owner_mut()
                    .insert(energy.clone(), value.clone())
                    .map_err(|error| error.kind().clone()),
                Err(EditErrorKind::SetPropertyTypeMismatch {
                    key: energy.clone(),
                    geometry: None,
                })
            );
        }
    }
    let other = with_energy(1.0, PropertyValue::Int(3)).properties().clone();
    assert!(matches!(
        set.get_mut(1).unwrap().set_properties(other).map_err(|error| error.kind().clone()),
        Err(EditErrorKind::SetPropertyTypeMismatch { key, geometry: None })
            if key == energy
    ));
    assert_eq!(format!("{set:?}"), before);

    // A geometry entering with another type is refused.
    let mismatched = with_energy(3.0, PropertyValue::Int(3));
    assert_eq!(
        set.push(mismatched.clone())
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::SetPropertyTypeMismatch {
            key: energy.clone(),
            geometry: Some(3),
        })
    );
    assert_eq!(
        set.replace(1, mismatched.clone())
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::SetPropertyTypeMismatch {
            key: energy.clone(),
            geometry: Some(1),
        })
    );
    assert_eq!(
        StructureSet::from_geometries(
            Arc::clone(&topology),
            [with_energy(0.0, kilojoules(0.0)), mismatched.clone()],
        )
        .unwrap_err()
        .kind(),
        &EditErrorKind::SetPropertyTypeMismatch {
            key: energy.clone(),
            geometry: Some(1),
        }
    );
    assert_eq!(format!("{set:?}"), before);

    // A key that one geometry alone has may change type there, and a key no
    // geometry has any longer may take any type.
    set.remove(2).unwrap();
    set.get_mut(0)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(energy.clone(), PropertyValue::Int(5))
        .unwrap();
    assert_eq!(
        set.column(&energy),
        Some(PropertyColumn::Int(vec![Some(5), None]))
    );
    set.get_mut(0).unwrap().properties_mut().clear();
    assert_eq!(set.column(&energy), None);
    set.push(with_energy(2.0, kilocalories)).unwrap();
    assert_eq!(
        set.replace(2, mismatched),
        Ok(with_energy(
            2.0,
            PropertyValue::Real {
                value: 1.0,
                unit: PropertyUnit::KilocaloriePerMole,
            }
        ))
    );
    // A selection keeps the rule for the geometries it holds.
    let mut alone = set.select([0]).unwrap();
    alone
        .get_mut(0)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(energy.clone(), kilojoules(1.0))
        .unwrap();
    assert_eq!(
        set.get_mut(0)
            .unwrap()
            .properties_mut()
            .owner_mut()
            .insert(energy.clone(), kilojoules(1.0))
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::SetPropertyTypeMismatch {
            key: energy,
            geometry: None
        })
    );
}

/// Geometries with velocities and occupancies, decoded fresh on every call.
fn decoded(index: usize) -> Geometry {
    let mut geometry = Geometry::new(
        Positions::from_nm([Point3::new(index as f64, 0.0, 0.0), Point3::origin()]).unwrap(),
    );
    geometry.set_velocities(Some(Velocities::zeros(2))).unwrap();
    geometry
        .set_occupancies(Some(vec![Some(0.5), None]))
        .unwrap();
    geometry
}

#[test]
fn clearing_velocities_and_forces_keeps_geometries_without_them_shared() {
    let (structure, _, _) = carbon_monoxide();
    let mut set =
        StructureSet::from_geometries(structure.shared_topology(), (0..2).map(decoded)).unwrap();
    set.get_mut(1).unwrap().take_velocities();
    let bare = set.get(1).unwrap().payload().clone();
    set.get_mut(0)
        .unwrap()
        .set_forces(Some(Forces::zeros(2)))
        .unwrap();
    set.clear_velocities_and_forces();
    for geometry in &set {
        assert!(geometry.velocities().is_none() && geometry.forces().is_none());
    }
    assert!(set.get(1).unwrap().shares_storage_with(&bare));
    assert_eq!(
        set.get(0).unwrap().occupancies(),
        Some([Some(0.5), None].as_slice())
    );
}

#[test]
fn structure_views_borrow_their_geometry_whole() {
    let topology = Arc::new(single_atom_topology());
    let mut geometry = Geometry::new(single_position(0.0));
    geometry.set_velocities(Some(Velocities::zeros(1))).unwrap();
    geometry.set_step(Some(4));
    let set = StructureSet::from_geometries(
        Arc::clone(&topology),
        [Geometry::new(single_position(0.0)), geometry],
    )
    .unwrap();
    let view = set.get(1).unwrap();
    assert!(Arc::ptr_eq(&view.shared_topology(), &topology));
    assert_eq!(view.velocities(), Some(&Velocities::zeros(1)));
    assert_eq!(view.forces(), None);
    assert_eq!(view.step(), Some(4));
    assert_eq!(set.get(0).unwrap().velocities(), None);
    // Materializing a geometry as a structure keeps all of it.
    let structure = view.to_structure();
    assert_eq!(structure.velocities(), Some(&Velocities::zeros(1)));
    assert_eq!(structure.step(), Some(4));
    assert_eq!(structure.as_structure_view().step(), Some(4));
    // A view binds only a geometry of the topology's atoms.
    assert!(matches!(
        kekule_core::structure::StructureView::new(&topology, &Geometry::new(Positions::zeros(2)))
            .map_err(|error| crate::support::is_dense_array_failure(&error)),
        Err(true)
    ));
}

#[test]
fn constructors_refuse_mismatched_geometries_and_layouts() {
    let error = StructureSet::from_geometries(
        single_atom_topology(),
        [
            Geometry::new(single_position(0.0)),
            Geometry::new(Positions::zeros(2)),
        ],
    )
    .unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::InvalidGeometry);
    assert_eq!(
        edit_failure(edit_cause(&error)),
        dense_array_failure(EditErrorKind::LengthMismatch(LengthMismatch::new(
            Countable::Row,
            1,
            2
        )))
    );
    let (structure, _, _) = carbon_monoxide();
    let other = Structure::new(Arc::new(single_atom_topology()), single_position(0.0)).unwrap();
    assert_eq!(
        edit_failure(&StructureSet::from_structures([structure, other]).unwrap_err()),
        (
            EditErrorKind::TopologyMismatch(TopologyMismatch::Structure),
            TopologyMismatch::Structure.to_string()
        )
    );
}

#[test]
fn failed_and_empty_geometry_edits_keep_the_storage_shared() {
    let shared = Geometry::new(single_position(0.0)).with_cell(cell());
    let mut geometry = shared.clone();
    assert!(geometry.set_positions(&[Point3::origin(); 2]).is_err());
    assert!(geometry
        .set_position_at(AtomIndex::new(1), Point3::origin())
        .is_err());
    assert!(geometry
        .set_occupancy(AtomIndex::new(1), Some(0.5))
        .is_err());
    assert!(geometry
        .set_occupancies(Some(vec![Some(f64::NAN)]))
        .is_err());
    assert!(geometry.set_velocities(Some(Velocities::zeros(2))).is_err());
    geometry.set_velocities(None).unwrap();
    geometry.set_forces(None).unwrap();
    assert_eq!(geometry.take_velocities(), None);
    geometry.set_cell(Some(cell()));
    assert!(geometry.shares_storage_with(&shared));
    // A successful edit copies this geometry alone.
    geometry.set_cell(None);
    assert!(!geometry.shares_storage_with(&shared));
    assert_eq!(shared.cell(), Some(&cell()));

    // The same through a set's guard.
    let mut set = StructureSet::from_geometries(single_atom_topology(), [shared.clone()]).unwrap();
    let before = set.clone();
    assert!(set
        .get_mut(0)
        .unwrap()
        .set_occupancies(Some(vec![Some(1.0), Some(1.0)]))
        .is_err());
    set.get_mut(0).unwrap().set_cell(Some(cell()));
    assert!(shares_every_geometry(&set, &before));
}

#[test]
fn structures_reject_rows_of_other_dimensions() {
    let structure = Structure::new(
        kekule_chem::smiles::read("CO", &Default::default())
            .unwrap()
            .topology,
        Positions::from_nm([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    let one_row = Positions::from_nm([Point3::new(1.0, 0.0, 0.0)]).unwrap();
    assert_eq!(
        edit_failure(&Structure::new(structure.shared_topology(), one_row).unwrap_err()),
        dense_array_failure(EditErrorKind::LengthMismatch(LengthMismatch::new(
            Countable::Row,
            2,
            1
        )))
    );
}

#[test]
fn structure_view_materialization_clones_geometry_and_shares_topology() {
    let mut source = Structure::new(single_atom_topology(), single_position(1.0)).unwrap();
    let topology = source.shared_topology();
    let score = key("score");
    let atom = topology.atom_ids().next().unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(score.clone(), ATOM0, Some(PropertyValue::Int(4)))
        .unwrap();
    let owned = source.as_structure_view().to_structure();

    assert!(Arc::ptr_eq(&owned.shared_topology(), &topology));
    assert_eq!(owned, source);
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(score.clone(), ATOM0, Some(PropertyValue::Int(8)))
        .unwrap();
    source
        .set_position(atom, Point3::new(9.0, 0.0, 0.0))
        .unwrap();
    assert_eq!(
        owned.properties().atoms().value(&score, ATOM0).unwrap(),
        Some(PropertyValue::Int(4))
    );
    assert_eq!(owned.position(atom).unwrap().x, 1.0);
}

#[test]
fn rigid_transforms_move_structures_and_geometries_with_their_cells() {
    use kekule_core::math::{Matrix3, RigidTransform};
    let topology = Arc::new(single_atom_topology());
    let box_cell = PeriodicCell::orthorhombic(Vector3::new(1.0, 2.0, 3.0), [true; 3]).unwrap();
    let mut structure = Structure::new(Arc::clone(&topology), single_position(1.0)).unwrap();
    structure.geometry_mut().set_cell(Some(box_cell));
    // A quarter turn about z followed by a 2 nm shift along x.
    let turn = Matrix3::from_columns(
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(-1.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    let transform = RigidTransform::new(turn, Vector3::new(2.0, 0.0, 0.0)).unwrap();
    let mut members = StructureSet::from_structures([structure.clone()]).unwrap();
    let mut trajectory = StructureSet::from_geometries(
        Arc::clone(&topology),
        [Geometry::new(single_position(1.0)).with_cell(box_cell)],
    )
    .unwrap();

    structure
        .geometry_mut()
        .apply_rigid_transform(&transform)
        .unwrap();
    for set in [&mut members, &mut trajectory] {
        set.get_mut(0)
            .unwrap()
            .apply_rigid_transform(&transform)
            .unwrap();
    }

    assert_eq!(
        structure.positions().values(),
        &[Point3::new(2.0, 1.0, 0.0)]
    );
    assert_eq!(
        structure.cell().unwrap().vectors(),
        [
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(-2.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 3.0),
        ]
    );
    for view in [members.get(0).unwrap(), trajectory.get(0).unwrap()] {
        assert_eq!(view.positions(), structure.positions());
        assert_eq!(view.cell(), structure.cell());
    }
}
