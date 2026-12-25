//! Unit tests of what only the crate sees: the whole space-group table, and
//! the mate search with the work of a thread set by the test.

use std::collections::{BTreeMap, BTreeSet};
use std::num::NonZeroUsize;

use super::mates::search;
use super::{Crystal, SpaceGroup, SymmetryOperation};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::parallel::{Run, ScopedThreads};
use crate::units::{Quantity, NANOMETER};

fn settings() -> Vec<SpaceGroup> {
    SpaceGroup::tabulated_settings().collect()
}

#[test]
fn the_table_holds_every_space_group() {
    let settings = settings();
    assert_eq!(settings.len(), 532);
    let numbers = settings
        .iter()
        .map(|setting| setting.number().expect("a tabulated setting"))
        .collect::<BTreeSet<_>>();
    assert_eq!(numbers, (1..=230).collect::<BTreeSet<u16>>());
    // The 65 groups without a mirror, glide or inversion.
    let sohncke = settings
        .iter()
        .filter(|setting| setting.is_sohncke())
        .map(|setting| setting.number().unwrap())
        .collect::<BTreeSet<_>>();
    assert_eq!(sohncke.len(), 65);
    for number in [1, 4, 19, 96, 146, 152, 178, 197, 213] {
        assert!(sohncke.contains(&number), "{number}");
    }
    for number in [2, 14, 62, 88, 148, 166, 221, 225, 230] {
        assert!(!sohncke.contains(&number), "{number}");
    }
}

#[test]
fn every_setting_of_a_group_has_as_many_operations() {
    let mut orders = BTreeMap::<u16, BTreeSet<usize>>::new();
    for setting in settings() {
        // A setting on rhombohedral axes has a third of the operations of
        // the same group on hexagonal axes, which are centred.
        let name = setting.name().unwrap();
        let primitive = name.ends_with(":R");
        let order = setting.operations().len() * if primitive { 3 } else { 1 };
        orders
            .entry(setting.number().unwrap())
            .or_default()
            .insert(order);
    }
    // Settings of one group differ in their centring only as the monoclinic
    // and orthorhombic ones do, by at most a factor of four.
    for (number, orders) in &orders {
        let (least, most) = (orders.first().unwrap(), orders.last().unwrap());
        assert!(
            most / least <= 4 && most % least == 0,
            "{number}: {orders:?}"
        );
    }
    let order = |name: &str| SpaceGroup::from_name(name).unwrap().operations().len();
    assert_eq!(order("P 1"), 1);
    assert_eq!(order("P 21 21 21"), 4);
    assert_eq!(order("I 41/a c d :2"), 32);
    assert_eq!(order("R -3 c :H"), 36);
    assert_eq!(order("P 6/m m m"), 24);
    assert_eq!(order("I a -3 d"), 96);
    assert_eq!(order("F m -3 m"), 192);
}

#[test]
fn every_setting_is_a_group_that_starts_with_the_identity() {
    for setting in settings() {
        let name = setting.name().unwrap();
        let operations = setting.operations();
        assert_eq!(operations[0], SymmetryOperation::identity(), "{name}");
        let group = SpaceGroup::from_operations(operations.iter().copied())
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(group.number(), setting.number(), "{name}");
        assert!(group.has_operations_of(&setting), "{name}");
        assert_eq!(group.operations(), operations, "{name}");
    }
}

#[test]
fn settings_with_the_same_operations_are_one_setting() {
    let mut seen = BTreeMap::<Vec<SymmetryOperation>, &str>::new();
    let settings = settings();
    for setting in &settings {
        let mut key = setting
            .operations()
            .iter()
            .map(SymmetryOperation::within_cell)
            .collect::<Vec<_>>();
        key.sort_unstable();
        let name = setting.name().unwrap();
        if let Some(earlier) = seen.insert(key, name) {
            panic!("{name} has the operations of {earlier}");
        }
    }
}

#[test]
fn every_name_reads_its_setting() {
    let mut names = 0;
    for (compact, name) in SpaceGroup::tabulated_names() {
        let group =
            SpaceGroup::from_name(compact).unwrap_or_else(|error| panic!("{compact}: {error}"));
        assert_eq!(group.name(), Some(name), "{compact}");
        names += 1;
    }
    assert!(names > 532, "{names}");
    for setting in settings() {
        let name = setting.name().unwrap();
        assert_eq!(SpaceGroup::from_name(name).unwrap(), setting, "{name}");
    }
}

#[test]
fn every_operation_is_written_as_it_is_read() {
    for setting in settings() {
        for operation in setting.operations() {
            let text = operation.to_string();
            assert_eq!(
                text.parse::<SymmetryOperation>().as_ref(),
                Ok(operation),
                "{text}"
            );
            assert_eq!(
                operation.compose(operation.inverse()),
                SymmetryOperation::identity()
            );
        }
    }
}

#[test]
fn the_search_is_the_same_however_threads_share_the_copies() {
    let cell = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(3.0, 0.0, 0.0),
                Vector3::new(0.0, 4.0, 0.0),
                Vector3::new(0.0, 0.0, 5.0),
            ],
            NANOMETER,
        ),
        [true; 3],
    )
    .unwrap();
    let crystal = Crystal::new(cell, SpaceGroup::from_name("P 21 21 21").unwrap()).unwrap();
    // Points over most of the asymmetric unit, a quarter of the cell, and
    // one on a twofold screw axis's neighbour, so many copies have mates.
    let points = (0..1500_u32)
        .map(|index| {
            let spread = |salt: u32| f64::from((index * salt) % 997) / 997.0;
            Point3::new(1.4 * spread(31), 1.9 * spread(57), 4.8 * spread(83))
        })
        .collect::<Vec<_>>();
    let found = |threads: usize, min_atoms_per_thread: usize| {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).unwrap());
        search(
            &points,
            &crystal,
            0.4,
            Run::new().with_executor(&executor),
            min_atoms_per_thread,
        )
        .unwrap()
    };
    let serial = found(1, usize::MAX);
    assert!(serial.len() > 12, "{} copies", serial.len());
    assert!(serial.iter().all(|copy| !copy.mates.is_empty()));
    // One copy to a thread, a few, and all to one.
    for (threads, min_atoms_per_thread) in [(2, 1), (12, 1), (12, 4000), (5, 1_000_000)] {
        assert_eq!(
            found(threads, min_atoms_per_thread),
            serial,
            "{threads} threads"
        );
    }
    // Copies are in order: by operation, then by cells.
    let order = serial
        .iter()
        .map(|copy| (copy.copy.operation(), copy.copy.translation()))
        .collect::<Vec<_>>();
    let mut sorted = order.clone();
    sorted.sort_unstable();
    assert_eq!(order, sorted);
}
