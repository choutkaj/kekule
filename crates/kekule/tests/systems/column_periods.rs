//! The periods of a structure set's periodic columns: a period is a valid
//! circle, a periodic column stays real numbers of its dimension, and every
//! operation that keeps columns keeps the periods, the native format
//! included.

use std::sync::Arc;

use kekule::math::Point3;
use kekule::native::{self, NativeReadOptions};
use kekule::properties::PropertyTable;
use kekule::properties::{Period, PropertyColumn, PropertyError, PropertyKey, PropertyValue};
use kekule::structure::{
    Geometry, GeometryIndex, GeometryView, Order, Positions, StructureSet, StructureSetDescription,
    StructureSetError, StructureSetRead, StructureSetReadError,
};
use kekule::topology::{AtomSelection, Topology, TopologyAtomIndex};
use kekule::traj::{Processed, ProcessingSteps};
use kekule::units::{Quantity, DEGREE, KILOJOULE_PER_MOLE, NANOMETER, RADIAN};

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

fn water() -> Arc<Topology> {
    kekule::smiles::to_topology("O").unwrap()
}

fn degrees() -> Period {
    Period::new(Quantity::new(-180.0, DEGREE), Quantity::new(180.0, DEGREE)).unwrap()
}

/// Three water geometries with a dihedral in degrees and an energy.
fn set_with_dihedral() -> StructureSet {
    let topology = water();
    let geometries = (0..3).map(|index| {
        let points = vec![Point3::new(f64::from(index), 0.0, 0.0); topology.atom_count()];
        Geometry::new(Positions::new(Quantity::new(points, NANOMETER)).unwrap())
    });
    let mut set = StructureSet::from_geometries(Arc::clone(&topology), geometries).unwrap();
    let mut columns = set.columns_mut();
    columns
        .insert(
            key("cv.phi"),
            PropertyColumn::Real {
                unit: DEGREE,
                values: vec![Some(179.0), None, Some(-179.0)],
            },
        )
        .unwrap();
    columns
        .insert(
            key("energy"),
            PropertyColumn::Real {
                unit: KILOJOULE_PER_MOLE,
                values: vec![Some(-1.0), Some(-2.0), Some(-3.0)],
            },
        )
        .unwrap();
    set.set_period(key("cv.phi"), Some(degrees())).unwrap();
    set
}

#[test]
fn a_period_is_a_finite_circle_in_one_unit() {
    let period = degrees();
    assert_eq!(period.min(), Quantity::new(-180.0, DEGREE));
    assert_eq!(period.max(), Quantity::new(180.0, DEGREE));
    assert_eq!(period.length(), Quantity::new(360.0, DEGREE));
    assert_eq!(period.unit(), DEGREE);
    // The end converts to the start's unit.
    let mixed = Period::new(
        Quantity::new(0.0, DEGREE),
        Quantity::new(std::f64::consts::PI, RADIAN),
    )
    .unwrap();
    assert_eq!(mixed.unit(), DEGREE);
    assert!((mixed.max().value() - 180.0).abs() < 1e-12);

    let empty = Period::new(Quantity::new(1.0, DEGREE), Quantity::new(1.0, DEGREE));
    assert_eq!(empty.unwrap_err(), PropertyError::InvalidPeriod);
    assert_eq!(
        PropertyError::InvalidPeriod.to_string(),
        "The start of the period is not below its end."
    );
    let reversed = Period::new(Quantity::new(180.0, DEGREE), Quantity::new(-180.0, DEGREE));
    assert_eq!(reversed.unwrap_err(), PropertyError::InvalidPeriod);
    let infinite = Period::new(
        Quantity::new(0.0, DEGREE),
        Quantity::new(f64::INFINITY, DEGREE),
    );
    assert_eq!(
        infinite.unwrap_err(),
        PropertyError::NonFiniteValue { index: None }
    );
    let lengths = Period::new(Quantity::new(0.0, DEGREE), Quantity::new(1.0, NANOMETER));
    assert!(matches!(lengths.unwrap_err(), PropertyError::Unit(_)));
    // Finite bounds may still be too far apart for a finite length.
    let endless = Period::new(Quantity::new(-1e308, DEGREE), Quantity::new(1e308, DEGREE));
    assert_eq!(
        endless.unwrap_err(),
        PropertyError::NonFiniteValue { index: None }
    );
}

#[test]
fn a_periodic_column_stays_real_numbers_of_its_dimension() {
    let mut set = set_with_dihedral();
    assert_eq!(set.period(&key("cv.phi")), Some(degrees()));
    assert_eq!(set.periods(), [(key("cv.phi"), degrees())]);
    assert_eq!(set.period(&key("energy")), None);

    // A period of another dimension, or on a column that is not real, is
    // refused and changes nothing.
    let lengths =
        Period::new(Quantity::new(0.0, NANOMETER), Quantity::new(1.0, NANOMETER)).unwrap();
    let refused = StructureSetError::PeriodColumn { key: key("cv.phi") };
    assert_eq!(
        set.set_period(key("cv.phi"), Some(lengths)).unwrap_err(),
        refused
    );
    assert_eq!(
        refused.to_string(),
        "The column \"cv.phi\" holds no real numbers of the period's dimension."
    );
    assert_eq!(set.period(&key("cv.phi")), Some(degrees()));

    // Edits keep the column angles: radians convert, other values fail.
    let mut columns = set.columns_mut();
    columns
        .set_value(
            key("cv.phi"),
            GeometryIndex::new(1),
            Some(PropertyValue::Real {
                value: 0.5,
                unit: RADIAN,
            }),
        )
        .unwrap();
    for value in [
        PropertyValue::Int(3),
        PropertyValue::Real {
            value: 1.0,
            unit: NANOMETER,
        },
    ] {
        assert_eq!(
            columns
                .set_value(key("cv.phi"), GeometryIndex::new(1), Some(value.clone()))
                .unwrap_err(),
            refused
        );
        assert_eq!(
            columns
                .set_values(key("cv.phi"), [(GeometryIndex::new(0), Some(value))])
                .unwrap_err(),
            refused
        );
    }
    assert_eq!(
        columns
            .insert(key("cv.phi"), PropertyColumn::Int(vec![Some(1); 3]))
            .unwrap_err(),
        refused
    );
    // Removing the column keeps the period for the key; an absent column
    // takes only angles.
    columns.remove(&key("cv.phi")).unwrap();
    assert_eq!(
        columns
            .insert(
                key("cv.phi"),
                PropertyColumn::String(vec![Some("x".into()), None, None])
            )
            .unwrap_err(),
        refused
    );
    assert_eq!(set.period(&key("cv.phi")), Some(degrees()));

    // A geometry entering the set cannot bring another type either.
    let points = vec![Point3::new(0.0, 0.0, 0.0); set.topology().atom_count()];
    let mut geometry = Geometry::new(Positions::new(Quantity::new(points, NANOMETER)).unwrap());
    geometry
        .properties_mut()
        .owner_mut()
        .insert(key("cv.phi"), PropertyValue::Int(1))
        .unwrap();
    assert!(matches!(
        set.push(geometry, None).unwrap_err(),
        StructureSetError::ColumnTypeMismatch { .. }
    ));
    assert_eq!(set.len(), 3);

    // Taking the period away frees the column.
    set.set_period(key("cv.phi"), None).unwrap();
    assert!(set.periods().is_empty());
    set.columns_mut()
        .insert(key("cv.phi"), PropertyColumn::Int(vec![Some(1); 3]))
        .unwrap();
}

#[test]
fn operations_that_keep_columns_keep_the_periods() {
    let set = set_with_dihedral();
    let expected = [(key("cv.phi"), degrees())];
    assert_eq!(set.select([2, 0]).unwrap().periods(), expected);
    assert_eq!(set.clone().periods(), expected);
    assert_eq!(
        StructureSet::from_reader(&set, [1]).unwrap().periods(),
        expected
    );
    let oxygen =
        AtomSelection::from_indices(set.shared_topology(), [TopologyAtomIndex::new(0)]).unwrap();
    assert_eq!(set.subset(&oxygen).unwrap().periods(), expected);
    let processed = Processed::new(&set, ProcessingSteps::default()).unwrap();
    assert_eq!(processed.periods(), expected);
    assert_eq!(
        StructureSet::from_reader(&processed, 0..3)
            .unwrap()
            .periods(),
        expected
    );
    let description = StructureSetDescription::of(&set);
    assert_eq!(description.period(&key("cv.phi")), Some(degrees()));
    assert_eq!(
        description.clone().extended_to(5, None).unwrap().periods(),
        expected
    );
    // A description checks its periods against its columns, as a set does.
    assert!(description
        .clone()
        .with_period(key("energy"), Some(degrees()))
        .is_err());
    let described = StructureSetDescription::new(water(), 3)
        .with_period(key("energy"), Some(degrees()))
        .unwrap();
    assert!(described.with_columns(set.columns().clone()).is_err());
}

/// A reader of its own that gives a column of energies a period of angles.
#[derive(Debug)]
struct Mislabelled {
    set: StructureSet,
    periods: Vec<(PropertyKey, Period)>,
}

impl StructureSetRead for Mislabelled {
    fn topology(&self) -> &Arc<Topology> {
        StructureSetRead::topology(&self.set)
    }

    fn len(&self) -> usize {
        self.set.len()
    }

    fn order(&self) -> Option<&Order> {
        self.set.order()
    }

    fn columns(&self) -> Option<&PropertyTable<GeometryIndex>> {
        Some(self.set.columns())
    }

    fn periods(&self) -> &[(PropertyKey, Period)] {
        &self.periods
    }

    fn peek(&self, index: usize) -> Option<GeometryView<'_, dyn StructureSetRead>> {
        self.set.peek(index)
    }

    fn read(&self, index: usize) -> Result<Geometry, StructureSetReadError> {
        self.set.read(index)
    }
}

#[test]
fn loading_from_a_reader_checks_its_periods_against_its_columns() {
    let reader = Mislabelled {
        set: set_with_dihedral(),
        periods: vec![(key("energy"), degrees())],
    };
    assert_eq!(
        StructureSet::from_reader(&reader, [2, 1]).unwrap_err(),
        StructureSetReadError::ColumnTypeMismatch {
            key: key("energy"),
            geometry: 2,
        }
    );
    let honest = Mislabelled {
        set: set_with_dihedral(),
        periods: vec![(key("cv.phi"), degrees())],
    };
    let loaded = StructureSet::from_reader(&honest, [2, 1]).unwrap();
    assert_eq!(loaded.period(&key("cv.phi")), Some(degrees()));
}

#[test]
fn the_native_format_keeps_the_periods() {
    let mut set = set_with_dihedral();
    let radians = Period::new(
        Quantity::new(0.0, RADIAN),
        Quantity::new(std::f64::consts::TAU, RADIAN),
    )
    .unwrap();
    set.set_period(key("cv.psi"), Some(radians)).unwrap();
    let bytes = native::write(&set, Default::default()).unwrap().0;
    let read = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure_set()
        .unwrap();
    assert_eq!(read.periods(), set.periods());
    assert_eq!(read.periods()[1], (key("cv.psi"), radians));
    assert_eq!(
        read.period(&key("cv.phi")).unwrap().unit().symbol(),
        Some("deg")
    );

    let description = StructureSetDescription::of(&set);
    let bytes = native::write(&description, Default::default()).unwrap().0;
    let read = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure_set_description()
        .unwrap();
    assert_eq!(read.periods(), set.periods());

    // The writer leaves the field out without periods, so a set without
    // them writes the bytes it wrote before periods existed.
    let periodic = native::write(&set, Default::default()).unwrap().0;
    set.set_period(key("cv.phi"), None).unwrap();
    set.set_period(key("cv.psi"), None).unwrap();
    let plain = native::write(&set, Default::default()).unwrap().0;
    let mut never = set_with_dihedral();
    never.set_period(key("cv.phi"), None).unwrap();
    assert_eq!(plain, native::write(&never, Default::default()).unwrap().0);
    assert!(plain.len() < periodic.len());
    let read = native::read(plain.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure_set()
        .unwrap();
    assert!(read.periods().is_empty());
}
