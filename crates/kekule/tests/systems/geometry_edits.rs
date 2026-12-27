//! Geometry edits: position, occupancy and B-factor replacements are
//! checked, typed and transactional.

use kekule::diagnostics::{Countable, IndexOutOfRange, LengthMismatch};
use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element, Molecule, MoleculeEditor};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::structure::{
    DenseArrayError, Positions, Structure, StructureError, StructureSet, StructureSetError,
};
use kekule::topology::TopologyAtomIndex;
use kekule::units::{Quantity, ANGSTROM, KELVIN, NANOMETER, SQUARE_ANGSTROM, SQUARE_NANOMETER};

const ATOM0: TopologyAtomIndex = TopologyAtomIndex::new(0);

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// Carbon monoxide with a single bond, 1 nm long.
fn carbon_monoxide() -> Structure {
    let mut editor = MoleculeEditor::new();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let positions = Positions::new(Quantity::new(
        [Point3::origin(), Point3::new(1.0, 0.0, 0.0)],
        NANOMETER,
    ))
    .unwrap();
    Structure::from_molecule(editor.finish().unwrap(), &positions).unwrap()
}

/// Two bonded carbons, 1 Å apart.
fn ethane_skeleton() -> (Molecule, Positions) {
    let mut editor = MoleculeEditor::new();
    let carbon = Element::from_symbol("C").unwrap();
    let a = editor.add_atom(Atom::new(carbon)).unwrap();
    let b = editor.add_atom(Atom::new(carbon)).unwrap();
    editor.add_bond(a, b, BondOrder::Single).unwrap();
    let positions = Positions::new(Quantity::new(
        [Point3::origin(), Point3::new(1.0, 0.0, 0.0)],
        ANGSTROM,
    ))
    .unwrap();
    (editor.finish().unwrap(), positions)
}

#[test]
fn geometry_position_replacement_checks_the_count_transactionally() {
    let structure = carbon_monoxide();
    let mut set = StructureSet::from_structures([structure.clone(), structure.clone()]).unwrap();
    assert_eq!(
        set.replace_positions([Positions::zeros(2)]),
        Err(StructureSetError::GeometryCountMismatch(
            LengthMismatch::new(Countable::Geometry, 2, 1)
        ))
    );
    assert_eq!(
        set.replace_positions([Positions::zeros(2), Positions::zeros(3)]),
        Err(StructureSetError::Geometry(StructureError::Positions(
            Box::new(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                2,
                3
            )))
        )))
    );
    assert!(set
        .iter()
        .all(|member| member.positions() == structure.positions()));
    set.replace_positions([Positions::zeros(2), Positions::zeros(2)])
        .unwrap();
    assert!(set
        .iter()
        .all(|member| member.positions() == &Positions::zeros(2)));
}

#[test]
fn occupancies_and_b_factors_are_typed_and_independent_of_generic_properties() {
    let mut structure = carbon_monoxide();
    structure
        .geometry_mut()
        .set_occupancy(ATOM0, Some(0.75))
        .unwrap();
    structure
        .geometry_mut()
        .set_b_factor(ATOM0, Some(Quantity::new(12.5, SQUARE_ANGSTROM)))
        .unwrap();
    // No reserved names: a generic property may use the same key.
    structure
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key("occupancy"), ATOM0, Some(PropertyValue::Int(1)))
        .unwrap();
    assert_eq!(structure.occupancy(ATOM0), Some(0.75));
    assert_eq!(structure.occupancies(), Some([Some(0.75), None].as_slice()));
    let b_factor = structure.b_factor(ATOM0).unwrap();
    assert_eq!(b_factor.unit(), SQUARE_NANOMETER);
    assert!((b_factor.into_value() - 0.125).abs() < 1.0e-12);
    assert_eq!(
        structure
            .properties()
            .atoms()
            .value(&key("occupancy"), ATOM0)
            .unwrap(),
        Some(PropertyValue::Int(1))
    );

    let before = structure.clone();
    assert_eq!(
        structure
            .geometry_mut()
            .set_occupancy(ATOM0, Some(f64::NAN)),
        Err(StructureError::Positions(Box::new(
            DenseArrayError::NonFinite { index: 0 }
        )))
    );
    assert!(matches!(
        structure
            .geometry_mut()
            .set_b_factor(ATOM0, Some(Quantity::new(1.0, KELVIN))),
        Err(StructureError::Unit(_))
    ));
    assert_eq!(
        structure
            .geometry_mut()
            .set_occupancy(TopologyAtomIndex::new(2), Some(1.0)),
        Err(StructureError::Positions(Box::new(
            DenseArrayError::IndexOutOfRange(IndexOutOfRange::new(Countable::Row, 2, 2))
        )))
    );
    assert_eq!(
        structure
            .geometry_mut()
            .set_occupancies(Some(vec![Some(1.0)])),
        Err(StructureError::Positions(Box::new(
            DenseArrayError::CountMismatch(LengthMismatch::new(Countable::Row, 2, 1))
        )))
    );
    assert_eq!(structure, before);

    // Clearing every value compares equal to never recording any.
    let mut cleared = structure.clone();
    cleared.geometry_mut().set_occupancy(ATOM0, None).unwrap();
    cleared.geometry_mut().set_occupancies(None).unwrap();
    assert_eq!(cleared.occupancies(), None);
}

#[test]
fn position_updates_are_complete_finite_and_transactional() {
    let (small, positions) = ethane_skeleton();
    let mut structure = Structure::from_molecule(small.clone(), &positions).unwrap();
    let original = structure.positions().values().value().to_vec();
    assert!(matches!(
        structure
            .geometry_mut()
            .set_positions(Quantity::new(&[Point3::default()], ANGSTROM)),
        Err(StructureError::Positions(error)) if matches!(*error, DenseArrayError::CountMismatch { .. })
    ));
    assert_eq!(
        structure.positions().values().into_value(),
        original.as_slice()
    );
    let mut invalid = original.clone();
    invalid[0] = Point3::new(f64::INFINITY, 0.0, 0.0);
    assert!(matches!(
        structure
            .geometry_mut()
            .set_positions(Quantity::new(&invalid, ANGSTROM)),
        Err(StructureError::Positions(error))
            if matches!(*error, DenseArrayError::NonFinite { index: 0 })
    ));
    assert_eq!(
        structure.positions().values().into_value(),
        original.as_slice()
    );
}
