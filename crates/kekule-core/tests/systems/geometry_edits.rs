//! Geometry edits: position, occupancy and B-factor replacements are
//! checked, typed and transactional.

use crate::support::{dense_array_failure, edit_cause, edit_failure, edit_result};
use kekule_core::diagnostics::{Countable, EditErrorKind, IndexOutOfRange, LengthMismatch};
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::structure::{Positions, Structure, StructureSet};
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::Area;

const ATOM0: AtomIndex = AtomIndex::new(0);

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// Carbon monoxide with a single bond, 1 nm long.
fn carbon_monoxide() -> Structure {
    let mut editor = TopologyEditor::new();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let positions = Positions::from_nm([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap();
    Structure::new(editor.finish().unwrap().0, positions).unwrap()
}

/// Two bonded carbons, 1 Å apart.
fn ethane_skeleton() -> (Topology, Positions) {
    let mut editor = TopologyEditor::new();
    let carbon = Element::from_symbol("C").unwrap();
    let a = editor.add_atom(Atom::new(carbon)).unwrap();
    let b = editor.add_atom(Atom::new(carbon)).unwrap();
    editor.add_bond(a, b, BondOrder::Single).unwrap();
    let positions =
        Positions::from_angstrom([Point3::origin(), Point3::new(1.0, 0.0, 0.0)]).unwrap();
    (editor.finish().unwrap().0, positions)
}

#[test]
fn geometry_position_replacement_checks_the_count_transactionally() {
    let structure = carbon_monoxide();
    let mut set = StructureSet::from_structures([structure.clone(), structure.clone()]).unwrap();
    let mismatch = LengthMismatch::new(Countable::Geometry, 2, 1);
    assert_eq!(
        edit_result(set.replace_positions([Positions::zeros(2)])),
        Err((
            EditErrorKind::LengthMismatch(mismatch),
            mismatch.to_string()
        ))
    );
    let error = set
        .replace_positions([Positions::zeros(2), Positions::zeros(3)])
        .unwrap_err();
    assert_eq!(
        edit_failure(&error),
        (
            EditErrorKind::InvalidGeometry,
            "A geometry is invalid.".to_owned()
        )
    );
    assert_eq!(
        edit_failure(edit_cause(&error)),
        dense_array_failure(EditErrorKind::LengthMismatch(LengthMismatch::new(
            Countable::Row,
            2,
            3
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
        .set_b_factor(ATOM0, Some(Area::from_angstrom2(12.5)))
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
    assert!((b_factor.as_nm2() - 0.125).abs() < 1.0e-12);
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
            .set_occupancy(ATOM0, Some(f64::NAN))
            .map_err(|error| edit_failure(&error)),
        Err(dense_array_failure(EditErrorKind::NonFinite {
            index: Some(0)
        }))
    );
    assert_eq!(
        structure
            .geometry_mut()
            .set_occupancy(AtomIndex::new(2), Some(1.0))
            .map_err(|error| edit_failure(&error)),
        Err(dense_array_failure(EditErrorKind::IndexOutOfRange(
            IndexOutOfRange::new(Countable::Row, 2, 2)
        )))
    );
    assert_eq!(
        structure
            .geometry_mut()
            .set_occupancies(Some(vec![Some(1.0)]))
            .map_err(|error| edit_failure(&error)),
        Err(dense_array_failure(EditErrorKind::LengthMismatch(
            LengthMismatch::new(Countable::Row, 2, 1)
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
    let mut structure = Structure::new(small, positions).unwrap();
    let original = structure.positions().values().to_vec();
    let error = structure
        .geometry_mut()
        .set_positions(
            &Positions::from_angstrom([Point3::default()])
                .unwrap()
                .into_values(),
        )
        .unwrap_err();
    assert!(
        matches!(error.kind(), EditErrorKind::LengthMismatch(_))
            && crate::support::is_dense_array_failure(&error),
        "{error:?}"
    );
    assert_eq!(structure.positions().values(), original.as_slice());
    let mut invalid = original.clone();
    invalid[0] = Point3::new(f64::INFINITY, 0.0, 0.0);
    let error = structure
        .geometry_mut()
        .set_positions(&invalid)
        .unwrap_err();
    assert_eq!(
        edit_failure(&error),
        dense_array_failure(EditErrorKind::NonFinite { index: Some(0) })
    );
    assert_eq!(structure.positions().values(), original.as_slice());
}
