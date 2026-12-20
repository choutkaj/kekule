//! QEq charges. The reference is cheq 0.5.1, the implementation of
//! Goddard's group: the charges its BENCHMARKS.md prints to four decimals,
//! beside those of Rappé and Goddard's 1991 paper, for the geometries its
//! tests build.

use std::error::Error;

use kekule::charges::{self, ChargeError, PartialCharges, Qeq, QeqError};
use kekule::math::Point3;
use kekule::molecule::Element;
use kekule::smiles;
use kekule::structure::{Positions, Structure};
use kekule::units::{Quantity, ANGSTROM};

type Points = Vec<[f64; 3]>;

/// The structure of `text`, whose atoms take `points` in Å in their order.
fn structure(text: &str, points: &[[f64; 3]]) -> Structure {
    let points: Vec<_> = points
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let positions = Positions::new(Quantity::new(points, ANGSTROM)).unwrap();
    Structure::new(smiles::to_topology(text).unwrap(), positions).unwrap()
}

fn assign(structure: &Structure) -> Result<PartialCharges, ChargeError> {
    charges::assign_for_structure(&Qeq, structure.as_structure_view())
}

fn values(text: &str, points: &[[f64; 3]]) -> Vec<f64> {
    assign(&structure(text, points))
        .unwrap()
        .to_quantity()
        .into_value()
}

fn diatomic(distance: f64) -> Points {
    vec![[0.0; 3], [distance, 0.0, 0.0]]
}

fn bent(distance: f64, degrees: f64) -> Points {
    let (sin, cos) = (degrees.to_radians() / 2.0).sin_cos();
    let (x, y) = (distance * cos, distance * sin);
    vec![[0.0; 3], [x, y, 0.0], [x, -y, 0.0]]
}

fn pyramid(distance: f64, degrees: f64) -> Points {
    let radius = 2.0 * distance * (degrees.to_radians() / 2.0).sin() / 3.0_f64.sqrt();
    let z = -(distance * distance - radius * radius).sqrt();
    let y = radius * 0.75_f64.sqrt();
    vec![
        [0.0; 3],
        [radius, 0.0, z],
        [-radius / 2.0, y, z],
        [-radius / 2.0, -y, z],
    ]
}

fn tetrahedron(distance: f64) -> Points {
    let s = distance / 3.0_f64.sqrt();
    vec![[0.0; 3], [s, s, s], [s, -s, -s], [-s, s, -s], [-s, -s, s]]
}

const WATER: &str = "O([H])[H]";

#[test]
fn charges_are_those_of_cheq() {
    let (sin, cos) = 121.75_f64.to_radians().sin_cos();
    let formaldehyde = vec![
        [0.0; 3],
        [1.205, 0.0, 0.0],
        [1.111 * cos, 1.111 * sin, 0.0],
        [1.111 * cos, -1.111 * sin, 0.0],
    ];
    let acetylene = vec![
        [0.0; 3],
        [1.203, 0.0, 0.0],
        [-1.061, 0.0, 0.0],
        [2.264, 0.0, 0.0],
    ];
    // The molecule, its geometry, and its atoms with cheq's charge and the
    // paper's.
    type Case<'a> = (&'a str, Points, &'a [(usize, f64, f64)]);
    let cases: &[Case] = &[
        ("[H]F", diatomic(0.917), &[(0, 0.4407, 0.46)]),
        ("[H]Cl", diatomic(1.275), &[(0, 0.3118, 0.32)]),
        (WATER, bent(0.958, 104.5), &[(1, 0.3251, 0.35)]),
        (
            "N([H])([H])[H]",
            pyramid(1.012, 106.7),
            &[(1, 0.2189, 0.24)],
        ),
        ("P([H])([H])[H]", pyramid(1.421, 93.3), &[(1, 0.0771, 0.08)]),
        (
            "C([H])([H])([H])[H]",
            tetrahedron(1.087),
            &[(1, 0.1310, 0.15)],
        ),
        (
            "C(#C[H])[H]",
            reorder(&acetylene, [0, 1, 3, 2]),
            &[(3, 0.1221, 0.13)],
        ),
        (
            "C(=O)([H])[H]",
            formaldehyde,
            &[(0, 0.2025, 0.19), (1, -0.4377, -0.43), (2, 0.1176, 0.12)],
        ),
        ("[Li]F", diatomic(1.564), &[(0, 0.8027, 0.791)]),
        ("[Li]Cl", diatomic(2.021), &[(0, 0.9580, 0.939)]),
        ("[Li]Br", diatomic(2.170), &[(0, 0.9214, 0.902)]),
        ("[Li]I", diatomic(2.392), &[(0, 0.8604, 0.841)]),
        ("[Na]F", diatomic(1.926), &[(0, 0.6711, 0.665)]),
        ("[Na]Cl", diatomic(2.361), &[(0, 0.7763, 0.766)]),
        ("[Na]Br", diatomic(2.502), &[(0, 0.7561, 0.745)]),
        ("[Na]I", diatomic(2.711), &[(0, 0.7202, 0.709)]),
        ("[K]F", diatomic(2.171), &[(0, 0.6670, 0.662)]),
        ("[K]Cl", diatomic(2.667), &[(0, 0.7839, 0.775)]),
        ("[K]Br", diatomic(2.821), &[(0, 0.7772, 0.768)]),
        ("[K]I", diatomic(3.048), &[(0, 0.7643, 0.754)]),
        ("[Rb]F", diatomic(2.270), &[(0, 0.6573, 0.653)]),
        ("[Rb]Cl", diatomic(2.787), &[(0, 0.7708, 0.763)]),
        ("[Rb]Br", diatomic(2.945), &[(0, 0.7659, 0.757)]),
        ("[Rb]I", diatomic(3.177), &[(0, 0.7565, 0.747)]),
    ];
    for (text, points, expected) in cases {
        let charges = values(text, points);
        for &(atom, cheq, paper) in *expected {
            let charge = charges[atom];
            // cheq stops when no charge changes by more than 1e-6 e.
            assert!((charge - cheq).abs() < 5.5e-5, "{text} {atom}: {charge}");
            assert!((charge - paper).abs() < 0.03, "{text} {atom}: {charge}");
        }
    }
    // The documented exception: cheq and this model disagree with the paper
    // on silane's polarity.
    let silane = values("[Si]([H])([H])([H])[H]", &tetrahedron(1.48));
    assert!((silane[1] + 0.0464).abs() < 5.5e-5, "{silane:?}");
}

fn reorder<const N: usize>(points: &[[f64; 3]], order: [usize; N]) -> Points {
    order.map(|index| points[index]).to_vec()
}

#[test]
fn every_element_to_lawrencium_is_charged_and_no_other() {
    for number in 1..=103 {
        let element = Element::from_atomic_number(number).unwrap();
        let fluoride = structure(&format!("[{}]F", element.symbol()), &diatomic(1.9));
        let charges = assign(&fluoride).unwrap();
        assert!(charges.charges().value()[1].abs() < 1.0, "element {number}");
    }
    let error = assign(&structure("F[Rf]", &diatomic(1.9))).unwrap_err();
    let ChargeError::Model { definition, source } = &error else {
        panic!("{error}");
    };
    assert_eq!(definition.unwrap().index(), 0);
    assert!(matches!(
        source.downcast_ref(),
        Some(QeqError::Unparameterized { atoms }) if atoms.len() == 1 && atoms[0].index() == 1
    ));
    assert_eq!(source.to_string(), "Atom 1 has no QEq parameters.");
}

#[test]
fn each_instance_is_equilibrated_alone_to_its_formal_charge() {
    let water = bent(0.958, 104.5);
    let alone = values(WATER, &water);
    let shift = |points: &[[f64; 3]], by: f64| -> Points {
        points.iter().map(|[x, y, z]| [x + by, *y, *z]).collect()
    };
    let mut points = water.clone();
    points.extend(shift(&bent(0.99, 109.0), 3.0));
    points.extend([[-2.4, 0.0, 0.0], [-4.8, 0.0, 0.0]]);
    let charges = assign(&structure(&format!("{WATER}.{WATER}.[Na+].[Cl-]"), &points)).unwrap();
    let all = charges.charges().into_value();
    assert_eq!(all[..3], alone);
    // The same definition at another geometry has other charges.
    assert!((all[3] - alone[0]).abs() > 1e-3);
    assert_eq!(all[6..], [1.0, -1.0]);
    assert_eq!(charges.origins().len(), 4);
    assert_eq!(charges.origins()[3].model().as_str(), "kekule.qeq");

    let ammonium = values("[N+]([H])([H])([H])[H]", &tetrahedron(1.03));
    assert!((ammonium.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    for hydrogen in &ammonium[2..] {
        assert!((hydrogen - ammonium[1]).abs() < 1e-12);
    }
}

#[test]
fn charges_follow_elements_and_geometry_but_not_bonds_orders_or_frames() {
    let points = bent(0.958, 104.5);
    let water = values(WATER, &points);
    // Another atom order, in a rotated and translated frame.
    let (sin, cos) = 0.7_f64.sin_cos();
    let moved: Points = reorder(&points, [1, 0, 2])
        .iter()
        .map(|[x, y, z]| [cos * x - sin * y + 30.0, sin * x + cos * y, z - 7.0])
        .collect();
    let other = values("[H]O[H]", &moved);
    for (charge, expected) in other.iter().zip([water[1], water[0], water[2]]) {
        assert!((charge - expected).abs() < 1e-10);
    }
    // Where carbonate's formal charges are drawn does not matter.
    let carbonate: Points = (0..3)
        .map(|k| (f64::from(k) * 120.0).to_radians().sin_cos())
        .map(|(sin, cos)| [1.28 * cos, 1.28 * sin, 0.0])
        .collect();
    let points = vec![[0.0; 3], carbonate[0], carbonate[1], carbonate[2]];
    let charges = values("C(=O)([O-])[O-]", &points);
    assert!((charges[1] - charges[2]).abs() < 1e-12);
    assert!((charges.iter().sum::<f64>() + 2.0).abs() < 1e-12);
    // Nor does a valence that perception rejects.
    let trifluoride = vec![[0.0; 3], [1.7, 0.0, 0.0], [-1.7, 0.0, 0.0], [0.0, 1.6, 0.0]];
    assert!(values("[Cl](F)(F)F", &trifluoride)[0] > 0.0);
}

#[test]
fn hydrogens_must_be_atoms_and_coordinates_are_required() {
    let topology = smiles::to_topology("CO").unwrap();
    let error = charges::assign(&Qeq, topology).unwrap_err();
    assert!(matches!(&error, ChargeError::GeometryRequired(name) if name.as_str() == "kekule.qeq"));

    let error = assign(&structure("CO", &diatomic(1.4))).unwrap_err();
    let source = error.source().unwrap();
    assert!(matches!(
        source.downcast_ref(),
        Some(QeqError::ImplicitHydrogens { atoms }) if atoms.len() == 2
    ));
    assert_eq!(
        source.to_string(),
        "Atoms 0 and 1 have implicit hydrogens. Add them as explicit atoms."
    );
}

/// At H2's bond length equal charges are no energy minimum, so the general
/// search would fail.
#[test]
fn a_homonuclear_diatomic_shares_its_charge() {
    assert_eq!(values("[H][H]", &diatomic(0.74)), [0.0, 0.0]);
    assert_eq!(values("[O-][O-]", &diatomic(1.49)), [-1.0, -1.0]);
}

#[test]
fn an_alkali_hydride_has_no_equilibrium_charges() {
    let error = assign(&structure("[Li][H]", &diatomic(1.595))).unwrap_err();
    assert_eq!(error.to_string(), "Cannot assign the charges.");
    let source = error.source().unwrap();
    assert!(matches!(
        source.downcast_ref(),
        Some(QeqError::NoEquilibrium { instance }) if instance.index() == 0
    ));
    assert_eq!(
        source.to_string(),
        "The atoms of instance 0 have no equilibrium charges."
    );
}
