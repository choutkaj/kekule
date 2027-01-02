//! The mass-weighted centre and spread of a structure's atoms.

use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_chem::structure::measure::{
    center_of_mass, center_of_mass_of, radius_of_gyration, radius_of_gyration_of,
};
use kekule_core::math::Point3;
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::Topology;
use kekule_core::units::Length;

/// `smiles` with `points` in Å, and its perception. Positions, and so the
/// centre of mass, are read back in nm.
fn structure(smiles: &str, points: &[Point3]) -> (Structure, Perception) {
    let topology = smiles::read(smiles).unwrap();
    let perception = Perception::perceive(&topology).unwrap();
    let positions = Positions::from_angstrom(points.to_vec()).unwrap();
    (Structure::new(topology, positions).unwrap(), perception)
}

#[test]
fn a_diatomic_centre_and_spread_follow_the_mass_ratio() {
    // H-Cl along x, 1.27 Å apart, with explicit hydrogens so each mass has
    // its own position.
    let separation = 1.27;
    let (hydrogen_chloride, perception) = structure(
        "[H]Cl",
        &[Point3::origin(), Point3::new(separation, 0.0, 0.0)],
    );
    let center = center_of_mass(&hydrogen_chloride, &perception).unwrap();
    let (light, heavy) = (1.008, 35.45);
    let expected = Length::from_angstrom(separation * heavy / (light + heavy));
    assert!((center.x - expected.as_nm()).abs() < 1e-4, "{center:?}");
    assert_eq!((center.y, center.z), (0.0, 0.0));
    // A diatomic's radius of gyration is d·sqrt(m1·m2)/(m1+m2).
    let radius = radius_of_gyration(&hydrogen_chloride, &perception).unwrap();
    let reduced = separation * (light * heavy).sqrt() / (light + heavy);
    assert!(
        (radius.as_angstrom() - reduced).abs() < 1e-3,
        "{radius:?} != {reduced}"
    );
}

#[test]
fn an_implicit_hydrogen_weighs_at_its_atom() {
    // Methane's carbon at the origin: every hydrogen is implicit, so all the
    // mass sits there and the molecule has no spread.
    let (methane, perception) = structure("C", &[Point3::origin()]);
    assert_eq!(
        center_of_mass(&methane, &perception).unwrap(),
        Point3::origin()
    );
    assert_eq!(
        radius_of_gyration(&methane, &perception)
            .unwrap()
            .as_angstrom(),
        0.0
    );
    // Moving that atom moves the centre with it.
    let (moved, perception) = structure("C", &[Point3::new(1.0, 2.0, 3.0)]);
    let center = center_of_mass(&moved, &perception).unwrap();
    let expected = [1.0, 2.0, 3.0].map(|value| Length::from_angstrom(value).as_nm());
    assert!((center.x - expected[0]).abs() < 1e-12);
    assert!((center.y - expected[1]).abs() < 1e-12);
    assert!((center.z - expected[2]).abs() < 1e-12);
}

#[test]
fn a_ring_of_equal_masses_gyrates_at_its_radius() {
    // Benzene's carbons on a circle of 1.40 Å, hydrogens implicit, so every
    // weight is equal and the radius of gyration is the ring's radius.
    let radius = 1.40;
    let points = (0..6)
        .map(|index| {
            let angle = std::f64::consts::TAU * index as f64 / 6.0;
            Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0)
        })
        .collect::<Vec<_>>();
    let (benzene, perception) = structure("c1ccccc1", &points);
    let center = center_of_mass(&benzene, &perception).unwrap();
    assert!(center.x.abs() < 1e-12 && center.y.abs() < 1e-12);
    let gyration = radius_of_gyration(&benzene, &perception).unwrap();
    assert!(
        (gyration.as_angstrom() - radius).abs() < 1e-12,
        "{gyration:?}"
    );
}

#[test]
fn a_selection_weighs_only_its_own_atoms() {
    // Ethanol and a water 10 Å away.
    let points = [
        Point3::origin(),
        Point3::new(1.5, 0.0, 0.0),
        Point3::new(2.0, 1.4, 0.0),
        Point3::new(10.0, 0.0, 0.0),
    ];
    let (mixture, perception) = structure("CCO.O", &points);
    let topology = mixture.topology();
    let water = topology.select_molecules(|molecule| molecule.atom_count() == 1);
    let far = Length::from_angstrom(10.0).as_nm();
    let center = center_of_mass_of(&mixture, &perception, &water).unwrap();
    assert!((center.x - far).abs() < 1e-12, "{center:?}");
    assert!(
        radius_of_gyration_of(&mixture, &perception, &water)
            .unwrap()
            .as_angstrom()
            .abs()
            < 1e-12
    );
    // The ethanol alone matches the same molecule read on its own.
    let ethanol = topology.select_molecules(|molecule| molecule.atom_count() == 3);
    let (alone, own) = structure("CCO", &points[..3]);
    let whole = center_of_mass_of(&mixture, &perception, &ethanol).unwrap();
    let part = center_of_mass(&alone, &own).unwrap();
    assert!((whole.x - part.x).abs() < 1e-12 && (whole.y - part.y).abs() < 1e-12);
    // The whole mixture's centre lies between the two.
    let together = center_of_mass(&mixture, &perception).unwrap();
    assert!(together.x > part.x && together.x < far, "{together:?}");
}

#[test]
fn a_selection_is_measured_though_another_atom_has_no_standard_weight() {
    // Technetium has no standard atomic weight, so the whole structure
    // cannot be weighed, while the ethanol beside it can.
    let points = [
        Point3::origin(),
        Point3::new(1.5, 0.0, 0.0),
        Point3::new(2.0, 1.4, 0.0),
        Point3::new(10.0, 0.0, 0.0),
    ];
    let (mixture, perception) = structure("CCO.[Tc]", &points);
    let ethanol = mixture
        .topology()
        .select_molecules(|molecule| molecule.atom_count() == 3);
    let (alone, own) = structure("CCO", &points[..3]);
    let part = center_of_mass(&alone, &own).unwrap();
    let center = center_of_mass_of(&mixture, &perception, &ethanol).unwrap();
    assert!((center.x - part.x).abs() < 1e-12, "{center:?}");
    let error = center_of_mass(&mixture, &perception).unwrap_err();
    assert!(
        matches!(
            error.kind(),
            ChemistryErrorKind::MissingStandardAtomicWeight { .. }
        ),
        "{error}"
    );
}

#[test]
fn an_empty_or_foreign_input_is_refused() {
    let (ethanol, perception) = structure(
        "CCO",
        &[
            Point3::origin(),
            Point3::new(1.5, 0.0, 0.0),
            Point3::new(2.0, 1.4, 0.0),
        ],
    );
    // A selection of no atoms has no centre.
    let empty = ethanol.topology().select_atoms(|_, _| false);
    let error = center_of_mass_of(&ethanol, &perception, &empty).unwrap_err();
    assert!(
        matches!(error.kind(), ChemistryErrorKind::Geometry(_)),
        "{error}"
    );
    // A structure without atoms has none either.
    let bare = Structure::new(
        Topology::default(),
        Positions::from_angstrom(vec![]).unwrap(),
    );
    if let Ok(bare) = bare {
        let perception = Perception::perceive(bare.topology()).unwrap();
        assert!(center_of_mass(&bare, &perception).is_err());
    }
    // A perception or a selection of another topology is refused.
    let (other, foreign) = structure("CCO", &[Point3::origin(); 3]);
    let error = center_of_mass(&ethanol, &foreign).unwrap_err();
    assert!(
        matches!(error.kind(), ChemistryErrorKind::TopologyMismatch(_)),
        "{error}"
    );
    let selection = other.topology().select_atoms(|_, _| true);
    let error = center_of_mass_of(&ethanol, &perception, &selection).unwrap_err();
    assert!(
        matches!(error.kind(), ChemistryErrorKind::TopologyMismatch(_)),
        "{error}"
    );
}
