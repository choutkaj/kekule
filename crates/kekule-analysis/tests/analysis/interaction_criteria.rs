//! Interaction criteria that disable or refuse a search, hydrogen bond
//! occupancy, and hydrophobic contacts beside stacked rings, on toy molecules
//! placed by hand.

use std::sync::Arc;

use kekule_analysis::diagnostics::AnalysisErrorKind;

use kekule_analysis::interactions::{
    find_interactions_within, HydrogenBondCriteria, HydrogenBondOccupancyAccumulator,
    HydrophobicCriteria, InteractionCriteria, InteractionCriterion, InteractionFeatures,
    InteractionKind, InteractionRole, Interactions, MetalCoordinationCriteria, PiStackingCriteria,
    SaltBridgeCriteria,
};
use kekule_core::diagnostics::{GeometryErrorKind, TopologyMismatch};
use kekule_core::math::{Point3, Vector3};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, AtomSelection, Topology};
use kekule_core::units::{Angle, Length};

use crate::errors::{analysis_kind, geometry_input_kind};

/// Just inside and just outside a threshold.
const INSIDE: f64 = 1.0 - 1e-9;
const OUTSIDE: f64 = 1.0 + 1e-9;

fn structure(smiles: &str, points: &[Point3]) -> (Arc<Topology>, Structure) {
    let topology = Arc::new(
        kekule_chem::smiles::read(smiles, &Default::default())
            .expect("valid SMILES")
            .topology,
    );
    assert_eq!(
        topology.atom_count(),
        points.len(),
        "one point per atom of {smiles}"
    );
    let positions = Positions::from_angstrom(points.to_vec()).expect("finite");
    let structure = Structure::new(Arc::clone(&topology), positions).expect("bound");
    (topology, structure)
}

fn select(topology: &Arc<Topology>, atoms: impl IntoIterator<Item = usize>) -> AtomSelection {
    AtomSelection::from_atoms(
        Arc::clone(topology),
        atoms.into_iter().map(|atom| AtomIndex::new(atom as u32)),
    )
    .expect("valid atoms")
}

fn find_with(
    smiles: &str,
    points: &[Point3],
    first: impl IntoIterator<Item = usize>,
    second: impl IntoIterator<Item = usize>,
    criteria: &InteractionCriteria,
) -> Interactions {
    let (topology, structure) = structure(smiles, points);
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let first = select(&topology, first);
    let second = select(&topology, second);
    find_interactions_within(&features, &structure, &first, &second, criteria).expect("search")
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A regular hexagon of radius 1.39 Å around `center`, in the plane spanned
/// by the unit vectors `u` and `v`.
fn hexagon(center: Point3, u: Vector3, v: Vector3) -> Vec<Point3> {
    (0..6)
        .map(|k| {
            let angle = f64::from(k) * std::f64::consts::PI / 3.0;
            center + u * (1.39 * angle.cos()) + v * (1.39 * angle.sin())
        })
        .collect()
}

fn two_benzenes(second: Vec<Point3>) -> Vec<Point3> {
    let mut points = hexagon(
        p(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
    );
    points.extend(second);
    points
}

/// The second ring at `center`, its plane tilted by `tilt` degrees about x.
fn tilted(center: Point3, tilt: f64) -> Vec<Point3> {
    let tilt = tilt.to_radians();
    hexagon(
        center,
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, tilt.cos(), tilt.sin()),
    )
}

/// The hydrophobic contacts found, as atom index pairs.
fn contacts(found: &Interactions) -> Vec<(usize, usize)> {
    found
        .of_kind(InteractionKind::HydrophobicContact)
        .map(|contact| {
            (
                contact.first.atoms[0].index(),
                contact.second.atoms[0].index(),
            )
        })
        .collect()
}

#[test]
fn disabled_types_and_invalid_criteria() {
    let points = [p(0.0, 0.0, 0.0), p(2.9, 0.0, 0.0)];
    let criteria = InteractionCriteria {
        hydrogen_bond: HydrogenBondCriteria {
            enabled: false,
            ..HydrogenBondCriteria::default()
        },
        ..InteractionCriteria::default()
    };
    assert_eq!(
        find_with("O.O", &points, [0], [1], &criteria)
            .interactions()
            .len(),
        0
    );

    let invalid = [
        (
            InteractionCriteria {
                salt_bridge: SaltBridgeCriteria {
                    distance: Length::from_angstrom(-1.0),
                    ..SaltBridgeCriteria::default()
                },
                ..InteractionCriteria::default()
            },
            InteractionCriterion::SaltBridgeDistance,
        ),
        (
            InteractionCriteria {
                pi_stacking: PiStackingCriteria {
                    parallel_angle: Angle::from_degrees(200.0),
                    ..PiStackingCriteria::default()
                },
                ..InteractionCriteria::default()
            },
            InteractionCriterion::PiStackingParallelAngle,
        ),
        (
            InteractionCriteria {
                hydrophobic: HydrophobicCriteria {
                    distance: Length::from_angstrom(-4.0),
                    ..HydrophobicCriteria::default()
                },
                ..InteractionCriteria::default()
            },
            InteractionCriterion::HydrophobicDistance,
        ),
        (
            InteractionCriteria {
                metal_coordination: MetalCoordinationCriteria {
                    distance: Length::from_angstrom(f64::NAN),
                    ..MetalCoordinationCriteria::default()
                },
                ..InteractionCriteria::default()
            },
            InteractionCriterion::MetalCoordinationDistance,
        ),
    ];
    let (topology, structure) = structure("O.O", &points);
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let all = AtomSelection::all(topology);
    for (criteria, criterion) in invalid {
        assert_eq!(
            analysis_kind(criteria.validate()),
            AnalysisErrorKind::InvalidCriterion(criterion)
        );
        assert_eq!(
            analysis_kind(find_interactions_within(
                &features, &structure, &all, &all, &criteria
            )),
            AnalysisErrorKind::InvalidCriterion(criterion)
        );
    }
    // A structure of another layout is refused.
    let (_, other) = self::structure("O.O", &points);
    assert_eq!(
        analysis_kind(find_interactions_within(
            &features,
            &other,
            &all,
            &all,
            &InteractionCriteria::default()
        )),
        AnalysisErrorKind::TopologyMismatch(TopologyMismatch::Structure)
    );
}

#[test]
fn hydrogen_bond_occupancy_accumulates_and_merges() {
    let (topology, _) = structure("O.O", &[Point3::origin(); 2]);
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));
    let observe = |x: f64| {
        let positions = Positions::from_angstrom(vec![p(0.0, 0.0, 0.0), p(x, 0.0, 0.0)]).unwrap();
        let structure = Structure::new(Arc::clone(&topology), positions).unwrap();
        find_interactions_within(
            &features,
            &structure,
            &all,
            &all,
            &InteractionCriteria::default(),
        )
        .unwrap()
    };
    let observations = [(2.9, 1.0), (5.0, 2.0), (3.0, 1.0), (6.0, 4.0)];
    let mut whole = HydrogenBondOccupancyAccumulator::new();
    for (index, (x, weight)) in observations.iter().enumerate() {
        whole.observe(index, &observe(*x), *weight).unwrap();
    }
    let mut left = HydrogenBondOccupancyAccumulator::new();
    let mut right = HydrogenBondOccupancyAccumulator::new();
    for (index, (x, weight)) in observations.iter().enumerate() {
        let target = if index < 2 { &mut left } else { &mut right };
        target.observe(index, &observe(*x), *weight).unwrap();
    }
    left.merge(&right).unwrap();
    let (whole, merged) = (whole.finish().unwrap(), left.finish().unwrap());
    assert_eq!(whole.keys(), merged.keys());
    assert_eq!(whole.weights(), merged.weights());
    assert_eq!(merged.observation_count(), 4);
    let bonds = merged.bonds().collect::<Vec<_>>();
    assert_eq!(bonds.len(), 1);
    assert_eq!(bonds[0].0.donor.atom(), AtomIndex::new(0));
    assert!(bonds[0].0.donor.is_first() && bonds[0].0.acceptor.is_first());
    assert_eq!(bonds[0].1, 0.25);

    // Errors change nothing.
    let mut accumulator = HydrogenBondOccupancyAccumulator::new();
    let found = observe(2.9);
    assert_eq!(
        geometry_input_kind(accumulator.observe(7, &found, 0.0)),
        GeometryErrorKind::InvalidWeight { index: 7 }
    );
    assert_eq!(
        geometry_input_kind(accumulator.observe(8, &found, f64::INFINITY)),
        GeometryErrorKind::InvalidWeight { index: 8 }
    );
    accumulator.observe(0, &found, f64::MAX).unwrap();
    assert_eq!(
        geometry_input_kind(accumulator.observe(1, &found, f64::MAX)),
        GeometryErrorKind::WeightOverflow { index: 1 }
    );
    assert_eq!(accumulator.observation_count(), 1);
    let other_criteria = InteractionCriteria {
        hydrogen_bond: HydrogenBondCriteria {
            distance: Length::from_angstrom(3.6),
            ..HydrogenBondCriteria::default()
        },
        ..InteractionCriteria::default()
    };
    let positions = Positions::from_angstrom(vec![p(0.0, 0.0, 0.0), p(2.9, 0.0, 0.0)]).unwrap();
    let structure = Structure::new(Arc::clone(&topology), positions).unwrap();
    let other =
        find_interactions_within(&features, &structure, &all, &all, &other_criteria).unwrap();
    let mut fresh = HydrogenBondOccupancyAccumulator::new();
    fresh.observe(0, &found, 1.0).unwrap();
    assert_eq!(
        analysis_kind(fresh.observe(1, &other, 1.0)),
        AnalysisErrorKind::ObservationMismatch { index: 1 }
    );
    // Another bond separation is another search within one structure.
    let separated = find_interactions_within(
        &features,
        &structure,
        &all,
        &all,
        &InteractionCriteria {
            min_bond_separation: 6,
            ..InteractionCriteria::default()
        },
    )
    .unwrap();
    assert_eq!(
        analysis_kind(fresh.observe(2, &separated, 1.0)),
        AnalysisErrorKind::ObservationMismatch { index: 2 }
    );
    let mut mismatched = HydrogenBondOccupancyAccumulator::new();
    mismatched.observe(0, &other, 1.0).unwrap();
    assert_eq!(
        analysis_kind(fresh.merge(&mismatched)),
        AnalysisErrorKind::MergeMismatch
    );
    assert_eq!(
        geometry_input_kind(HydrogenBondOccupancyAccumulator::new().finish()),
        GeometryErrorKind::NoObservations
    );
}

#[test]
fn stacked_rings_have_no_hydrophobic_contacts_between_them() {
    // Two eclipsed benzenes 3.5 Å apart: the stacking covers their contacts.
    let points = two_benzenes(tilted(p(0.0, 0.0, 3.5), 0.0));
    let benzenes = "c1ccccc1.c1ccccc1";
    let found = find_with(
        benzenes,
        &points,
        0..6,
        6..12,
        &InteractionCriteria::default(),
    );
    assert_eq!(
        found.of_kind(InteractionKind::PiStackingParallel).count(),
        1
    );
    assert!(contacts(&found).is_empty());
    // Rings that stack drop their contacts when stacking is not reported.
    let unreported = InteractionCriteria {
        pi_stacking: PiStackingCriteria {
            enabled: false,
            ..PiStackingCriteria::default()
        },
        ..InteractionCriteria::default()
    };
    let found = find_with(benzenes, &points, 0..6, 6..12, &unreported);
    assert_eq!(found.interactions().len(), 0);
    // Rings too far apart to stack keep one contact per carbon.
    let tight = InteractionCriteria {
        pi_stacking: PiStackingCriteria {
            enabled: false,
            distance: Length::from_angstrom(3.0),
            ..PiStackingCriteria::default()
        },
        ..unreported
    };
    let found = find_with(benzenes, &points, 0..6, 6..12, &tight);
    assert_eq!(
        contacts(&found),
        (0..6).map(|atom| (atom, atom + 6)).collect::<Vec<_>>()
    );
    // Within one set, the lower atom comes first and the same holds.
    let found = find_with(
        benzenes,
        &points,
        0..12,
        0..12,
        &InteractionCriteria::default(),
    );
    assert!(contacts(&found).is_empty());
}

#[test]
fn ring_center_and_normal() {
    let ring = hexagon(
        p(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
    );
    let (topology, structure) = structure("c1ccccc1", &ring);
    let features = InteractionFeatures::new(topology, None).unwrap();
    let (center, normal) = features
        .aromatic_rings()
        .next()
        .unwrap()
        .center_and_normal(&structure)
        .unwrap();
    assert!((center - p(0.1, 0.2, 0.3)).norm() < 1e-12);
    assert!((normal.z.abs() - 1.0).abs() < 1e-12);
}

#[test]
fn salt_bridge_distance() {
    // Acetate's oxygens center at x = 0.6 Å; methylammonium's nitrogen is d
    // beyond it. Atom order: C, C, O, O, C, N.
    for (scale, expected) in [(INSIDE, 1), (OUTSIDE, 0)] {
        let d = 4.0 * scale;
        let points = [
            p(-1.5, 0.0, 0.0),
            p(0.0, 0.0, 0.0),
            p(0.6, 1.0, 0.0),
            p(0.6, -1.0, 0.0),
            p(0.6 + d + 1.47, 0.0, 0.0),
            p(0.6 + d, 0.0, 0.0),
        ];
        let found = find_with(
            "CC(=O)[O-].C[NH3+]",
            &points,
            0..4,
            4..6,
            &InteractionCriteria::default(),
        );
        let bridges = found
            .of_kind(InteractionKind::SaltBridge)
            .collect::<Vec<_>>();
        assert_eq!(bridges.len(), expected);
        if let Some(bridge) = bridges.first() {
            assert_eq!(bridge.first.role, InteractionRole::Anion);
            assert_eq!(bridge.first.atoms.len(), 3);
            let center = bridge
                .first
                .center
                .scaled(Length::from_nm(1.0).as_angstrom());
            assert!((center - p(0.6, 0.0, 0.0)).norm() < 1e-9);
        }
    }
}
