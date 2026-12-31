use kekule_core::diagnostics::{
    EditError, EditErrorKind, GeometryError, GeometryErrorKind, TopologyMismatch,
};
use std::sync::Arc;

use kekule_analysis::alignment::{self, RmsfAccumulator};
use kekule_analysis::interactions::{
    contact_occupancy, group_contact_occupancy, ContactOccupancyAccumulator,
    GroupContactOccupancyAccumulator,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::structure::{Geometry, Positions, StructureSet};
use kekule_core::topology::{AtomIndex, AtomSelection, Topology};
use kekule_core::units::Length;

use crate::errors::geometry_kind;

/// The selection error behind the invalid selection `result` failed with.
#[track_caller]
fn selection_cause<T: std::fmt::Debug>(result: Result<T, GeometryError>) -> EditError {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &GeometryErrorKind::InvalidSelection);
    assert_eq!(error.to_string(), "The selection is invalid.");
    std::error::Error::source(&error)
        .and_then(|source| source.downcast_ref::<EditError>())
        .expect("an invalid selection has its selection error as source")
        .clone()
}

/// Asserts that `result` failed because its selection names no atom or pair.
#[track_caller]
fn assert_empty_selection<T: std::fmt::Debug>(result: Result<T, GeometryError>) {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &GeometryErrorKind::EmptySelection);
    assert_eq!(error.to_string(), "The selection names no atom or pair.");
}

fn linear_carbon_topology() -> Arc<Topology> {
    Arc::new(
        kekule_chem::smiles::read("CCC", &Default::default())
            .unwrap()
            .topology,
    )
}

fn positions(points: [Point3; 3]) -> Positions {
    Positions::from_nm(points).unwrap()
}

/// One frame per row, with the three atoms on the x axis.
fn trajectory(top: &Arc<Topology>, rows: &[[f64; 3]]) -> StructureSet {
    StructureSet::from_geometries(
        top.clone(),
        rows.iter()
            .map(|row| Geometry::new(positions(row.map(|x| Point3::new(x, 0.0, 0.0))))),
    )
    .unwrap()
}

/// A set of `structures` and their natural-logarithm weights `log_weights`.
fn weighted(
    top: &Arc<Topology>,
    structures: impl IntoIterator<Item = Positions>,
    log_weights: Vec<f64>,
) -> (StructureSet, Vec<Option<f64>>) {
    let set = StructureSet::from_geometries(top.clone(), structures.into_iter().map(Geometry::new))
        .unwrap();
    (set, log_weights.into_iter().map(Some).collect())
}

/// The natural logarithms of linear weights.
fn ln(weights: impl IntoIterator<Item = f64>) -> Vec<f64> {
    weights.into_iter().map(f64::ln).collect()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8, "{a} != {b}");
}

/// Three structures with weights 1, 2, 1: atom 0 at x = 0, 1, 3; atom 1 at
/// x = 0.1 and y = 0, 0, 2; atom 2 fixed far away.
const WEIGHTS: [f64; 3] = [1.0, 2.0, 1.0];

fn weighted_structures() -> [Positions; 3] {
    [(0.0, 0.0), (1.0, 0.0), (3.0, 2.0)].map(|(x, y)| {
        positions([
            Point3::new(x, 0.0, 0.0),
            Point3::new(0.1, y, 0.0),
            Point3::new(5.0, 5.0, 5.0),
        ])
    })
}

/// Hand computation for [`weighted_structures`] with total weight 4:
/// atom 0 has mean 1.25 and variance (1.5625 + 2 × 0.0625 + 3.0625) / 4;
/// atom 1 has mean y 0.5 and variance (0.25 + 2 × 0.25 + 2.25) / 4.
fn expected_weighted_rmsf() -> [f64; 3] {
    [(4.75_f64 / 4.0).sqrt(), (3.0_f64 / 4.0).sqrt(), 0.0]
}

#[test]
fn weighted_accumulators_match_hand_computation() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let structures =
        StructureSet::from_geometries(top.clone(), weighted_structures().map(Geometry::new))
            .unwrap();
    let pairs = [(ids[0], ids[1]), (ids[1], ids[2])];
    let mut rmsf = RmsfAccumulator::new(&AtomSelection::all(top.clone())).unwrap();
    let mut contacts = ContactOccupancyAccumulator::new(&top, pairs, Length::from_nm(1.0)).unwrap();
    for (index, (frame, weight)) in structures.iter().zip(WEIGHTS).enumerate() {
        rmsf.observe(index, &frame, weight).unwrap();
        contacts.observe(index, &frame, weight).unwrap();
    }
    assert_eq!(rmsf.observation_count(), 3);
    assert_eq!(rmsf.total_weight(), 4.0);
    let rmsf = rmsf.finish().unwrap();
    for (value, expected) in rmsf.values().iter().zip(expected_weighted_rmsf()) {
        close(*value, expected);
    }
    assert_eq!(rmsf.total_weight(), 4.0);
    // Distances 0.1, 0.9, and √(2.9² + 2²) nm: in contact in the first two,
    // which carry weight 3 of 4.
    let contacts = contacts.finish().unwrap();
    assert_eq!(contacts.contact_weights(), &[3.0, 0.0]);
    assert_eq!(contacts.total_weight(), 4.0);
    assert_eq!(contacts.observation_count(), 3);
    assert_eq!(
        contacts.contacts().collect::<Vec<_>>(),
        [(pairs[0], 0.75), (pairs[1], 0.0)]
    );
}

#[test]
fn weighted_statistics_observe_the_sample_probabilities() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let (ensemble, weights) = weighted(&top, weighted_structures(), ln([10.0, 20.0, 10.0]));

    let rmsf =
        alignment::rmsf(&ensemble, &AtomSelection::all(top.clone()), Some(&weights)).unwrap();
    for (value, expected) in rmsf.values().iter().zip(expected_weighted_rmsf()) {
        close(*value, expected);
    }
    assert_eq!(rmsf.observation_count(), 3);
    // Samples are observed with their probabilities.
    close(rmsf.total_weight(), 1.0);

    let pairs = [(ids[0], ids[1]), (ids[1], ids[2])];
    let contacts = contact_occupancy(
        &ensemble,
        pairs,
        Length::from_angstrom(10.0),
        Some(&weights),
    )
    .unwrap();
    assert_eq!(contacts.contact_weights(), &[0.75, 0.0]);
    assert_eq!(
        contacts.contacts().collect::<Vec<_>>(),
        [(pairs[0], 0.75), (pairs[1], 0.0)]
    );

    // Weights beyond the floating-point limits, e^1000 times these, give the
    // same probabilities.
    let (extreme, extreme_weights) = weighted(
        &top,
        weighted_structures(),
        WEIGHTS.map(|weight| weight.ln() + 1000.0).to_vec(),
    );
    let extreme = alignment::rmsf(
        &extreme,
        &AtomSelection::all(top.clone()),
        Some(&extreme_weights),
    )
    .unwrap();
    for (value, expected) in extreme.values().iter().zip(expected_weighted_rmsf()) {
        close(*value, expected);
    }

    assert!(matches!(
        geometry_kind(alignment::rmsf(
            &StructureSet::new(top.clone()),
            &AtomSelection::all(top.clone()),
            None
        )),
        GeometryErrorKind::NoObservations
    ));
    assert!(matches!(
        geometry_kind(contact_occupancy(
            &StructureSet::new(top.clone()),
            pairs,
            Length::from_nm(1.0),
            None
        )),
        GeometryErrorKind::NoObservations
    ));
    assert_eq!(
        selection_cause(alignment::rmsf(
            &ensemble,
            &AtomSelection::all(linear_carbon_topology()),
            Some(&weights)
        ))
        .kind(),
        &EditErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
}

#[test]
fn equal_weights_reproduce_frame_counting() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let pairs = [(ids[0], ids[1]), (ids[1], ids[2])];
    let all = AtomSelection::all(top.clone());
    let cutoff = Length::from_nm(2.0);
    let rows = [[0.0, 1.0, 20.0], [2.0, 5.0, 20.0], [4.0, 6.0, 20.0]];
    let t = trajectory(&top, &rows);
    let rmsf = alignment::rmsf(&t, &all, None).unwrap();
    let contacts = contact_occupancy(&t, pairs, cutoff, None).unwrap();
    // Frame counts and population variances (division by N).
    assert_eq!(rmsf.total_weight(), 3.0);
    assert_eq!(contacts.contact_weights(), &[2.0, 0.0]);
    close(rmsf.values()[0], (8.0_f64 / 3.0).sqrt());
    close(rmsf.values()[1], (14.0_f64 / 3.0).sqrt());

    // Any common weight gives the same statistics.
    let mut scaled_rmsf = RmsfAccumulator::new(&all).unwrap();
    let mut scaled_contacts = ContactOccupancyAccumulator::new(&top, pairs, cutoff).unwrap();
    for (index, frame) in t.iter().enumerate() {
        scaled_rmsf.observe(index, &frame, 0.3).unwrap();
        scaled_contacts.observe(index, &frame, 0.3).unwrap();
    }
    for (scaled, unit) in scaled_rmsf
        .finish()
        .unwrap()
        .values()
        .iter()
        .zip(rmsf.values())
    {
        close(*scaled, *unit);
    }
    let scaled_contacts = scaled_contacts.finish().unwrap();
    for ((_, scaled), (_, unit)) in scaled_contacts.contacts().zip(contacts.contacts()) {
        close(scaled, unit);
    }

    // Equal weights of every frame keep every statistic.
    let weights = vec![Some(0.0); 3];
    let ensemble = t.clone();
    for (geometry, frame) in alignment::rmsf(&ensemble, &all, Some(&weights))
        .unwrap()
        .values()
        .iter()
        .zip(rmsf.values())
    {
        close(*geometry, *frame);
    }
    for ((_, geometry), (_, frame)) in contact_occupancy(&ensemble, pairs, cutoff, Some(&weights))
        .unwrap()
        .contacts()
        .zip(contacts.contacts())
    {
        close(geometry, frame);
    }
}

#[test]
fn trajectory_statistics_agree_with_independent_computation() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let pairs = [(ids[0], ids[1]), (ids[1], ids[2])];
    let all = AtomSelection::all(Arc::clone(&top));
    // Large common translation exposes cancellation in E[x²] - E[x]².
    let rows = [
        [1.0e9, 1.0e9 + 1.0, 1.0e9 + 20.0],
        [1.0e9 + 2.0, 1.0e9 + 5.0, 1.0e9 + 20.0],
        [1.0e9 + 4.0, 1.0e9 + 6.0, 1.0e9 + 20.0],
    ];
    let t = trajectory(&top, &rows);
    let before = format!("{t:?}");
    let rmsf = alignment::rmsf(&t, &all, None).unwrap();
    let contacts = contact_occupancy(&t, pairs, Length::from_nm(2.0), None).unwrap();
    assert_eq!(rmsf.observation_count(), 3);
    assert_eq!(rmsf.selection(), &all);
    assert_eq!(contacts.pairs(), &pairs);
    assert!(std::ptr::eq(contacts.topology(), top.as_ref()));
    assert_eq!(contacts.contact_weights(), &[2.0, 0.0]);
    close(contacts.contacts().next().unwrap().1, 2.0 / 3.0);
    close(contacts.cutoff().as_angstrom(), 20.0);
    for (index, (atom, value)) in rmsf.atoms().enumerate() {
        assert_eq!(atom, ids[index]);
        let mut pairwise = 0.0;
        for a in &rows {
            for b in &rows {
                pairwise += (a[index] - b[index]).powi(2);
            }
        }
        close(value.as_nm().powi(2), pairwise / (2.0 * 9.0));
    }
    close(rmsf.values()[0], (8.0_f64 / 3.0).sqrt());
    close(rmsf.values()[1], (14.0_f64 / 3.0).sqrt());
    close(rmsf.values()[2], 0.0);
    let subset = alignment::rmsf(
        &t,
        &AtomSelection::from_atoms(Arc::clone(&top), [ids[2], ids[0]]).unwrap(),
        None,
    )
    .unwrap();
    assert_eq!(
        subset.atoms().map(|(atom, _)| atom).collect::<Vec<_>>(),
        [ids[0], ids[2]]
    );
    assert_eq!(subset.values(), &[rmsf.values()[0], 0.0]);
    close(
        rmsf.values()[0] * Length::from_nm(1.0).as_angstrom(),
        (8.0_f64 / 3.0).sqrt() * 10.0,
    );
    assert_eq!(
        contact_occupancy(&t, pairs, Length::from_angstrom(21.0), None)
            .unwrap()
            .contact_weights(),
        &[2.0, 0.0]
    );
    assert_eq!(format!("{t:?}"), before);
}

#[test]
fn failed_observations_are_atomic_and_retryable_for_both_accumulators() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let pairs = [(ids[0], ids[1]), (ids[1], ids[2])];
    let good = trajectory(&top, &[[0.0, 1.0, 0.0]]);
    // RMSF can fail after updating the first pending atom; contact calculation
    // can fail after the first pending pair. Neither may publish that prefix.
    let bad = trajectory(&top, &[[0.5, 1.0e308, -1.0e308]]);
    let unrelated = trajectory(&linear_carbon_topology(), &[[0.0, 1.0, 0.0]]);
    let mut rmsf = RmsfAccumulator::new(&AtomSelection::all(Arc::clone(&top))).unwrap();
    let mut contacts = ContactOccupancyAccumulator::new(&top, pairs, Length::from_nm(2.0)).unwrap();
    rmsf.observe(10, &good.get(0).unwrap(), 1.0).unwrap();
    contacts.observe(10, &good.get(0).unwrap(), 1.0).unwrap();
    assert_eq!(
        geometry_kind(rmsf.observe(11, &unrelated.get(0).unwrap(), 1.0)),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Observation(11))
    );
    assert_eq!(
        geometry_kind(contacts.observe(11, &unrelated.get(0).unwrap(), 1.0)),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Observation(11))
    );
    assert!(matches!(
        geometry_kind(rmsf.observe(11, &bad.get(0).unwrap(), 1.0)),
        GeometryErrorKind::StatisticOverflow { index: 11, .. }
    ));
    assert!(matches!(
        geometry_kind(contacts.observe(11, &bad.get(0).unwrap(), 1.0)),
        GeometryErrorKind::StatisticOverflow { index: 11, .. }
    ));
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            geometry_kind(rmsf.observe(11, &good.get(0).unwrap(), weight)),
            GeometryErrorKind::InvalidWeight { index: 11 }
        );
        assert_eq!(
            geometry_kind(contacts.observe(11, &good.get(0).unwrap(), weight)),
            GeometryErrorKind::InvalidWeight { index: 11 }
        );
    }
    let mut heavy_rmsf = RmsfAccumulator::new(&AtomSelection::all(Arc::clone(&top))).unwrap();
    let mut heavy_contacts =
        ContactOccupancyAccumulator::new(&top, pairs, Length::from_nm(2.0)).unwrap();
    heavy_rmsf
        .observe(0, &good.get(0).unwrap(), f64::MAX)
        .unwrap();
    heavy_contacts
        .observe(0, &good.get(0).unwrap(), f64::MAX)
        .unwrap();
    assert_eq!(
        geometry_kind(heavy_rmsf.observe(1, &good.get(0).unwrap(), f64::MAX)),
        GeometryErrorKind::WeightOverflow { index: 1 }
    );
    assert_eq!(
        geometry_kind(heavy_contacts.observe(1, &good.get(0).unwrap(), f64::MAX)),
        GeometryErrorKind::WeightOverflow { index: 1 }
    );
    assert_eq!(heavy_rmsf.observation_count(), 1);
    assert_eq!(heavy_contacts.total_weight(), f64::MAX);
    assert_eq!(rmsf.observation_count(), 1);
    assert_eq!(rmsf.total_weight(), 1.0);
    assert_eq!(contacts.observation_count(), 1);
    assert_eq!(contacts.total_weight(), 1.0);
    rmsf.observe(11, &good.get(0).unwrap(), 1.0).unwrap();
    contacts.observe(11, &good.get(0).unwrap(), 1.0).unwrap();
    let rmsf = rmsf.finish().unwrap();
    let contacts = contacts.finish().unwrap();
    assert_eq!(rmsf.observation_count(), 2);
    assert_eq!(rmsf.values(), &[0.0, 0.0, 0.0]);
    assert_eq!(contacts.observation_count(), 2);
    assert_eq!(contacts.contact_weights(), &[2.0, 2.0]);
}

#[test]
fn statistics_reject_empty_or_ambiguous_inputs_and_handle_single_observations() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let all = AtomSelection::all(Arc::clone(&top));
    let empty = AtomSelection::from_atoms(Arc::clone(&top), []).unwrap();
    let cutoff = Length::from_nm(1.0);
    assert_empty_selection(RmsfAccumulator::new(&empty));
    assert!(matches!(
        geometry_kind(RmsfAccumulator::new(&all).unwrap().finish()),
        GeometryErrorKind::NoObservations
    ));
    assert_empty_selection(ContactOccupancyAccumulator::new(&top, [], cutoff));
    assert!(matches!(
        geometry_kind(
            ContactOccupancyAccumulator::new(&top, [(ids[0], ids[1])], cutoff)
                .unwrap()
                .finish()
        ),
        GeometryErrorKind::NoObservations
    ));
    assert!(matches!(
        geometry_kind(ContactOccupancyAccumulator::new(
            &top,
            [(ids[0], ids[0])],
            cutoff
        )),
        GeometryErrorKind::SelfPair { pair: 0 }
    ));
    assert!(matches!(
        geometry_kind(ContactOccupancyAccumulator::new(
            &top,
            [(ids[0], ids[1]), (ids[1], ids[0])],
            cutoff
        )),
        GeometryErrorKind::DuplicatePair { pair: 1 }
    ));
    let invalid = AtomIndex::new(99);
    let cause = selection_cause(ContactOccupancyAccumulator::new(
        &top,
        [(ids[0], invalid)],
        cutoff,
    ));
    assert!(matches!(cause.kind(), EditErrorKind::MissingAtom(_)));
    assert_eq!(cause.to_string(), "Atom 99 is not in the topology.");
    for value in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            geometry_kind(ContactOccupancyAccumulator::new(
                &top,
                [(ids[0], ids[1])],
                Length::from_nm(value)
            )),
            GeometryErrorKind::InvalidCutoff
        ));
    }
    let none = StructureSet::new(top.clone());
    assert!(matches!(
        geometry_kind(alignment::rmsf(&none, &all, None)),
        GeometryErrorKind::NoObservations
    ));
    assert!(matches!(
        geometry_kind(contact_occupancy(&none, [(ids[0], ids[1])], cutoff, None)),
        GeometryErrorKind::NoObservations
    ));
    let one = trajectory(&top, &[[0.0, 0.0, 1.0]]);
    assert_eq!(
        alignment::rmsf(&one, &all, None).unwrap().values(),
        &[0.0, 0.0, 0.0]
    );
    assert_eq!(
        contact_occupancy(&one, [(ids[0], ids[1])], Length::from_nm(0.0), None)
            .unwrap()
            .contact_weights(),
        &[1.0]
    );
    let foreign = AtomSelection::all(linear_carbon_topology());
    assert_eq!(
        selection_cause(alignment::rmsf(&one, &foreign, None)).kind(),
        &EditErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
}

#[test]
fn stored_coordinate_statistics_do_not_implicitly_image_or_align_periodic_frames() {
    let top = linear_carbon_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let mut t = trajectory(&top, &[[0.0, 9.0, 2.0], [1.0, 10.0, 3.0]]);
    let cell = PeriodicCell::orthorhombic(Vector3::new(10.0, 10.0, 10.0), [true; 3]).unwrap();
    for index in 0..t.len() {
        t.get_mut(index).unwrap().set_cell(Some(cell));
    }
    // A minimum-image contact would match; stored distance is nine nanometers.
    assert_eq!(
        contact_occupancy(&t, [(ids[0], ids[1])], Length::from_nm(2.0), None)
            .unwrap()
            .contact_weights(),
        &[0.0]
    );
    for value in alignment::rmsf(&t, &AtomSelection::all(Arc::clone(&top)), None)
        .unwrap()
        .values()
    {
        close(*value, 0.5);
    }
}

/// A chain of `atoms` carbons, whose topology ignores geometry.
fn carbon_chain(atoms: usize) -> Arc<Topology> {
    Arc::new(
        kekule_chem::smiles::read(&"C".repeat(atoms), &Default::default())
            .unwrap()
            .topology,
    )
}

fn group(top: &Arc<Topology>, members: impl IntoIterator<Item = usize>) -> AtomSelection {
    let ids = top.atom_ids().collect::<Vec<_>>();
    AtomSelection::from_atoms(Arc::clone(top), members.into_iter().map(|atom| ids[atom])).unwrap()
}

/// Deterministic points scattered through a box of side `side` at `offset`.
fn scattered(count: usize, seed: u64, side: f64, offset: f64) -> Vec<Point3> {
    let mut state = seed;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count)
        .map(|_| {
            Point3::new(
                offset + next() * side,
                offset + next() * side,
                offset + next() * side,
            )
        })
        .collect()
}

/// Whether any atom of `a` is within `cutoff` of any atom of `b`, testing
/// every atom pair as the atom-pair accumulator does.
fn brute_group_contact(
    points: &[Point3],
    a: &AtomSelection,
    b: &AtomSelection,
    cutoff: f64,
) -> bool {
    a.indices().iter().any(|i| {
        b.indices().iter().any(|j| {
            let delta = points[i.index()] - points[j.index()];
            delta.x.hypot(delta.y).hypot(delta.z) <= cutoff
        })
    })
}

fn frames_trajectory(top: &Arc<Topology>, frames: &[Vec<Point3>]) -> StructureSet {
    StructureSet::from_geometries(
        top.clone(),
        frames
            .iter()
            .map(|points| Geometry::new(Positions::from_nm(points.clone()).unwrap())),
    )
    .unwrap()
}

#[test]
fn group_contacts_agree_with_every_atom_pair_for_small_and_large_groups() {
    let atoms = 120;
    let top = carbon_chain(atoms);
    // Small groups are measured pair by pair; pairs with a 40-atom group
    // search a grid of it.
    let groups = vec![
        group(&top, 0..3),
        group(&top, 3..8),
        group(&top, 8..48),
        group(&top, 48..88),
        group(&top, 88..89),
        group(&top, 89..120),
    ];
    let pairs = vec![(0, 1), (0, 2), (2, 3), (3, 1), (4, 5), (5, 2), (4, 0)];
    for offset in [0.0, -2.5e6, 7.0e9] {
        for cutoff in [0.0, 0.05, 0.3, 0.8, 4.0] {
            let frames = (0..12)
                .map(|frame| {
                    let mut points = scattered(atoms, 17 + frame, 3.0, offset);
                    // Coincident atoms of groups 4 and 5 in some frames.
                    if frame % 3 == 0 {
                        points[89] = points[88];
                    }
                    points
                })
                .collect::<Vec<_>>();
            let weights = (0..frames.len())
                .map(|k| 1.0 + k as f64 * 0.5)
                .collect::<Vec<_>>();
            let mut accumulator = GroupContactOccupancyAccumulator::new(
                &top,
                groups.clone(),
                pairs.clone(),
                Length::from_nm(cutoff),
            )
            .unwrap();
            let trajectory = frames_trajectory(&top, &frames);
            for (index, (frame, weight)) in trajectory.iter().zip(&weights).enumerate() {
                accumulator.observe(index, &frame, *weight).unwrap();
            }
            let result = accumulator.finish().unwrap();
            for (pair, &(a, b)) in pairs.iter().enumerate() {
                let expected = frames
                    .iter()
                    .zip(&weights)
                    .filter(|(points, _)| {
                        brute_group_contact(points, &groups[a], &groups[b], cutoff)
                    })
                    .map(|(_, weight)| weight)
                    .sum::<f64>();
                assert_eq!(
                    result.contact_weights()[pair],
                    expected,
                    "offset {offset}, cutoff {cutoff}, pair {pair}"
                );
            }
        }
    }
}

#[test]
fn group_contacts_keep_contacts_exactly_at_the_cutoff() {
    // Two 20-atom groups on a line, searched through a grid, come within the
    // cutoff only across one gap of exactly the cutoff; one-atom groups give
    // the atom pair's occupancy, and the first atom is apart from the second
    // group.
    let top = carbon_chain(40);
    let ids = top.atom_ids().collect::<Vec<_>>();
    for cutoff in [0.1, 0.125, 0.25, 1.0 / 3.0, 2.0] {
        let mut points = (0..40)
            .map(|atom| Point3::new(atom as f64 * cutoff * 1.5, 0.3, -0.7))
            .collect::<Vec<_>>();
        points[20].x = points[19].x + cutoff;
        let frame = frames_trajectory(&top, &[points.clone()]);
        let quantity = Length::from_nm(cutoff);
        let groups = [
            group(&top, 0..20),
            group(&top, 20..40),
            group(&top, [19]),
            group(&top, [20]),
            group(&top, [0]),
        ];
        let result = group_contact_occupancy(
            &frame,
            groups.clone(),
            [(0, 1), (2, 3), (4, 1)],
            quantity,
            None,
        )
        .unwrap();
        let atom_pair = contact_occupancy(&frame, [(ids[19], ids[20])], quantity, None).unwrap();
        let expected = brute_group_contact(&points, &groups[0], &groups[1], cutoff);
        assert_eq!(result.contact_weights()[0], f64::from(u8::from(expected)));
        assert_eq!(result.contact_weights()[1], atom_pair.contact_weights()[0]);
        assert_eq!(result.contact_weights()[2], 0.0);
        // The gap is exactly the cutoff where the subtraction is exact.
        if points[20].x - points[19].x == cutoff {
            assert!(expected, "cutoff {cutoff}");
        }
    }
}

#[test]
fn group_contacts_weight_samples_by_probability_and_frames_equally() {
    let top = linear_carbon_topology();
    // Atom 0 against atoms 1 and 2: in contact in the first two structures,
    // through different atoms, and apart in the third.
    let rows = [[0.0, 0.1, 5.0], [0.0, 5.0, -0.1], [0.0, 5.0, -5.0]];
    let (ensemble, weights) = weighted(
        &top,
        rows.map(|row| positions(row.map(|x| Point3::new(x, 0.0, 0.0)))),
        ln(WEIGHTS),
    );
    let groups = [group(&top, [0]), group(&top, [1, 2])];
    let cutoff = Length::from_nm(1.0);
    let weighted =
        group_contact_occupancy(&ensemble, groups.clone(), [(1, 0)], cutoff, Some(&weights))
            .unwrap();
    close(weighted.total_weight(), 1.0);
    close(weighted.contacts().next().unwrap().1, 0.75);
    assert_eq!(weighted.pairs(), &[(1, 0)]);
    assert_eq!(weighted.groups(), &groups);
    assert_eq!(weighted.observation_count(), 3);
    assert_eq!(weighted.cutoff(), cutoff);
    let frames =
        group_contact_occupancy(&trajectory(&top, &rows), groups, [(0, 1)], cutoff, None).unwrap();
    assert_eq!(frames.contact_weights(), &[2.0]);
    assert_eq!(frames.total_weight(), 3.0);
    close(frames.contacts().next().unwrap().1, 2.0 / 3.0);
}

#[test]
fn group_contacts_reject_invalid_inputs_and_fail_atomically() {
    let top = linear_carbon_topology();
    let cutoff = Length::from_nm(1.0);
    let groups = || vec![group(&top, [0]), group(&top, [1]), group(&top, [1, 2])];
    let new = |groups: Vec<AtomSelection>, pairs: Vec<(usize, usize)>| {
        GroupContactOccupancyAccumulator::new(&top, groups, pairs, cutoff)
    };
    assert_empty_selection(new(groups(), vec![]));
    assert!(matches!(
        geometry_kind(new(vec![group(&top, [0]), group(&top, [])], vec![(0, 1)])),
        GeometryErrorKind::EmptyGroup { group: 1 }
    ));
    assert!(matches!(
        geometry_kind(new(groups(), vec![(0, 1), (0, 3)])),
        GeometryErrorKind::UnknownGroup { pair: 1 }
    ));
    assert!(matches!(
        geometry_kind(new(groups(), vec![(2, 2)])),
        GeometryErrorKind::SelfPair { pair: 0 }
    ));
    assert!(matches!(
        geometry_kind(new(groups(), vec![(0, 1), (1, 0)])),
        GeometryErrorKind::DuplicatePair { pair: 1 }
    ));
    assert!(matches!(
        geometry_kind(new(groups(), vec![(0, 2), (1, 2)])),
        GeometryErrorKind::OverlappingGroups { pair: 1 }
    ));
    assert_eq!(
        selection_cause(new(
            vec![AtomSelection::all(linear_carbon_topology())],
            vec![(0, 0)]
        ))
        .kind(),
        &EditErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
    for value in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            geometry_kind(GroupContactOccupancyAccumulator::new(
                &top,
                groups(),
                [(0, 1)],
                Length::from_nm(value)
            )),
            GeometryErrorKind::InvalidCutoff
        ));
    }
    assert!(matches!(
        geometry_kind(new(groups(), vec![(0, 1)]).unwrap().finish()),
        GeometryErrorKind::NoObservations
    ));
    assert!(matches!(
        geometry_kind(group_contact_occupancy(
            &StructureSet::new(top.clone()),
            groups(),
            [(0, 1)],
            cutoff,
            None
        )),
        GeometryErrorKind::NoObservations
    ));

    // Distances between the groups overflow in the bad structure, as the
    // atom pair's distance does.
    let mut contacts = new(groups(), vec![(0, 1)]).unwrap();
    let good = trajectory(&top, &[[0.0, 0.5, 9.0]]);
    let bad = trajectory(&top, &[[-1.0e308, 1.0e308, 0.0]]);
    let unrelated = trajectory(&linear_carbon_topology(), &[[0.0, 0.5, 0.0]]);
    contacts.observe(0, &good.get(0).unwrap(), 1.0).unwrap();
    assert_eq!(
        geometry_kind(contacts.observe(1, &unrelated.get(0).unwrap(), 1.0)),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Observation(1))
    );
    assert_eq!(
        geometry_kind(contacts.observe(1, &bad.get(0).unwrap(), 1.0)),
        GeometryErrorKind::StatisticOverflow {
            index: 1,
            atom: AtomIndex::new(0)
        }
    );
    let ids = top.atom_ids().collect::<Vec<_>>();
    assert!(matches!(
        geometry_kind(contact_occupancy(&bad, [(ids[0], ids[1])], cutoff, None)),
        GeometryErrorKind::StatisticOverflow { index: 0, .. }
    ));
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            geometry_kind(contacts.observe(1, &good.get(0).unwrap(), weight)),
            GeometryErrorKind::InvalidWeight { index: 1 }
        );
    }
    assert_eq!(contacts.observation_count(), 1);
    assert_eq!(contacts.total_weight(), 1.0);
    contacts.observe(1, &good.get(0).unwrap(), 2.0).unwrap();
    let result = contacts.finish().unwrap();
    assert_eq!(result.contact_weights(), &[3.0]);
    assert_eq!(result.observation_count(), 2);
}

#[test]
fn set_reductions_leave_out_geometries_without_a_log_weight() {
    let top = linear_carbon_topology();
    let all = AtomSelection::all(top.clone());
    let rows = [[0.0, 1.0, 20.0], [2.0, 5.0, 20.0], [4.0, 6.0, 20.0]];
    let t = trajectory(&top, &rows);
    // Geometry 1 has no log weight; 0 and 2 weigh 1 and 4.
    let log_weights = [Some(0.0), None, Some(4.0_f64.ln())];
    let rmsf = alignment::rmsf(&t, &all, Some(&log_weights)).unwrap();
    assert_eq!(rmsf.observation_count(), 2);
    close(rmsf.total_weight(), 1.0);
    // Atom 0 at 0 and 4 with probabilities 0.2 and 0.8: mean 3.2, variance
    // 0.2 × 3.2² + 0.8 × 0.8² = 2.56.
    close(rmsf.values()[0], 1.6);

    assert_eq!(
        geometry_kind(alignment::rmsf(&t, &all, Some(&[Some(0.0), None]))),
        GeometryErrorKind::LogWeightCount {
            geometries: 3,
            log_weights: 2
        }
    );
    assert_eq!(
        geometry_kind(alignment::rmsf(
            &t,
            &all,
            Some(&[Some(0.0), Some(f64::NAN), None])
        )),
        GeometryErrorKind::NonFiniteLogWeight { geometry: 1 }
    );
    assert_eq!(
        geometry_kind(alignment::rmsf(&t, &all, Some(&[None, None, None]))),
        GeometryErrorKind::NoObservations
    );
}
