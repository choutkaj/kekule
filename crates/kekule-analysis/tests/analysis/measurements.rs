use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::units::Length;
use kekule_core::{
    diagnostics::{EditError, GeometryErrorKind, TopologyMismatch},
    math::{PeriodicCell, Point3, Vector3},
    structure::measure::ConnectivityCheck,
    structure::{Positions, Structure},
    topology::{AtomIndex, AtomSelection},
};

use crate::errors::{assert_geometry_error, geometry_kind};

/// Reads four points in one length unit.
type Reader = fn([Point3; 4]) -> Result<Positions, EditError>;

/// The molecule CCCC at `points`, read by `positions` in its unit.
fn structure(points: [Point3; 4], positions: Reader) -> Structure {
    Structure::new(
        smiles::read("CCCC", &Default::default()).unwrap().topology,
        positions(points).unwrap(),
    )
    .unwrap()
}

fn right_angle() -> [Point3; 4] {
    [
        Point3::new(1.0, 0.0, 0.0),
        Point3::origin(),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 1.0),
    ]
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} != {b}");
}

#[test]
fn named_measurements_have_units_and_a_defined_dihedral_sign() {
    let readers: [(Reader, f64); 2] = [(Positions::from_angstrom, 1.0), (Positions::from_nm, 0.1)];
    for (positions, scale) in readers {
        let structure = structure(
            right_angle().map(|p| Point3::new(p.x * scale, p.y * scale, p.z * scale)),
            positions,
        );
        let [a, b, c, d] =
            <[AtomIndex; 4]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>())
                .unwrap();
        close(
            kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                a,
                b,
                ConnectivityCheck::Unrestricted,
            )
            .unwrap()
            .as_angstrom(),
            1.0,
        );
        close(
            kekule_core::structure::measure::angle(
                structure.as_structure_view(),
                a,
                b,
                c,
                ConnectivityCheck::Unrestricted,
            )
            .unwrap()
            .as_degrees(),
            90.0,
        );
        close(
            kekule_core::structure::measure::dihedral(
                structure.as_structure_view(),
                a,
                b,
                c,
                d,
                ConnectivityCheck::Unrestricted,
            )
            .unwrap()
            .as_degrees(),
            -90.0,
        );
        close(
            kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                a,
                a,
                ConnectivityCheck::Unrestricted,
            )
            .unwrap()
            .as_nm(),
            0.0,
        );
    }
    let reflected = structure(
        right_angle().map(|p| Point3::new(p.x, p.y, -p.z)),
        Positions::from_angstrom,
    );
    let a = reflected.topology().atom_ids().collect::<Vec<_>>();
    close(
        kekule_core::structure::measure::dihedral(
            reflected.as_structure_view(),
            a[0],
            a[1],
            a[2],
            a[3],
            ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_degrees(),
        90.0,
    );
}

#[test]
fn consecutive_bonds_preserve_measurements_in_both_directions() {
    // Include single, double, and triple bonds: order does not affect adjacency.
    let structure = Structure::new(
        smiles::read("C=CC#N", &Default::default())
            .unwrap()
            .topology,
        Positions::from_angstrom(right_angle()).unwrap(),
    )
    .unwrap();
    let ids =
        <[AtomIndex; 4]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>()).unwrap();
    let mut reversed = ids;
    reversed.reverse();
    for [a, b, c, d] in [ids, reversed] {
        assert_eq!(
            kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                a,
                b,
                ConnectivityCheck::ConsecutiveBonds
            ),
            kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                a,
                b,
                ConnectivityCheck::Unrestricted
            )
        );
        assert_eq!(
            kekule_core::structure::measure::angle(
                structure.as_structure_view(),
                a,
                b,
                c,
                ConnectivityCheck::ConsecutiveBonds
            ),
            kekule_core::structure::measure::angle(
                structure.as_structure_view(),
                a,
                b,
                c,
                ConnectivityCheck::Unrestricted
            )
        );
        assert_eq!(
            kekule_core::structure::measure::dihedral(
                structure.as_structure_view(),
                a,
                b,
                c,
                d,
                ConnectivityCheck::ConsecutiveBonds
            ),
            kekule_core::structure::measure::dihedral(
                structure.as_structure_view(),
                a,
                b,
                c,
                d,
                ConnectivityCheck::Unrestricted
            )
        );
    }
}

#[test]
fn optional_connectivity_reports_each_missing_consecutive_pair() {
    let structure = structure(right_angle(), Positions::from_nm);
    let [a, b, c, d] =
        <[AtomIndex; 4]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>()).unwrap();
    assert_eq!(
        ConnectivityCheck::default(),
        ConnectivityCheck::Unrestricted
    );
    for [x, y] in [[a, c], [a, a]] {
        assert_eq!(
            geometry_kind(kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                x,
                y,
                ConnectivityCheck::ConsecutiveBonds
            )),
            GeometryErrorKind::NotBonded { a: x, b: y }
        );
        let unrestricted = kekule_core::structure::measure::distance(
            structure.as_structure_view(),
            x,
            y,
            ConnectivityCheck::Unrestricted,
        )
        .unwrap();
        assert_eq!(
            kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                x,
                y,
                ConnectivityCheck::default()
            )
            .unwrap(),
            unrestricted
        );
    }
    for (atoms, missing) in [([a, c, d], [a, c]), ([a, b, d], [b, d])] {
        let [x, y, z] = atoms;
        assert_eq!(
            geometry_kind(kekule_core::structure::measure::angle(
                structure.as_structure_view(),
                x,
                y,
                z,
                ConnectivityCheck::ConsecutiveBonds
            )),
            GeometryErrorKind::NotBonded {
                a: missing[0],
                b: missing[1]
            }
        );
        let unrestricted = kekule_core::structure::measure::angle(
            structure.as_structure_view(),
            x,
            y,
            z,
            ConnectivityCheck::Unrestricted,
        )
        .unwrap();
        assert_eq!(
            kekule_core::structure::measure::angle(
                structure.as_structure_view(),
                x,
                y,
                z,
                ConnectivityCheck::default()
            )
            .unwrap(),
            unrestricted
        );
    }
    for (atoms, missing) in [
        ([a, c, b, d], [a, c]), // Both first and last pairs missing: report first.
        ([b, a, d, c], [a, d]),
        ([a, b, c, a], [c, a]),
    ] {
        let [w, x, y, z] = atoms;
        assert_eq!(
            geometry_kind(kekule_core::structure::measure::dihedral(
                structure.as_structure_view(),
                w,
                x,
                y,
                z,
                ConnectivityCheck::ConsecutiveBonds
            )),
            GeometryErrorKind::NotBonded {
                a: missing[0],
                b: missing[1]
            }
        );
        let unrestricted = kekule_core::structure::measure::dihedral(
            structure.as_structure_view(),
            w,
            x,
            y,
            z,
            ConnectivityCheck::Unrestricted,
        )
        .unwrap();
        assert_eq!(
            kekule_core::structure::measure::dihedral(
                structure.as_structure_view(),
                w,
                x,
                y,
                z,
                ConnectivityCheck::default()
            )
            .unwrap(),
            unrestricted
        );
    }
}

#[test]
fn identical_molecules_do_not_create_bonds_between_each_other() {
    let topology = smiles::read("CC.CC", &Default::default()).unwrap().topology;
    assert_eq!(topology.unique_molecules().len(), 1);
    let positions = Positions::from_nm(right_angle()).unwrap();
    let structure = Structure::new(topology, positions).unwrap();
    let [a, b, c, d] =
        <[AtomIndex; 4]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>()).unwrap();
    let missing = GeometryErrorKind::NotBonded { a: b, b: c };
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::distance(
            structure.as_structure_view(),
            b,
            c,
            ConnectivityCheck::ConsecutiveBonds
        )),
        missing.clone()
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::angle(
            structure.as_structure_view(),
            a,
            b,
            c,
            ConnectivityCheck::ConsecutiveBonds
        )),
        missing.clone()
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::dihedral(
            structure.as_structure_view(),
            a,
            b,
            c,
            d,
            ConnectivityCheck::ConsecutiveBonds
        )),
        missing.clone()
    );
    assert!(kekule_core::structure::measure::distance(
        structure.as_structure_view(),
        b,
        c,
        ConnectivityCheck::Unrestricted
    )
    .is_ok());
    assert!(kekule_core::structure::measure::angle(
        structure.as_structure_view(),
        a,
        b,
        c,
        ConnectivityCheck::Unrestricted
    )
    .is_ok());
    assert!(kekule_core::structure::measure::dihedral(
        structure.as_structure_view(),
        a,
        b,
        c,
        d,
        ConnectivityCheck::Unrestricted
    )
    .is_ok());
}

#[test]
fn connectivity_checks_reject_invalid_ids_before_missing_bonds() {
    let structure = structure(right_angle(), Positions::from_nm);
    let [a, b, c, _] =
        <[AtomIndex; 4]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>()).unwrap();
    {
        let invalid = AtomIndex::new(99);
        let error = GeometryErrorKind::MissingAtom(invalid);
        assert_eq!(
            geometry_kind(kekule_core::structure::measure::distance(
                structure.as_structure_view(),
                a,
                invalid,
                ConnectivityCheck::ConsecutiveBonds
            )),
            error.clone()
        );
        assert_eq!(
            geometry_kind(kekule_core::structure::measure::angle(
                structure.as_structure_view(),
                a,
                c,
                invalid,
                ConnectivityCheck::ConsecutiveBonds
            )),
            error.clone()
        );
        assert_eq!(
            geometry_kind(kekule_core::structure::measure::dihedral(
                structure.as_structure_view(),
                a,
                c,
                b,
                invalid,
                ConnectivityCheck::ConsecutiveBonds
            )),
            error.clone()
        );
    }
}

#[test]
fn bonded_geometry_is_still_checked_independently() {
    let line = structure(
        [
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ],
        Positions::from_nm,
    );
    let [a, b, c, d] =
        <[AtomIndex; 4]>::try_from(line.topology().atom_ids().collect::<Vec<_>>()).unwrap();
    close(
        kekule_core::structure::measure::angle(
            line.as_structure_view(),
            a,
            b,
            c,
            ConnectivityCheck::ConsecutiveBonds,
        )
        .unwrap()
        .as_degrees(),
        180.0,
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::dihedral(
            line.as_structure_view(),
            a,
            b,
            c,
            d,
            ConnectivityCheck::ConsecutiveBonds
        )),
        GeometryErrorKind::DegenerateGeometry
    );
    // Nonconsecutive repeats are allowed when the geometry remains defined.
    close(
        kekule_core::structure::measure::angle(
            line.as_structure_view(),
            a,
            b,
            a,
            ConnectivityCheck::ConsecutiveBonds,
        )
        .unwrap()
        .as_degrees(),
        0.0,
    );
    let coincident = structure([Point3::origin(); 4], Positions::from_nm);
    let [a, b, c, d] =
        <[AtomIndex; 4]>::try_from(coincident.topology().atom_ids().collect::<Vec<_>>()).unwrap();
    assert_eq!(
        kekule_core::structure::measure::distance(
            coincident.as_structure_view(),
            a,
            b,
            ConnectivityCheck::ConsecutiveBonds
        )
        .unwrap()
        .as_nm(),
        0.0
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::angle(
            coincident.as_structure_view(),
            a,
            b,
            c,
            ConnectivityCheck::ConsecutiveBonds
        )),
        GeometryErrorKind::DegenerateGeometry
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::dihedral(
            coincident.as_structure_view(),
            a,
            b,
            c,
            d,
            ConnectivityCheck::ConsecutiveBonds
        )),
        GeometryErrorKind::DegenerateGeometry
    );
}

#[test]
fn tiny_finite_geometry_normalizes_without_reciprocal_overflow() {
    let tiny = structure(
        right_angle().map(|p| Point3::new(p.x * 1e-310, p.y * 1e-310, p.z * 1e-310)),
        Positions::from_nm,
    );
    let a = tiny.topology().atom_ids().collect::<Vec<_>>();
    close(
        kekule_core::structure::measure::angle(
            tiny.as_structure_view(),
            a[0],
            a[1],
            a[2],
            ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_degrees(),
        90.0,
    );
    close(
        kekule_core::structure::measure::dihedral(
            tiny.as_structure_view(),
            a[0],
            a[1],
            a[2],
            a[3],
            ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_degrees(),
        -90.0,
    );
}

#[test]
fn undefined_geometry_and_numerical_overflow_reject_without_nan_results() {
    let line = structure(
        [
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ],
        Positions::from_nm,
    );
    let a = line.topology().atom_ids().collect::<Vec<_>>();
    close(
        kekule_core::structure::measure::angle(
            line.as_structure_view(),
            a[0],
            a[1],
            a[2],
            ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_degrees(),
        180.0,
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::angle(
            line.as_structure_view(),
            a[0],
            a[0],
            a[1],
            ConnectivityCheck::Unrestricted
        )),
        GeometryErrorKind::DegenerateGeometry
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::dihedral(
            line.as_structure_view(),
            a[0],
            a[1],
            a[2],
            a[3],
            ConnectivityCheck::Unrestricted
        )),
        GeometryErrorKind::DegenerateGeometry
    );
    let invalid = AtomIndex::new(99);
    assert!(matches!(
        geometry_kind(kekule_core::structure::measure::distance(
            line.as_structure_view(),
            invalid,
            a[0],
            ConnectivityCheck::Unrestricted
        )),
        GeometryErrorKind::MissingAtom(_)
    ));
    let huge = structure(
        [
            Point3::new(f64::MAX, 0.0, 0.0),
            Point3::new(-f64::MAX, 0.0, 0.0),
            Point3::origin(),
            Point3::origin(),
        ],
        Positions::from_nm,
    );
    let a = huge.topology().atom_ids().collect::<Vec<_>>();
    assert_geometry_error(
        kekule_core::structure::measure::distance(
            huge.as_structure_view(),
            a[0],
            a[1],
            ConnectivityCheck::Unrestricted,
        ),
        GeometryErrorKind::NumericalFailure,
        "The coordinates exceed the numerical range or precision.",
    );
    let large = structure(
        [
            Point3::new(1e200, 0.0, 0.0),
            Point3::origin(),
            Point3::new(0.0, 1e200, 0.0),
            Point3::new(0.0, 1e200, 1e200),
        ],
        Positions::from_nm,
    );
    let a = large.topology().atom_ids().collect::<Vec<_>>();
    close(
        kekule_core::structure::measure::angle(
            large.as_structure_view(),
            a[0],
            a[1],
            a[2],
            ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_degrees(),
        90.0,
    );
}

#[test]
fn spatial_selection_is_inclusive_unit_aware_and_specific_to_each_view() {
    let mut structure = structure(right_angle(), Positions::from_nm);
    let top = structure.shared_topology();
    let ids = top.atom_ids().collect::<Vec<_>>();
    let all = AtomSelection::all(top.clone());
    let reference = AtomSelection::from_atoms(top.clone(), [ids[1]]).unwrap();
    // Test exact inclusion in nm, separately from conversion:
    // 10 * the floating-point Angstrom scale can round just below 1 nm.
    let selected = kekule_core::structure::measure::within(
        structure.as_structure_view(),
        &all,
        &reference,
        Length::from_nm(1.0),
    )
    .unwrap();
    assert_eq!(selected.indices(), [ids[0], ids[1], ids[2]]);
    assert_eq!(
        kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &all,
            &reference,
            Length::from_angstrom(11.0)
        )
        .unwrap(),
        selected
    );
    let candidates = all.difference(&reference).unwrap();
    assert_eq!(
        kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &candidates,
            &reference,
            Length::from_nm(0.0)
        )
        .unwrap()
        .indices()
        .len(),
        0
    );
    assert_eq!(
        kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &all,
            &reference,
            Length::from_nm(0.0)
        )
        .unwrap(),
        reference
    );
    let empty = AtomSelection::from_atoms(top.clone(), []).unwrap();
    assert_eq!(
        kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &all,
            &empty,
            Length::from_nm(1.0)
        )
        .unwrap(),
        empty
    );
    assert_eq!(
        kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &empty,
            &all,
            Length::from_nm(1.0)
        )
        .unwrap(),
        empty
    );
    for cutoff in [-1.0, f64::NAN, f64::INFINITY] {
        assert_geometry_error(
            kekule_core::structure::measure::within(
                structure.as_structure_view(),
                &empty,
                &reference,
                Length::from_nm(cutoff),
            ),
            GeometryErrorKind::InvalidCutoff,
            "The distance cutoff is negative or not finite.",
        );
    }
    // An independently published equal topology does not.
    let foreign = AtomSelection::all(smiles::read("CCCC", &Default::default()).unwrap().topology);
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &foreign,
            &reference,
            Length::from_nm(1.0)
        )),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &all,
            &foreign,
            Length::from_nm(1.0)
        )),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
    structure
        .set_position(ids[0], Point3::new(10.0, 0.0, 0.0))
        .unwrap();
    assert_eq!(selected.len(), 3); // The earlier atom set stays fixed.
    assert_eq!(
        kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &all,
            &reference,
            Length::from_nm(1.0)
        )
        .unwrap()
        .indices(),
        [ids[1], ids[2]]
    );
    structure.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(10.0, 10.0, 10.0), [true; 3]).unwrap(),
    ));
    close(
        kekule_core::structure::measure::distance(
            structure.as_structure_view(),
            ids[0],
            ids[1],
            ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_nm(),
        10.0,
    );
}

/// Large selections, which `within` searches through a grid, select what
/// measuring every pair selects, in candidate order: seeded atoms, atoms on
/// a 0.25 nm lattice, and atoms exactly at the cutoff.
#[test]
fn spatial_selection_of_many_atoms_matches_every_pair() {
    let count = 400;
    let mut state = 0x853c_49e6_748f_ea9b_u64;
    let mut unit = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let molecule = Arc::new(
        smiles::read(&"C".repeat(count), &Default::default())
            .unwrap()
            .topology,
    );
    for (spread, cutoff) in [
        (3.0, 0.0),
        (3.0, 0.25),
        (3.0, 0.4),
        (8.0, 1.0),
        (1e250, 0.5),
    ] {
        let mut points = Vec::new();
        for index in 0..count {
            let point = match index % 4 {
                0 if index > 0 => {
                    let previous: Point3 = points[index - 1];
                    Point3::new(previous.x, previous.y + cutoff, previous.z)
                }
                1 => Point3::new(
                    (unit() * 12.0).floor() * 0.25,
                    (unit() * 12.0).floor() * 0.25,
                    (unit() * 12.0).floor() * 0.25,
                ),
                _ => Point3::new(unit() * spread, unit() * 3.0, unit() * 3.0),
            };
            points.push(point);
        }
        let structure = Structure::new(
            Arc::clone(&molecule),
            Positions::from_nm(&points[..]).unwrap(),
        )
        .unwrap();
        let top = structure.shared_topology();
        let ids = top.atom_ids().collect::<Vec<_>>();
        let candidates = AtomSelection::from_atoms(
            top.clone(),
            ids.iter()
                .copied()
                .step_by(2)
                .chain(ids.iter().copied().skip(1).step_by(6)),
        )
        .unwrap();
        let reference =
            AtomSelection::from_atoms(top.clone(), ids.iter().copied().skip(1).step_by(3)).unwrap();
        let index = |atom: AtomIndex| ids.iter().position(|id| *id == atom).unwrap();
        let expected = candidates
            .indices()
            .iter()
            .copied()
            .filter(|&atom| {
                reference
                    .indices()
                    .iter()
                    .any(|&other| (points[index(atom)] - points[index(other)]).norm() <= cutoff)
            })
            .collect::<Vec<_>>();
        assert!(!expected.is_empty());
        let selected = kekule_core::structure::measure::within(
            structure.as_structure_view(),
            &candidates,
            &reference,
            Length::from_nm(cutoff),
        )
        .unwrap();
        assert_eq!(selected.indices(), expected, "{spread} {cutoff}");
    }
}

/// A neighbor search finds what measuring every pair finds: seeded atoms,
/// atoms on a 0.25 nm lattice, and atoms exactly at the cutoff, each pair
/// once and in index order.
#[test]
fn neighbor_searches_match_every_pair() {
    let count = 300;
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut unit = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let topology = smiles::read(&vec!["C"; count].join("."), &Default::default())
        .unwrap()
        .topology;
    for (spread, cutoff) in [(3.0, 0.0), (3.0, 0.25), (8.0, 1.0), (1e250, 0.5)] {
        let mut points: Vec<Point3> = Vec::new();
        for index in 0..count {
            points.push(match index % 4 {
                0 if index > 0 => {
                    let previous = points[index - 1];
                    Point3::new(previous.x, previous.y + cutoff, previous.z)
                }
                1 => Point3::new(
                    (unit() * 12.0).floor() * 0.25,
                    (unit() * 12.0).floor() * 0.25,
                    (unit() * 12.0).floor() * 0.25,
                ),
                _ => Point3::new(unit() * spread, unit() * 3.0, unit() * 3.0),
            });
        }
        let structure =
            Structure::new(topology.clone(), Positions::from_nm(&points[..]).unwrap()).unwrap();
        let in_reach = |a: usize, b: usize| (points[a] - points[b]).norm() <= cutoff;
        let search = kekule_core::structure::measure::NeighborSearch::new(
            structure.as_structure_view(),
            None,
            Length::from_nm(cutoff),
        )
        .unwrap();
        assert_eq!(search.atom_count(), count);
        assert!((search.cutoff().as_nm() - cutoff).abs() < 1e-15);
        let expected = (0..count)
            .flat_map(|a| (a + 1..count).map(move |b| (a, b)))
            .filter(|&(a, b)| in_reach(a, b))
            .collect::<Vec<_>>();
        assert!(!expected.is_empty());
        let pairs = search.pairs();
        assert_eq!(
            pairs
                .iter()
                .map(|(atoms, _)| (atoms[0].index(), atoms[1].index()))
                .collect::<Vec<_>>(),
            expected
        );
        for ([a, b], distance) in &pairs {
            close(
                distance.as_nm(),
                (points[a.index()] - points[b.index()]).norm(),
            );
        }
        let probe = points[1];
        let near = search.near(probe);
        assert_eq!(
            near.iter()
                .map(|(atom, _)| atom.index())
                .collect::<Vec<_>>(),
            (0..count)
                .filter(|&atom| in_reach(atom, 1))
                .collect::<Vec<_>>()
        );

        // A selection indexes its atoms only.
        let odd = AtomSelection::from_atoms(
            structure.shared_topology(),
            (1..count as u32).step_by(2).map(AtomIndex::new),
        )
        .unwrap();
        let search = kekule_core::structure::measure::NeighborSearch::new(
            structure.as_structure_view(),
            Some(&odd),
            Length::from_nm(cutoff),
        )
        .unwrap();
        assert_eq!(
            search
                .pairs()
                .iter()
                .map(|(atoms, _)| (atoms[0].index(), atoms[1].index()))
                .collect::<Vec<_>>(),
            expected
                .iter()
                .copied()
                .filter(|&(a, b)| a % 2 == 1 && b % 2 == 1)
                .collect::<Vec<_>>()
        );
    }
}

#[test]
fn neighbor_searches_check_their_cutoff_selection_and_points() {
    let structure = structure(right_angle(), Positions::from_angstrom);
    let view = structure.as_structure_view();
    for cutoff in [
        Length::from_angstrom(-1.0),
        Length::from_angstrom(f64::INFINITY),
    ] {
        assert_geometry_error(
            kekule_core::structure::measure::NeighborSearch::new(view, None, cutoff),
            GeometryErrorKind::InvalidCutoff,
            "The distance cutoff is negative or not finite.",
        );
    }
    let other = smiles::read("C", &Default::default()).unwrap().topology;
    assert_eq!(
        geometry_kind(kekule_core::structure::measure::NeighborSearch::new(
            view,
            Some(&AtomSelection::all(other)),
            Length::from_angstrom(1.0)
        )),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
    let search = kekule_core::structure::measure::NeighborSearch::new(
        view,
        None,
        Length::from_angstrom(1.0),
    )
    .unwrap();
    let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
    assert!(search
        .near(nowhere.scaled(Length::from_angstrom(1.0).as_nm()))
        .is_empty());
}
