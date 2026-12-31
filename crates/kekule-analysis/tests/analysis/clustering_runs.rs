//! Clustering on every thread count returns the single-threaded matrix,
//! clustering, or error.

use std::num::NonZeroUsize;
use std::sync::Arc;

use kekule_analysis::alignment::{self, fitted_rmsd, AlignmentGeometry};
use kekule_analysis::clustering::{cluster_by_radius, AllPairs, Clustering};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::math::Point3;
use kekule_core::structure::{Geometry, Positions, StructureSet};
use kekule_core::topology::{AtomSelection, Topology};
use kekule_core::units::Length;

use crate::errors::{fit_failure, pair_rmsd_failure};
use crate::support::{on_threads, same_on_every_thread_count};

/// Enough atoms that one fit makes a unit of work and four a work item,
/// so small sets split.
const ATOMS: usize = 16_384;

/// Deterministic values in `[0, 1)` from a linear congruential generator.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
}

fn topology(atoms: usize) -> Arc<Topology> {
    Arc::new(
        kekule_chem::smiles::read(&"C".repeat(atoms), &Default::default())
            .unwrap()
            .topology,
    )
}

/// A geometry at `points` and its weight.
fn geometry(points: Vec<Point3>, weight: f64) -> (Geometry, f64) {
    let geometry = Geometry::new(Positions::from_angstrom(points).unwrap());
    (geometry, weight)
}

/// One optional natural-log weight per geometry.
type LogWeights = Vec<Option<f64>>;

/// A set of the geometries and the logarithms of their linear weights.
fn conformers(
    topology: Arc<Topology>,
    members: Vec<(Geometry, f64)>,
) -> (StructureSet, LogWeights) {
    let (geometries, weights): (Vec<_>, Vec<_>) = members.into_iter().unzip();
    let log_weights = weights
        .into_iter()
        .map(|weight| Some(weight.ln()))
        .collect();
    let set = StructureSet::from_geometries(topology, geometries).unwrap();
    (set, log_weights)
}

/// Every pair of the geometries with a log weight, the members a weighted
/// clustering compares.
fn weighted<'a>(set: &'a StructureSet, log_weights: &[Option<f64>]) -> AllPairs<'a> {
    AllPairs::new(set).indices((0..set.len()).filter(|&geometry| log_weights[geometry].is_some()))
}

/// The geometries with a log weight, by descending weight; ties keep index
/// order.
fn ranked(log_weights: &[Option<f64>]) -> Vec<usize> {
    let mut members = (0..log_weights.len())
        .filter(|&geometry| log_weights[geometry].is_some())
        .collect::<Vec<_>>();
    members.sort_by(|&a, &b| log_weights[b].unwrap().total_cmp(&log_weights[a].unwrap()));
    members
}

/// `distinct` random structures, then `copies` of them perturbed by a
/// hundredth of an angstrom, interleaved, with distinct weights. With
/// `collinear`, those members lie on a line instead, so no fit to them
/// succeeds.
fn conformer_set(
    distinct: usize,
    copies: usize,
    collinear: &[usize],
) -> (StructureSet, LogWeights) {
    let topology = topology(ATOMS);
    let mut random = Lcg(7);
    let bases = (0..distinct)
        .map(|_| {
            (0..ATOMS)
                .map(|_| {
                    Point3::new(
                        20.0 * random.next(),
                        20.0 * random.next(),
                        20.0 * random.next(),
                    )
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut geometries = Vec::new();
    let mut next_base = 0;
    for index in 0..distinct + copies {
        let copy = index % 4 == 3 && index / 4 < copies;
        let points = if collinear.contains(&index) {
            (0..ATOMS)
                .map(|atom| Point3::new(atom as f64, 0.0, 0.0))
                .collect()
        } else if copy {
            bases[(index * 7) % distinct]
                .iter()
                .map(|point| {
                    Point3::new(
                        point.x + 0.01 * random.next(),
                        point.y + 0.01 * random.next(),
                        point.z,
                    )
                })
                .collect()
        } else {
            bases[next_base].clone()
        };
        next_base += usize::from(!copy);
        geometries.push(geometry(points, 1.0 + random.next()));
    }
    conformers(topology, geometries)
}

/// `members` copies of `bases` random structures of `atoms` atoms, each
/// displaced by up to its own amplitude of zero to two angstroms, with
/// distinct weights.
fn jittered(atoms: usize, bases: usize, members: usize) -> (StructureSet, LogWeights) {
    let mut random = Lcg(3);
    let bases = (0..bases)
        .map(|_| {
            (0..atoms)
                .map(|_| {
                    Point3::new(
                        5.0 * random.next(),
                        5.0 * random.next(),
                        5.0 * random.next(),
                    )
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let geometries = (0..members)
        .map(|index| {
            let amplitude = 2.0 * random.next();
            let points = bases[index % bases.len()]
                .iter()
                .map(|point| {
                    Point3::new(
                        point.x + amplitude * random.next(),
                        point.y + amplitude * random.next(),
                        point.z + amplitude * random.next(),
                    )
                })
                .collect();
            geometry(points, 1.0 + random.next())
        })
        .collect::<Vec<_>>();
    conformers(topology(atoms), geometries)
}

/// Leader clustering as documented, one fit at a time: members by
/// descending weight join the nearest earlier representative within
/// `radius`, the first on ties, or found a cluster.
fn naive_leaders(
    set: &StructureSet,
    weights: &[Option<f64>],
    atoms: &AtomSelection,
    radius: Length,
) -> Clustering {
    let radius = radius.as_nm();
    let view = |member: usize| set.get(member).unwrap();
    let mut assignments = vec![None; set.len()];
    let mut representatives: Vec<usize> = Vec::new();
    for member in ranked(weights) {
        let mut nearest: Option<(usize, f64)> = None;
        for (cluster, representative) in representatives.iter().enumerate() {
            let rmsd = alignment::fit(
                view(member),
                view(*representative),
                atoms,
                Default::default(),
            )
            .unwrap()
            .rmsd
            .as_nm();
            if rmsd <= radius && nearest.is_none_or(|(_, best)| rmsd < best) {
                nearest = Some((cluster, rmsd));
            }
        }
        assignments[member] = Some(match nearest {
            Some((cluster, _)) => cluster,
            None => {
                representatives.push(member);
                representatives.len() - 1
            }
        });
    }
    Clustering::new(assignments, representatives).unwrap()
}

fn radius() -> Length {
    Length::from_angstrom(0.5)
}

#[test]
fn pairwise_rmsd_is_the_same_on_every_thread_count() {
    let (set, weights) = conformer_set(5, 1, &[]);
    let atoms = AtomSelection::all(set.shared_topology());
    let matrix = same_on_every_thread_count(|| {
        fitted_rmsd(weighted(&set, &weights), &atoms, Default::default())
    });
    assert_eq!(matrix.unwrap().member_count(), 6);

    let (set, weights) = conformer_set(9, 0, &[4, 7]);
    let atoms = AtomSelection::all(set.shared_topology());
    let matrix = same_on_every_thread_count(|| {
        fitted_rmsd(weighted(&set, &weights), &atoms, Default::default())
    });
    assert_eq!(
        pair_rmsd_failure(matrix, 0, 4).kind(),
        &AnalysisErrorKind::DegenerateGeometry {
            geometry: AlignmentGeometry::Reference,
        }
    );
}

#[test]
fn radius_clustering_is_the_same_on_every_thread_count() {
    let (set, weights) = conformer_set(9, 2, &[]);
    let atoms = AtomSelection::all(set.shared_topology());
    let clustering = same_on_every_thread_count(|| {
        cluster_by_radius(&set, radius(), &atoms, Some(&weights), Default::default())
    })
    .unwrap();
    assert_eq!(clustering, naive_leaders(&set, &weights, &atoms, radius()));
    assert_eq!(clustering.representatives().len(), 9);

    let (set, weights) = jittered(6, 7, 120);
    let atoms = AtomSelection::all(set.shared_topology());
    for value in [0.0, 0.4, 0.8, 1.5, 100.0] {
        let radius = Length::from_angstrom(value);
        let clustering = same_on_every_thread_count(|| {
            cluster_by_radius(&set, radius, &atoms, Some(&weights), Default::default())
        });
        assert_eq!(
            clustering.unwrap(),
            naive_leaders(&set, &weights, &atoms, radius),
            "{value} A"
        );
    }

    let (set, weights) = conformer_set(9, 0, &[4, 7]);
    let atoms = AtomSelection::all(set.shared_topology());
    fit_failure(same_on_every_thread_count(|| {
        cluster_by_radius(&set, radius(), &atoms, Some(&weights), Default::default())
    }));
}

#[test]
fn radius_clustering_places_members_as_one_fit_at_a_time_would() {
    let (set, weights) = jittered(6, 7, 120);
    let atoms = AtomSelection::all(set.shared_topology());
    let mut cluster_counts = Vec::new();
    for value in [0.0, 0.4, 0.8, 1.5, 100.0] {
        let radius = Length::from_angstrom(value);
        let expected = naive_leaders(&set, &weights, &atoms, radius);
        cluster_counts.push(expected.representatives().len());
        assert_eq!(
            cluster_by_radius(&set, radius, &atoms, Some(&weights), Default::default()).unwrap(),
            expected,
            "{value} A"
        );
    }
    assert_eq!(cluster_counts.first(), Some(&120));
    assert_eq!(cluster_counts.last(), Some(&1));
    assert!(
        cluster_counts[1..4]
            .iter()
            .all(|count| (2..120).contains(count)),
        "{cluster_counts:?}"
    );
}

/// 1,000 geometries of the first 352 alpha carbons of RCSB 1AKE, each atom
/// displaced by up to a geometry's own amplitude of 0.2 to 1.5 angstroms.
fn adenylate_kinase_geometries() -> (StructureSet, LogWeights, AtomSelection) {
    let structure = kekule_io::mmcif::parse_str(
        include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap()
    .into_structure();
    let alpha_carbons = AtomSelection::for_label_atom_names(structure.shared_topology(), ["CA"]);
    let first = alpha_carbons
        .indices()
        .iter()
        .copied()
        .take(352)
        .collect::<Vec<_>>();
    let selected = AtomSelection::from_atoms(structure.shared_topology(), first).unwrap();
    let structure = structure.subset(&selected).unwrap();
    let topology = structure.shared_topology();
    let atoms = AtomSelection::all(Arc::clone(&topology));
    assert_eq!(atoms.len(), 352);
    let points = structure.positions().values().to_vec();
    let angstrom = Length::from_angstrom(1.0).as_nm();
    let mut random = Lcg(11);
    let mut geometries = Vec::new();
    for _ in 0..1000 {
        let amplitude = angstrom * (0.2 + 1.3 * random.next());
        let mut jiggle = || amplitude * (2.0 * random.next() - 1.0);
        let moved = points
            .iter()
            .map(|point| Point3::new(point.x + jiggle(), point.y + jiggle(), point.z + jiggle()))
            .collect::<Vec<_>>();
        let positions = Positions::from_nm(moved).unwrap();
        geometries.push((Geometry::new(positions), 1.0));
    }
    let (set, weights) = conformers(topology, geometries);
    (set, weights, atoms)
}

#[test]
#[ignore = "timing of 1,000 geometries of 352 atoms; run in release with --ignored --nocapture"]
fn clustering_timing_on_a_thousand_geometries_of_352_atoms() {
    use kekule_analysis::clustering::{cluster_hierarchical, Cut, Linkage};
    use std::time::Instant;

    let (set, weights, atoms) = adenylate_kinase_geometries();
    let available = std::thread::available_parallelism().map_or(1, NonZeroUsize::get);
    let serial = fitted_rmsd(weighted(&set, &weights), &atoms, Default::default()).unwrap();
    let radius = Length::from_angstrom(1.0);
    let leaders =
        cluster_by_radius(&set, radius, &atoms, Some(&weights), Default::default()).unwrap();
    let mut report = format!(
        "1,000 geometries of 352 atoms, {} leader clusters within 1 A:",
        leaders.representatives().len()
    );
    for threads in [1, 2, 4, 6, 8, available] {
        on_threads(threads, || {
            let start = Instant::now();
            let matrix = fitted_rmsd(weighted(&set, &weights), &atoms, Default::default()).unwrap();
            let pairs = start.elapsed();
            assert_eq!(matrix, serial, "{threads} threads");
            let start = Instant::now();
            cluster_hierarchical(
                &set,
                &matrix,
                Some(&weights),
                Linkage::Average,
                Cut::Count(10),
            )
            .unwrap();
            let hierarchical = start.elapsed();
            let start = Instant::now();
            let clustering =
                cluster_by_radius(&set, radius, &atoms, Some(&weights), Default::default())
                    .unwrap();
            let leader = start.elapsed();
            assert_eq!(clustering, leaders, "{threads} threads");
            report += &format!(
                "\n  {threads} threads: matrix {pairs:.2?}, hierarchical cut {hierarchical:.2?}, leader {leader:.2?}"
            );
        });
    }
    eprintln!("{report}");
}
