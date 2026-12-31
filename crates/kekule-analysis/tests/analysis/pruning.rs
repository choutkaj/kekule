//! Fits that leave out pairs beyond a cutoff and fit again.

use std::sync::Arc;

use kekule_analysis::alignment::{
    fit_pruned_with, fit_with, AlignmentOptions, AtomCorrespondence, PruningOptions, Weighting,
};
use kekule_analysis::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::math::{Matrix3, Point3, RigidTransform, Vector3};
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::Length;

/// A topology of `atoms` carbons in a chain.
fn chain(atoms: usize) -> Arc<Topology> {
    let mut editor = TopologyEditor::new();
    let mut previous = None;
    for _ in 0..atoms {
        let atom = editor
            .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
            .unwrap();
        if let Some(previous) = previous {
            editor.add_bond(previous, atom, BondOrder::Single).unwrap();
        }
        previous = Some(atom);
    }
    Arc::new(editor.finish().unwrap().0)
}

/// `count` points on a helix of radius 2.3 Å rising 1.5 Å per point, in Å.
fn helix(count: usize) -> Vec<Point3> {
    (0..count)
        .map(|index| {
            let angle = index as f64 * 100.0_f64.to_radians();
            Point3::new(2.3 * angle.cos(), 2.3 * angle.sin(), 1.5 * index as f64)
        })
        .collect()
}

fn moved(points: &[Point3]) -> Vec<Point3> {
    let transform = RigidTransform::new(
        Matrix3::from_columns(
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(-1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        (Vector3::new(4.0, -2.0, 1.0)) * Length::from_angstrom(1.0).as_nm(),
    )
    .unwrap();
    points
        .iter()
        .map(|&point| {
            let point = point.scaled(Length::from_angstrom(1.0).as_nm());
            let point = transform.transform_point(point);
            point.scaled(Length::from_nm(1.0).as_angstrom())
        })
        .collect()
}

fn structure(topology: &Arc<Topology>, points: &[Point3]) -> Structure {
    Structure::new(
        Arc::clone(topology),
        Positions::from_angstrom(points).unwrap(),
    )
    .unwrap()
}

/// Fits the moving points onto the reference points pair by pair.
fn pruned(
    moving: &[Point3],
    reference: &[Point3],
    options: PruningOptions<'_>,
) -> Result<kekule_analysis::alignment::PrunedAlignment, AnalysisError> {
    let topology = chain(moving.len());
    let pairs =
        AtomCorrespondence::from_same_layout(Arc::clone(&topology), Arc::clone(&topology)).unwrap();
    fit_pruned_with(
        structure(&topology, moving).as_structure_view(),
        structure(&topology, reference).as_structure_view(),
        &pairs,
        &options,
    )
}

fn angstroms(value: Length) -> f64 {
    value.as_angstrom()
}

#[test]
fn a_displaced_loop_is_left_out_and_nothing_else() {
    let moving = helix(40);
    let mut reference = moved(&moving);
    // Six consecutive points, more than a tenth, move 6 Å.
    for point in &mut reference[20..26] {
        point.x += 6.0;
    }
    let result = pruned(&moving, &reference, PruningOptions::default()).unwrap();
    let expected: Vec<usize> = (0..20).chain(26..40).collect();
    assert_eq!(result.kept_pairs, expected);
    assert_eq!(result.pair_count, 40);
    assert_eq!(result.alignment.selected_atom_count, 34);
    assert!(angstroms(result.alignment.rmsd) < 1.0e-9);
    let expected_all = (6.0 * 36.0 / 40.0_f64).sqrt();
    assert!((angstroms(result.all_pairs_rmsd) - expected_all).abs() < 1.0e-9);
}

#[test]
fn each_round_leaves_out_at_most_a_tenth() {
    // One far outlier skews the first fit so that most pairs lie beyond the
    // cutoff. Leaving them all out at once would leave too few to fit; a
    // tenth at a time leaves out only the outlier.
    let moving = helix(10);
    let mut reference = moved(&moving);
    reference[3].y += 100.0;
    let options = PruningOptions::default();
    let result = pruned(&moving, &reference, options).unwrap();
    assert_eq!(result.kept_pairs, [0, 1, 2, 4, 5, 6, 7, 8, 9]);
    assert!(angstroms(result.alignment.rmsd) < 1.0e-9);

    // Fewer than ten pairs still leave out one per round.
    let moving = helix(5);
    let mut reference = moved(&moving);
    reference[0].z -= 4.0;
    let result = pruned(&moving, &reference, options).unwrap();
    assert_eq!(result.kept_pairs, [1, 2, 3, 4]);
}

#[test]
fn pruning_stops_before_fewer_than_three_pairs() {
    let moving = helix(4);
    let mut reference = moved(&moving);
    reference[1].x += 5.0;
    // Four pairs: the displaced one goes, three stay.
    let result = pruned(&moving, &reference, PruningOptions::default()).unwrap();
    assert_eq!(result.kept_pairs, [0, 2, 3]);

    // Three pairs, one far off: leaving it out would keep two, so all three
    // stay although the fit leaves pairs beyond the cutoff.
    let mut reference = moved(&moving[..3]);
    reference[1].x += 20.0;
    let result = pruned(&moving[..3], &reference, PruningOptions::default()).unwrap();
    assert_eq!(result.kept_pairs, [0, 1, 2]);
    assert!(angstroms(result.alignment.rmsd) > 2.0);
    let difference = angstroms(result.alignment.rmsd) - angstroms(result.all_pairs_rmsd);
    assert!(difference.abs() < 1.0e-12, "{difference}");
}

#[test]
fn kept_pairs_are_fitted_with_their_weights() {
    let moving = helix(12);
    let mut reference = moved(&moving);
    reference[5].x += 3.0;
    reference[5].y -= 0.4;
    for (index, point) in reference.iter_mut().enumerate() {
        point.z += 0.05 * (index % 3) as f64;
    }
    let weights: Vec<f64> = (0..12).map(|index| 1.0 + index as f64).collect();
    let options = PruningOptions {
        fit: AlignmentOptions {
            weighting: Weighting::Explicit(&weights),
            ..AlignmentOptions::default()
        },
        ..PruningOptions::default()
    };
    let result = pruned(&moving, &reference, options).unwrap();
    let kept = result.kept_pairs.to_vec();
    assert!(!kept.contains(&5));
    assert_eq!(kept.len(), 11);

    // The same fit, directly over the kept pairs and their weights.
    let topology = chain(12);
    let atoms = |indices: &[usize]| -> Vec<AtomIndex> {
        indices
            .iter()
            .map(|&index| topology.atom_indices().nth(index).unwrap())
            .collect()
    };
    let ids = atoms(&kept);
    let pairs = AtomCorrespondence::from_pairs(
        Arc::clone(&topology),
        Arc::clone(&topology),
        ids.iter().copied().zip(ids.iter().copied()),
    )
    .unwrap();
    let kept_weights: Vec<f64> = kept.iter().map(|&index| weights[index]).collect();
    let direct = fit_with(
        structure(&topology, &moving).as_structure_view(),
        structure(&topology, &reference).as_structure_view(),
        &pairs,
        &AlignmentOptions {
            weighting: Weighting::Explicit(&kept_weights),
            ..AlignmentOptions::default()
        },
    )
    .unwrap();
    let difference = (angstroms(direct.rmsd) - angstroms(result.alignment.rmsd)).abs();
    assert!(difference < 1.0e-12, "{difference}");
    let probe = Point3::new(1.0, 2.0, 3.0);
    let distance = (direct.transform.transform_point(probe)
        - result.alignment.transform.transform_point(probe))
    .norm();
    assert!(distance < 1.0e-12, "{distance}");

    // Weights must match the number of all pairs.
    let error = pruned(
        &moving,
        &reference,
        PruningOptions {
            fit: AlignmentOptions {
                weighting: Weighting::Explicit(&weights[..11]),
                ..AlignmentOptions::default()
            },
            ..PruningOptions::default()
        },
    )
    .unwrap_err();
    assert!(matches!(error.kind(), AnalysisErrorKind::LengthMismatch(_)));
}

#[test]
fn the_cutoff_is_a_positive_length() {
    let options = PruningOptions::default();
    assert!((angstroms(options.cutoff) - 2.0).abs() < 1.0e-12);
    let options = PruningOptions {
        cutoff: Length::from_angstrom(3.5),
        ..options
    };
    assert!((angstroms(options.cutoff) - 3.5).abs() < 1.0e-12);
    let points = helix(4);
    assert!(pruned(&points, &moved(&points), options).is_ok());
    for cutoff in [
        Length::from_angstrom(0.0),
        Length::from_angstrom(-1.0),
        Length::from_angstrom(f64::NAN),
    ] {
        let options = PruningOptions {
            cutoff,
            ..PruningOptions::default()
        };
        let error = pruned(&points, &moved(&points), options).unwrap_err();
        assert_eq!(error.kind(), &AnalysisErrorKind::InvalidOption);
        assert_eq!(
            error.to_string(),
            "The pruning cutoff is not a positive length."
        );
    }
}
