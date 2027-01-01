//! Every RMSD measure over every scope gives the values of its pairs.

use kekule_analysis::alignment::{
    aligned_rmsd, aligned_rmsd_with, fit_with, fitted_rmsd_with, rmsd_with, AlignedRmsdOptions,
    AtomCorrespondence, Geometries, Pair,
};
use kekule_analysis::clustering::AllPairs;
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::diagnostics::{Countable, IndexOutOfRange};
use kekule_core::math::Point3;
use kekule_core::structure::{Geometry, Positions, StructureSet, StructureView};
use kekule_core::topology::{AtomIndex, AtomSelection};

/// Five geometries of one pentanol backbone, each turned, moved and bent
/// differently, so no two are related by a rigid motion.
fn set() -> StructureSet {
    let topology = kekule_chem::smiles::read("CCCCO").unwrap();
    let base = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.5, 0.1, 0.0),
        Point3::new(2.2, 1.4, 0.2),
        Point3::new(3.7, 1.5, -0.1),
        Point3::new(4.3, 2.8, 0.3),
    ];
    let mut set = StructureSet::new(topology);
    for step in 0..5 {
        let angle = 0.4 * step as f64;
        let (sin, cos) = angle.sin_cos();
        let points = base
            .iter()
            .enumerate()
            .map(|(atom, point)| {
                let bend = 0.05 * (step * atom) as f64 - 0.1 * (atom == 4) as u8 as f64;
                Point3::new(
                    cos * point.x - sin * point.y + step as f64,
                    sin * point.x + cos * point.y - 0.5,
                    point.z + bend,
                )
            })
            .collect::<Vec<_>>();
        let positions = Positions::from_angstrom(points).unwrap();
        set.push(Geometry::new(positions)).unwrap();
    }
    set
}

fn selection(set: &StructureSet, atoms: &[usize]) -> AtomSelection {
    AtomSelection::from_atoms(
        set.shared_topology(),
        atoms.iter().map(|&atom| AtomIndex::new(atom as u32)),
    )
    .unwrap()
}

/// Every geometry of `set`, in order.
fn views(set: &StructureSet) -> Vec<StructureView<'_>> {
    (0..set.len())
        .map(|index| set.get(index).unwrap())
        .collect()
}

#[test]
fn every_measure_gives_the_values_of_its_pairs_over_every_scope() {
    let set = set();
    let all = AtomSelection::all(set.shared_topology());
    let backbone = selection(&set, &[0, 1, 2, 3]);
    let hydroxyl = selection(&set, &[4]);
    let options = Default::default();
    let aligned = AlignedRmsdOptions::default();
    let views = views(&set);
    let pair = |moving: usize, reference: usize| Pair::new(&views[moving], &views[reference]);

    // One value per geometry against geometry 2.
    let direct = rmsd_with(Geometries::new(&set, 2), &all, &options).unwrap();
    let fitted = fitted_rmsd_with(Geometries::new(&set, 2), &backbone, &options).unwrap();
    let moved =
        aligned_rmsd_with(Geometries::new(&set, 2), &backbone, &hydroxyl, &aligned).unwrap();
    for index in 0..set.len() {
        let moving = views[index];
        let reference = views[2];
        let pair = Pair::new(&views[index], &views[2]);
        assert_eq!(
            direct[index].as_nm(),
            rmsd_with(pair, &all, &options).unwrap().as_nm()
        );
        // The fitted RMSD is the post-fit RMSD of the fit, bit for bit.
        let expected = fit_with(moving, reference, &backbone, &options).unwrap();
        assert_eq!(fitted[index].as_nm(), expected.rmsd.as_nm());
        assert_eq!(
            fitted[index].as_nm(),
            fitted_rmsd_with(pair, &backbone, &options).unwrap().as_nm()
        );
        assert_eq!(
            moved[index].as_nm(),
            aligned_rmsd_with(pair, &backbone, &hydroxyl, &aligned)
                .unwrap()
                .as_nm()
        );
    }
    assert_eq!(direct[2].as_nm(), 0.0);
    assert!(fitted[0].as_nm() > 0.0 && moved[0].as_nm() > 0.0);

    // Every pair of listed geometries, lower member moving.
    let listed = [4, 0, 3];
    let pairs = AllPairs::new(&set).indices(listed);
    let direct = rmsd_with(pairs.clone(), &all, &options).unwrap();
    let fitted = fitted_rmsd_with(pairs.clone(), &backbone, &options).unwrap();
    let moved = aligned_rmsd_with(pairs, &backbone, &hydroxyl, &aligned).unwrap();
    for matrix in [&direct, &fitted, &moved] {
        assert_eq!(matrix.member_count(), 3);
    }
    for first in 0..listed.len() {
        for second in first + 1..listed.len() {
            let (moving, reference) = (listed[first], listed[second]);
            let value = |matrix: &kekule_analysis::clustering::DistanceMatrix| {
                matrix.get(first, second).unwrap().as_nm()
            };
            assert_eq!(
                value(&direct),
                rmsd_with(pair(moving, reference), &all, &options)
                    .unwrap()
                    .as_nm()
            );
            assert_eq!(
                value(&fitted),
                fitted_rmsd_with(pair(moving, reference), &backbone, &options)
                    .unwrap()
                    .as_nm()
            );
            assert_eq!(
                value(&moved),
                aligned_rmsd_with(pair(moving, reference), &backbone, &hydroxyl, &aligned)
                    .unwrap()
                    .as_nm()
            );
        }
    }
}

#[test]
fn scopes_refuse_what_they_cannot_measure() {
    let set = set();
    let atoms = AtomSelection::all(set.shared_topology());
    let options = Default::default();

    // A pairwise matrix must not depend on which member moves, for any
    // measure; a correspondence pairs atoms in one direction.
    let ids = set.topology().atom_ids().collect::<Vec<_>>();
    let reversed = AtomCorrespondence::from_pairs(
        set.shared_topology(),
        set.shared_topology(),
        (0..5).map(|atom| (ids[atom], ids[4 - atom])),
    )
    .unwrap();
    for error in [
        rmsd_with(AllPairs::new(&set), &reversed, &options).unwrap_err(),
        fitted_rmsd_with(AllPairs::new(&set), &reversed, &options).unwrap_err(),
        aligned_rmsd(AllPairs::new(&set), &atoms, &reversed).unwrap_err(),
    ] {
        assert!(
            matches!(error.kind(), AnalysisErrorKind::DirectedCorrespondence),
            "{error}"
        );
    }

    // The fitted measure needs three pairs; the direct one does not.
    let two = selection(&set, &[0, 1]);
    assert!(rmsd_with(Geometries::new(&set, 0), &two, &options).is_ok());
    let error = fitted_rmsd_with(Geometries::new(&set, 0), &two, &options).unwrap_err();
    assert!(
        matches!(
            error.kind(),
            AnalysisErrorKind::InsufficientSelectedAtoms { .. }
        ),
        "{error}"
    );
    let error = fitted_rmsd_with(AllPairs::new(&set), &two, &options).unwrap_err();
    assert!(
        matches!(error.kind(), AnalysisErrorKind::Alignment),
        "{error}"
    );
    assert!(rmsd_with(AllPairs::new(&set), &two, &options).is_ok());

    // A reference past the set, and an empty list of pairs.
    let error = rmsd_with(Geometries::new(&set, 5), &atoms, &options).unwrap_err();
    // The reference, not a listed geometry, is out of range.
    assert_eq!(
        error.kind(),
        &AnalysisErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Structure, 5, 5)),
        "{error}"
    );
    let empty = fitted_rmsd_with(AllPairs::new(&set).indices([]), &atoms, &options).unwrap();
    assert!(empty.is_empty());
}
