//! Stereo inferred from 2D drawings and 3D coordinates.

use crate::test_fixtures::{insert_unchecked_stereo, test_positions, tetrahedral_marked_graph};
use kekule_core::math::Point3;
use kekule_core::stereo::{
    StereoCarrier, StereoElement, StereoElementKind, TetrahedralOrientation, TetrahedralStereo,
};
use kekule_core::topology::Rewrite;

#[test]
fn coordinate_stereo_inference_is_read_only_and_materializes_tetrahedral_stereo() {
    let (mol, center, carriers, _) = tetrahedral_marked_graph();
    let positions = test_positions(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, -1.0),
        Point3::new(-1.0, -1.0, 1.0),
    ]);
    let mol = mol.into_unchecked();
    let before = mol.clone();

    let inferred =
        crate::stereo::coordinates::infer_coordinate_stereo(&mol, &positions, &Default::default())
            .expect("3D tetrahedral stereo should be inferred");
    assert_eq!(mol, before);
    assert_eq!(inferred.elements.len(), 1);
    let proposed = &inferred.elements[0];
    match &proposed.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assert_eq!(stereo.center, center);
            assert_eq!(
                stereo.carriers.to_vec(),
                carriers
                    .iter()
                    .copied()
                    .map(StereoCarrier::Atom)
                    .collect::<Vec<_>>()
            );
            assert_eq!(stereo.orientation, Some(TetrahedralOrientation::Clockwise));
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }

    let Rewrite {
        topology: mol,
        report,
        ..
    } = crate::stereo::coordinates::materialize_coordinate_stereo(
        &mol,
        &positions,
        &Default::default(),
    )
    .expect("3D tetrahedral stereo should materialize");
    assert_eq!(report.created_elements.len(), 1);
    let element = mol
        .stereo_element(report.created_elements[0])
        .expect("created stereo element");
    assert_eq!(element, proposed);
}

#[test]
fn coordinate_stereo_materialization_is_transactional_on_invalid_representation() {
    let (mut mol, center, carriers, _) = tetrahedral_marked_graph();
    insert_unchecked_stereo(
        &mut mol,
        StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo {
            center,
            carriers: [
                StereoCarrier::Atom(carriers[0]),
                StereoCarrier::Atom(carriers[0]),
                StereoCarrier::Atom(carriers[1]),
                StereoCarrier::Atom(carriers[2]),
            ],
            orientation: Some(TetrahedralOrientation::Clockwise),
        })),
    );
    let mol = mol.into_unchecked();
    let before = mol.clone();

    let positions = kekule_core::structure::Positions::zeros(mol.atom_count());
    let error = crate::stereo::coordinates::materialize_coordinate_stereo(
        &mol,
        &positions,
        &Default::default(),
    )
    .expect_err("invalid represented stereo must reject materialization");

    assert_eq!(
        error.kind(),
        &crate::diagnostics::ChemistryErrorKind::InvalidStereo
    );
    assert_eq!(mol, before);
}
