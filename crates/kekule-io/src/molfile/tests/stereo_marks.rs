//! Stereo read from SMILES direction marks, Molfile wedges, 3D tetrahedra,
//! atropisomeric axes and V3000 stereo groups.

use crate::molfile;
use crate::test_fixtures::{
    rdkit_rp6306_atrop_molblock, read_molfile_with_report, test_positions, tetrahedral_marked_graph,
};
use kekule_core::math::Point3;
use kekule_core::stereo::{
    StereoCarrier, StereoElement, StereoElementKind, TetrahedralOrientation, TetrahedralStereo,
};
use kekule_core::structure::Structure;
use kekule_core::topology::{BondIndex, Topology};

#[test]
fn molfile_writers_project_tetrahedral_stereo_independent_of_bond_endpoint_storage() {
    let molecule = canonical_tetrahedral_molecule();
    let reversed = reverse_bond_endpoint_storage(&molecule);
    let expected = molecule
        .stereo_elements()
        .next()
        .expect("canonical tetrahedral element")
        .1
        .clone();

    for molecule in [&molecule, &reversed] {
        let before = molecule.clone();
        let structure = tetrahedral_drawing(molecule);
        for written in [
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .expect("V2000 projects tetrahedral stereo")
            .0,
            molfile::write_with(
                &structure,
                &molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .expect("V3000 projects tetrahedral stereo")
            .0,
        ] {
            let (reparsed, report) =
                read_molfile_with_report(&written).expect("projected tetrahedral stereo reparses");
            assert_eq!(report.created_stereo_elements.len(), 1);
            let actual = reparsed
                .stereo_element(report.created_stereo_elements[0])
                .expect("reparsed tetrahedral element");
            assert_eq!(actual.kind, expected.kind);
        }
        assert_eq!(*molecule, before);
    }
}

#[test]
fn geometry_free_molfile_writers_reject_axis_stereo_without_mutating_the_molecule() {
    let (molecule, report) = read_molfile_with_report(rdkit_rp6306_atrop_molblock())
        .expect("RDKit atropisomer fixture interprets");
    let expected = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("canonical axis element");
    let axis = match &expected.kind {
        StereoElementKind::Axis(stereo) => stereo.axis,
        other => panic!("expected canonical axis stereo, found {other:?}"),
    };
    let reversed = reverse_bond_endpoint_storage_except(&molecule, &[axis]);

    for molecule in [&molecule, &reversed] {
        let before = molecule.clone();
        assert!(molfile::write_with(
            molecule,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .is_err());
        assert!(molfile::write_with(
            molecule,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .is_err());
        assert_eq!(*molecule, before);
    }
}

fn tetrahedral_drawing(molecule: &Topology) -> Structure {
    let points = molecule
        .atoms()
        .map(|(_, atom)| match atom.element().symbol() {
            "C" => Point3::origin(),
            "F" => Point3::new(1.0, 0.0, 0.0),
            "Cl" => Point3::new(-1.0, 0.0, 0.0),
            "Br" => Point3::new(0.0, 1.0, 0.0),
            "I" => Point3::new(0.0, -1.0, 0.0),
            _ => unreachable!("tetrahalomethane regression"),
        })
        .collect();
    Structure::new(molecule.clone(), test_positions(points)).unwrap()
}

fn canonical_tetrahedral_molecule() -> Topology {
    let (mut molecule, center, carriers, _) = tetrahedral_marked_graph();
    molecule
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: carriers
                    .into_iter()
                    .map(StereoCarrier::Atom)
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap(),
                orientation: Some(TetrahedralOrientation::CounterClockwise),
            },
        )))
        .expect("canonical tetrahedral element");
    molecule.finish().expect("tetrahedral molecule publishes").0
}

fn reverse_bond_endpoint_storage(molecule: &Topology) -> Topology {
    reverse_bond_endpoint_storage_except(molecule, &[])
}

fn reverse_bond_endpoint_storage_except(molecule: &Topology, excluded: &[BondIndex]) -> Topology {
    let mut editor = molecule.edit();
    for (id, _) in molecule.bonds() {
        if excluded.contains(&id) {
            continue;
        }
        editor.reverse_bond_storage(id);
    }
    editor.into_unchecked()
}
