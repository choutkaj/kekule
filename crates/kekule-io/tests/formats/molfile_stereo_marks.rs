//! Stereo read from Molfile wedges, 3D tetrahedra and atropisomeric axes,
//! and the same stereo from SMILES and from manual edits.

use crate::support::{rdkit_rp6306_atrop_molblock, read_smiles};
use kekule_chem::perception::Perception;
use kekule_core::math::Point3;
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::stereo::{
    StereoCarrier, StereoDescriptor, StereoElement, StereoElementKind, TetrahedralOrientation,
    TetrahedralStereo,
};
use kekule_core::structure::Positions;
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_io::molfile;
use kekule_io::molfile::MolfileRead;
use std::sync::Arc;

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input)?.shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

/// The one molecule of a Molfile and the read it came from.
fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read_record(input)?;
    let topology = exactly_one(read.structure.topology().clone(), "molfile")?;
    Ok((topology, read))
}

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
}

fn rdkit_bms986142_atrop5_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/BMS-986142_atrop5.mol"
    )
}

fn rdkit_zm374979_atrop1_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/ZM374979_atrop1.mol"
    )
}

fn rdkit_zm374979_atrop2_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/ZM374979_atrop2.mol"
    )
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

fn coordinate_tetrahedron(v3000: bool, points: &[[f64; 3]], mark: u8) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = if v3000 {
        format!("coordinate stereo\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1)
    } else {
        format!(
            "coordinate stereo\nkekule\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
            points.len(),
            points.len() - 1
        )
    };
    for (index, [x, y, z]) in points.iter().enumerate() {
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} {z} 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}{z:10.4} {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        let mark = if index == 1 { mark } else { 0 };
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if mark == 0 {
                    String::new()
                } else {
                    format!(" CFG={mark}")
                }
            );
        } else {
            source += &format!("  1{:3}  1{mark:3}  0  0  0\n", index + 1);
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

fn wedge_drawing(points: &[[f64; 2]], scale: f64, mirror: f64, v3000: bool) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = format!(
        "drawing\nkekule\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
        points.len(),
        points.len() - 1
    );
    if v3000 {
        source = format!("drawing\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1);
    }
    for (index, [x, y]) in points.iter().enumerate() {
        let (x, y) = (scale * (x + 3.0), scale * (mirror * y - 2.0));
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} 0 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}    0.0000 {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if index == 1 { " CFG=1" } else { "" }
            );
        } else {
            source += &format!(
                "  1{:3}  1{:3}  0  0  0\n",
                index + 1,
                usize::from(index == 1)
            );
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

fn wedged_tetrahedron(symbol: &str, charge_code: u8, mirror: bool) -> String {
    let y = if mirror { -1.0 } else { 1.0 };
    format!(
        "stereo drawing\nkekule\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 {symbol:<3} 0  {charge_code}  0  0  0  0\n    1.0000    0.0000    0.0000 F   0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0\n    0.0000{y:10.4}    0.0000 Br  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n"
    )
}

#[test]
fn canonical_tetrahedral_stereo_is_identical_across_smiles_molfile_and_manual_sources() {
    let smiles = read_smiles("F[C@](Cl)(Br)I").expect("tetrahedral SMILES should interpret");
    let expected = smiles
        .stereo_elements()
        .next()
        .expect("SMILES should create canonical tetrahedral stereo")
        .1
        .clone();

    let structure = tetrahedral_drawing(&smiles);
    for written in [
        molfile::write_with(
            &structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("canonical stereo should project to V2000")
        .0,
        molfile::write_with(
            &structure,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("canonical stereo should project to V3000")
        .0,
    ] {
        let interpreted = read_molfile(&written).expect("projected Molfile should interpret");
        let actual = interpreted
            .stereo_elements()
            .next()
            .expect("Molfile should recreate canonical tetrahedral stereo")
            .1;
        assert_eq!(actual, &expected);
    }

    let mut manual = kekule_core::topology::TopologyEditor::new();
    let fluorine = manual
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let center = manual.add_atom(carbon()).expect("atom identifier capacity");
    let chlorine = manual
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let bromine = manual
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let iodine = manual
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    for carrier in [fluorine, chlorine, bromine, iodine] {
        manual
            .add_bond(center, carrier, BondOrder::Single)
            .expect("tetrahedral carrier bond");
    }
    let manual_id = manual
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::Atom(bromine),
                    StereoCarrier::Atom(iodine),
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("manual canonical stereo element");
    assert_eq!(manual.stereo_element(manual_id).unwrap(), &expected);
}

#[test]
fn interpretation_materializes_omitted_hydrogen_alongside_atrop_stereo() {
    let (molecule, report) = read_molfile_with_report(rdkit_bms986142_atrop5_molblock())
        .expect("source valence defines the omitted hydrogen");
    assert_eq!(report.created_stereo_elements.len(), 2);
    assert_eq!(
        molecule.atom(AtomIndex::new(10)).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(1)
    );
    assert!(molecule.stereo_elements().any(|(_, element)| matches!(&element.kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(8))));
    let mut perception = perceive(&molecule).unwrap();
    let assigned =
        kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
    assert_eq!(
        assigned
            .assigned
            .iter()
            .map(|assignment| assignment.descriptor)
            .collect::<Vec<_>>(),
        vec![StereoDescriptor::S, StereoDescriptor::P]
    );
}

#[test]
fn interpretation_preserves_one_ring_endpoint_atrop_and_omitted_hydrogen() {
    for fixture in [
        rdkit_zm374979_atrop1_molblock(),
        rdkit_zm374979_atrop2_molblock(),
    ] {
        let (molecule, report) =
            read_molfile_with_report(fixture).expect("omitted source hydrogen interprets");
        assert_eq!(report.created_stereo_elements.len(), 2);
        assert_eq!(
            molecule.atom(AtomIndex::new(3)).unwrap().hydrogens(),
            ImplicitHydrogens::Fixed(1)
        );
        assert!(molecule.stereo_elements().any(|(_, element)| matches!(&element.kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(33))));
        let mut perception = perceive(&molecule).unwrap();
        let assigned =
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
        assert_eq!(
            assigned
                .assigned
                .iter()
                .map(|assignment| assignment.descriptor)
                .collect::<Vec<_>>(),
            vec![StereoDescriptor::R, StereoDescriptor::M]
        );
    }
}

#[test]
fn molfile_unmarked_3d_tetrahedra_use_shared_geometry_without_installing_perception() {
    for v3000 in [false, true] {
        for explicit_count in [3, 4] {
            let mut descriptors = Vec::new();
            for reflected in [false, true] {
                let sign = if reflected { -1.0 } else { 1.0 };
                let points = [
                    [0.0, 0.0, 0.0],
                    [sign, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    [-sign, -1.0, -1.0],
                ];
                let source = coordinate_tetrahedron(v3000, &points[..=explicit_count], 0);
                let (molecule, report) = read_molfile_with_report(&source).unwrap();
                assert_eq!(report.created_stereo_elements.len(), 1);
                assert!(report.issues.is_empty());
                if explicit_count == 3 {
                    assert_eq!(
                        molecule.atom(AtomIndex::new(0)).unwrap().hydrogens(),
                        ImplicitHydrogens::Fixed(1)
                    );
                }
                let mut perception = perceive(&molecule).unwrap();
                let assigned =
                    kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                        .unwrap();
                assert_eq!(assigned.assigned.len(), 1);
                let descriptor = assigned.assigned[0].descriptor;
                // Independently checked with RDKit 2026.03.3 from these CTAB
                // coordinates, including the omitted fourth hydrogen.
                let expected = if (explicit_count == 3) != reflected {
                    StereoDescriptor::R
                } else {
                    StereoDescriptor::S
                };
                assert_eq!(descriptor, expected);
                descriptors.push(descriptor);
            }
            assert_ne!(descriptors[0], descriptors[1]);
        }
    }
}

#[test]
fn molfile_3d_tetrahedral_inference_is_scale_rotation_and_translation_invariant() {
    for scale in [1.0e-100, 1.0, 1.0e100] {
        for rotated in [false, true] {
            let points = [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]
            .map(|[x, y, z]| {
                let [x, y, z] = if rotated { [z, x, y] } else { [x, y, z] };
                [scale * (x + 2.0), scale * (y - 3.0), scale * (z + 4.0)]
            });
            let source = coordinate_tetrahedron(true, &points, 0);
            let (molecule, _) = read_molfile_with_report(&source).unwrap();
            let mut perception = perceive(&molecule).unwrap();
            let assigned =
                kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                    .unwrap();
            assert_eq!(assigned.assigned.len(), 1);
            assert_eq!(assigned.assigned[0].descriptor, StereoDescriptor::R);
        }
    }
}

#[test]
fn crowded_wedge_drawing_respects_carrier_permutations() {
    let points = [
        [6.3981, -0.4499],
        [6.3820, -1.4914],
        [7.2641, 0.0501],
        [6.1950, -0.0800],
        [5.5320, 0.0501],
    ];
    for (order, expected) in [
        ([2, 3, 4], StereoDescriptor::S),
        ([3, 4, 2], StereoDescriptor::S),
        ([4, 2, 3], StereoDescriptor::S),
        ([2, 4, 3], StereoDescriptor::R),
        ([4, 3, 2], StereoDescriptor::R),
        ([3, 2, 4], StereoDescriptor::R),
    ] {
        let permuted = [
            points[0],
            points[1],
            points[order[0]],
            points[order[1]],
            points[order[2]],
        ];
        for v3000 in [false, true] {
            let source = wedge_drawing(&permuted, 1.0, 1.0, v3000);
            let molecule = read_molfile(&source).unwrap();
            let mut perception = perceive(&molecule).unwrap();
            let assigned =
                kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                    .unwrap();
            assert_eq!(assigned.assigned.len(), 1);
            assert_eq!(assigned.assigned[0].descriptor, expected, "{source}");
        }
    }
}

#[test]
fn molfile_wedges_use_drawing_geometry_for_hydrogen_and_lone_pair_carriers() {
    // RDKit 2026.03.5 AssignCIPLabels gives S for the original drawing,
    // and R after reflection, for all four fourth-carrier chemistries.
    for (symbol, charge_code) in [("C", 0), ("S", 0), ("S", 3), ("P", 0)] {
        for (mirror, expected) in [(false, StereoDescriptor::S), (true, StereoDescriptor::R)] {
            let source = wedged_tetrahedron(symbol, charge_code, mirror);
            let molecule = read_molfile(&source).expect("wedged center interprets");
            let mut perception = perceive(&molecule).expect("valence perceives");
            let assigned =
                kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                    .unwrap();
            assert_eq!(assigned.assigned.len(), 1, "{symbol} {charge_code}");
            assert_eq!(assigned.assigned[0].descriptor, expected, "{source}");
        }
    }
}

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

fn tetrahedral_marked_graph() -> (TopologyEditor, AtomIndex, Vec<AtomIndex>, BondIndex) {
    let mut mol = TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let carriers = ["F", "Cl", "Br", "I"]
        .into_iter()
        .map(element_atom)
        .map(|atom| mol.add_atom(atom).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    let mut bonds = Vec::new();
    for carrier in &carriers {
        bonds.push(
            mol.add_bond(center, *carrier, BondOrder::Single)
                .expect("tetrahedral carrier bond"),
        );
    }
    (mol, center, carriers, bonds[0])
}
