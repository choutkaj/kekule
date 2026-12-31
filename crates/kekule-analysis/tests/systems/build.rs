use crate::support::{chain_record, residue_record};
use kekule_analysis::build::{
    self, BoxShape, BoxSizing, NegativeIon, PositiveIon, SoluteChargeBasis, SoluteRadii,
    SolventOptions,
};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::diagnostics::{GeometryErrorKind, TopologyMismatch};
use kekule_core::topology::ResidueLabels;
use kekule_core::units::Length;
use kekule_core::{
    math::{Lattice, PeriodicCell, Point3, Vector3},
    molecule::{Element, VanDerWaalsRadiusSource},
    properties::{PropertyKey, PropertyValue},
    structure::{Positions, Structure},
    topology::{MoleculeClass, ResidueClass},
};
use std::sync::Arc;

fn structure(smiles: &str) -> Structure {
    let topology = kekule_chem::smiles::read(smiles).unwrap();
    let atoms = topology.atom_count();
    Structure::new(topology, Positions::zeros(atoms)).unwrap()
}
fn boxed(smiles: &str) -> Structure {
    let mut m = structure(smiles);
    build::add_periodic_box(&mut m, &BoxSizing::Dimensions(Vector3::new(3.0, 3.0, 3.0))).unwrap();
    m
}
fn options() -> SolventOptions {
    SolventOptions {
        neutralize: false,
        ..SolventOptions::default()
    }
}
fn points(m: &Structure) -> Vec<Point3> {
    m.positions().values().to_vec()
}
fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

#[test]
fn box_shapes_units_padding_and_snapshot_identity() {
    let mut m = structure("CC");
    let atoms = m.topology().atom_indices().collect::<Vec<_>>();
    m.set_atom_positions([
        (atoms[0], Point3::new(20.0, 30.0, 40.0)),
        (atoms[1], Point3::new(22.0, 30.0, 40.0)),
    ])
    .unwrap();
    let source = m.clone();
    // D=2, p=1, so width=3 (not D+2p).
    for (shape, ratio) in [
        (BoxShape::Cube, 1.0),
        (BoxShape::Dodecahedron, 2.0_f64.sqrt() / 2.0),
        (BoxShape::Octahedron, 4.0 / (3.0 * 3.0_f64.sqrt())),
    ] {
        build::add_periodic_box(
            &mut m,
            &BoxSizing::Padding {
                padding: Length::from_angstrom(10.0),
                shape,
            },
        )
        .unwrap();
        assert!((m.cell().unwrap().signed_volume() - 27.0 * ratio).abs() < 1e-12);
        let middle = m.cell().unwrap().center();
        assert!((middle - Point3::new(21.0, 30.0, 40.0)).norm() < 1e-12);
        assert_eq!(m.positions(), source.positions());
        assert!(Arc::ptr_eq(&m.shared_topology(), &source.shared_topology()));
        let geometry = Lattice::new(*m.cell().unwrap()).unwrap();
        assert!((geometry.shortest_translation().unwrap().norm() - 3.0).abs() < 1e-12);
    }
    let mut single = structure("[Na+]");
    build::add_periodic_box(
        &mut single,
        &BoxSizing::Padding {
            padding: Length::from_nm(1.0),
            shape: BoxShape::Cube,
        },
    )
    .unwrap();
    assert_eq!(single.cell().unwrap().signed_volume(), 8.0);
    let cell = PeriodicCell::new(
        [
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(3.0, 0.0, 0.0),
            Vector3::new(0.1, 0.2, 4.0),
        ],
        [true; 3],
    )
    .unwrap();
    build::add_periodic_box(&mut m, &BoxSizing::Cell(cell)).unwrap();
    // An explicit cell keeps its vectors and is placed around the solute.
    let placed = *m.cell().unwrap();
    assert_eq!(placed.vectors(), cell.vectors());
    assert!((placed.center() - Point3::new(21.0, 30.0, 40.0)).norm() < 1e-12);
    build::add_periodic_box(
        &mut m,
        &BoxSizing::Dimensions(
            (Vector3::new(20.0, 30.0, 40.0)) * Length::from_angstrom(1.0).as_nm(),
        ),
    )
    .unwrap();
    assert!((m.cell().unwrap().signed_volume() - 24.0).abs() < 1e-12);
}
#[test]
fn invalid_box_inputs_are_atomic() {
    let mut m = boxed("C");
    let before = m.clone();
    for padding in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(build::add_periodic_box(
            &mut m,
            &BoxSizing::Padding {
                padding: Length::from_nm(padding),
                shape: BoxShape::Cube
            }
        )
        .is_err());
        assert_eq!(m, before);
    }
    assert!(
        build::add_periodic_box(&mut m, &BoxSizing::Dimensions(Vector3::new(0.0, 1.0, 1.0)))
            .is_err()
    );
    let cell =
        PeriodicCell::orthorhombic(Vector3::new(2.0, 2.0, 2.0), [true, false, true]).unwrap();
    assert!(matches!(
        build::add_periodic_box(&mut m, &BoxSizing::Cell(cell))
            .unwrap_err()
            .kind(),
        AnalysisErrorKind::NotFullyPeriodic
    ));
    assert_eq!(m, before);
}

#[test]
fn waters_are_whole_shared_classified_and_periodically_nonclashing() {
    let radius = Element::from_symbol("C")
        .unwrap()
        .van_der_waals_radius(VanDerWaalsRadiusSource::Reference)
        .unwrap()
        .as_nm();
    let water_radius = 0.315_075_240_657_512_4 * 0.5612310241546865;
    for shape in [BoxShape::Cube, BoxShape::Dodecahedron, BoxShape::Octahedron] {
        let mut m = structure("C");
        build::add_periodic_box(
            &mut m,
            &BoxSizing::Padding {
                padding: Length::from_nm(1.0),
                shape,
            },
        )
        .unwrap();
        let old = m.clone();
        let report = build::solvate_with(&mut m, &options()).unwrap();
        assert!(report.waters_added > 100);
        assert_eq!(m.atom_count(), 1 + 3 * report.waters_added);
        assert_eq!(m.topology().bond_count(), 2 * report.waters_added);
        assert_eq!(m.topology().unique_molecules().len(), 2);
        assert_eq!(m.cell(), old.cell());
        assert_eq!(points(&m)[0], points(&old)[0]);
        assert!(!Arc::ptr_eq(&m.shared_topology(), &old.shared_topology()));
        let geometry = Lattice::new(*m.cell().unwrap()).unwrap();
        let mut oxygens = vec![];
        for water in m.topology().molecules().skip(1) {
            assert_eq!(water.class(), MoleculeClass::Water);
            assert_eq!(water.atom_count(), 3);
            assert_eq!(water.bond_count(), 2);
            let atoms = water.atoms();
            assert_eq!(m.topology().atom(atoms[0]).unwrap().element().symbol(), "O");
            let p: Vec<_> = atoms
                .iter()
                .map(|&atom| m.position(atom).unwrap())
                .collect();
            for h in &p[1..] {
                assert!(((*h - p[0]).norm() - 0.09572).abs() < 0.0002);
            }
            let cos =
                (p[1] - p[0]).dot(p[2] - p[0]) / ((p[1] - p[0]).norm() * (p[2] - p[0]).norm());
            assert!((cos.acos().to_degrees() - 104.52).abs() < 0.2);
            assert!(
                geometry
                    .minimum_image(p[0] - Point3::origin())
                    .unwrap()
                    .norm()
                    >= radius + water_radius - 1e-12
            );
            for previous in &oxygens {
                assert!(
                    geometry.minimum_image(p[0] - *previous).unwrap().norm()
                        >= water_radius - 1e-12
                );
            }
            oxygens.push(p[0]);
        }
        for residue in m.topology().residues() {
            assert_eq!(residue.class(), ResidueClass::Water);
        }
        let in_residues = m
            .topology()
            .residues()
            .map(|residue| residue.atoms().len())
            .sum::<usize>();
        assert_eq!(in_residues, 3 * report.waters_added);
    }
}

#[test]
fn charge_salt_rounding_and_seeded_ion_placement() {
    for (source, charge) in [("[Na+]", 1_i64), ("[Cl-]", -1), ("[Mg+2]", 2), ("C", 0)] {
        let initial = boxed(source);
        let mut water_only = initial.clone();
        let nw = build::solvate_with(&mut water_only, &options())
            .unwrap()
            .waters_added;
        let opts = SolventOptions {
            ionic_strength: 0.2,
            ..SolventOptions::default()
        };
        let mut a = initial.clone();
        let mut b = initial.clone();
        let report = build::solvate_with(&mut a, &opts).unwrap();
        assert_eq!(build::solvate_with(&mut b, &opts).unwrap(), report);
        assert_eq!(a.positions(), b.positions());
        let pairs =
            (((nw - charge.unsigned_abs() as usize) as f64 * 0.2 / 55.4) + 0.5).floor() as usize;
        assert_eq!(
            report.positive_ions_added,
            pairs + (-charge).max(0) as usize
        );
        assert_eq!(report.negative_ions_added, pairs + charge.max(0) as usize);
        assert_eq!(
            report.waters_added + report.positive_ions_added + report.negative_ions_added,
            nw
        );
        assert_eq!(
            a.topology()
                .atoms()
                .map(|(_, atom)| i64::from(atom.formal_charge()))
                .sum::<i64>(),
            0
        );
        let geom = Lattice::new(*a.cell().unwrap()).unwrap();
        let ions: Vec<_> = a
            .topology()
            .molecules()
            .filter(|m| m.class() == MoleculeClass::Ion)
            .map(|m| a.position(m.atoms()[0]).unwrap())
            .collect();
        for i in 0..ions.len() {
            for j in i + 1..ions.len() {
                assert!(geom.minimum_image(ions[i] - ions[j]).unwrap().norm() > 0.5);
            }
        }
        let mut changed = initial;
        build::solvate_with(&mut changed, &SolventOptions { seed: 42, ..opts }).unwrap();
        assert_ne!(changed.positions(), a.positions());
    }
}

#[test]
fn overrides_validate_topology_charge_and_ion_species() {
    let mut m = boxed("C");
    let radii = SoluteRadii::new(m.shared_topology(), vec![0.2]).unwrap();
    let other = boxed("C");
    let wrong = SoluteRadii::new(other.shared_topology(), vec![0.2]).unwrap();
    let before = m.clone();
    assert!(matches!(
        build::solvate_with(
            &mut m,
            &SolventOptions {
                solute_radii: Some(wrong),
                ..SolventOptions::default()
            }
        ),
        Err(error) if matches!(
            error.kind(),
            AnalysisErrorKind::TopologyMismatch(TopologyMismatch::SoluteRadii)
        )
    ));
    assert_eq!(m, before);
    assert!(SoluteRadii::new(m.shared_topology(), vec![]).is_err());
    for r in [f64::NAN, f64::INFINITY, -1.0] {
        assert!(SoluteRadii::new(m.shared_topology(), vec![r]).is_err());
    }
    for (pos, neg) in [
        (PositiveIon::Lithium, NegativeIon::Fluoride),
        (PositiveIon::Potassium, NegativeIon::Bromide),
        (PositiveIon::Rubidium, NegativeIon::Iodide),
        (PositiveIon::Cesium, NegativeIon::Chloride),
    ] {
        let mut m = before.clone();
        let report = build::solvate_with(
            &mut m,
            &SolventOptions {
                solute_radii: Some(radii.clone()),
                net_charge: Some(-2),
                positive_ion: pos,
                negative_ion: neg,
                ionic_strength: 0.1,
                ..SolventOptions::default()
            },
        )
        .unwrap();
        assert_eq!(report.positive_ions_added, report.negative_ions_added + 2);
        assert_eq!(report.charge_basis, SoluteChargeBasis::Override);
        assert_eq!(m.topology().atoms().next().unwrap().1.formal_charge(), 0);
    }
}

#[test]
fn errors_leave_every_part_of_structure_unchanged() {
    let mut no_cell = structure("C");
    let before = no_cell.clone();
    assert!(matches!(
        build::solvate_with(&mut no_cell, &options())
            .unwrap_err()
            .kind(),
        AnalysisErrorKind::MissingCell
    ));
    assert_eq!(no_cell, before);
    let mut m = boxed("C");
    let before = m.clone();
    let bad = [
        SolventOptions {
            ionic_strength: -1.0,
            ..options()
        },
        SolventOptions {
            ionic_strength: f64::NAN,
            ..options()
        },
        SolventOptions {
            ion_separation: Length::from_nm(0.0),
            ..options()
        },
        SolventOptions {
            max_candidates: 1,
            ..options()
        },
        SolventOptions {
            net_charge: Some(i64::MAX),
            ..SolventOptions::default()
        },
        SolventOptions {
            net_charge: Some(1),
            ion_separation: Length::from_nm(100.0),
            ..SolventOptions::default()
        },
        SolventOptions {
            ionic_strength: 1000.0,
            ..options()
        },
    ];
    for opts in bad {
        assert!(build::solvate_with(&mut m, &opts).is_err());
        assert_eq!(m, before);
    }
    m.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(3.0, 3.0, 3.0), [true, true, false]).unwrap(),
    ));
    let before = m.clone();
    assert!(matches!(
        build::solvate_with(&mut m, &options()).unwrap_err().kind(),
        AnalysisErrorKind::NotFullyPeriodic
    ));
    assert_eq!(m, before);
    m.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(0.1, 3.0, 3.0), [true; 3]).unwrap(),
    ));
    let before = m.clone();
    assert!(matches!(
        build::solvate_with(&mut m, &options()).unwrap_err().kind(),
        AnalysisErrorKind::NoSolventSpace
    ));
    assert_eq!(m, before);
}

#[test]
fn original_entities_properties_and_existing_water_survive() {
    let source = structure("[H]O[H]");
    let ids = source.topology().atom_indices().collect::<Vec<_>>();
    let mut editor = source.topology().edit();
    let chain = editor.add_chain("SOL1", None).unwrap();
    let residue = editor
        .add_residue(chain, ResidueLabels::new("HOH").with_author_seq_id("123"))
        .unwrap();
    for (i, &atom) in ids.iter().enumerate() {
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor
            .set_label_atom_name(atom, Some(&format!("old{i}")))
            .unwrap();
    }
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("topology_note"), PropertyValue::Int(1))
        .unwrap();
    let (topology, map) = editor.finish().unwrap();
    let mut m = source.edited(topology, &map, &[]).unwrap();
    let chain = m.topology().chains().next().unwrap().index();
    let residue = m.topology().residues().next().unwrap().index();
    m.geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("model_note"), PropertyValue::Int(2))
        .unwrap();
    m.geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key("atom_note"), ids[0], Some(PropertyValue::Int(3)))
        .unwrap();
    build::add_periodic_box(&mut m, &BoxSizing::Dimensions(Vector3::new(3.0, 3.0, 3.0))).unwrap();
    let before = m.clone();
    let report = build::solvate_with(&mut m, &options()).unwrap();
    assert_eq!(
        m.topology()
            .atom_indices()
            .take(ids.len())
            .collect::<Vec<_>>(),
        ids
    );
    assert_eq!(&points(&m)[..ids.len()], points(&before));
    let atom_note = |atom| {
        m.properties()
            .atoms()
            .value(&key("atom_note"), atom)
            .unwrap()
    };
    assert_eq!(atom_note(ids[0]), Some(PropertyValue::Int(3)));
    assert_eq!(atom_note(m.topology().atom_indices().nth(3).unwrap()), None);
    assert_eq!(
        report.cleared_topology_properties,
        vec![key("topology_note")]
    );
    assert_eq!(report.cleared_geometry_properties, vec![key("model_note")]);
    assert_eq!(
        chain_record(m.topology().chain(chain).unwrap()),
        chain_record(before.topology().chain(chain).unwrap())
    );
    assert_eq!(
        residue_record(m.topology().residue(residue).unwrap()),
        residue_record(before.topology().residue(residue).unwrap())
    );
    assert!(m.topology().chains().any(|c| c.label_id() == "SOL2"));
    assert_eq!(before.topology().molecule_count(), 1);
}

#[test]
fn externally_supplied_solute_and_increasing_boxes() {
    // Existing externally sourced CIP corpus molecule; no generated benchmark solute.
    let solute =
        kekule_io::sdf::read(include_str!("../../../kekule/tests/fixtures/cip/VS132.sdf")).unwrap();
    let mut previous = 0;
    for size in [3.0, 4.0, 6.0] {
        let mut m = solute.clone();
        build::add_periodic_box(
            &mut m,
            &BoxSizing::Dimensions(Vector3::new(size, size, size)),
        )
        .unwrap();
        let report = build::solvate_with(&mut m, &options()).unwrap();
        assert!(report.waters_added > previous);
        let density = report.waters_added as f64 / size.powi(3);
        assert!((25.0..35.0).contains(&density), "density={density}");
        assert_eq!(&points(&m)[..solute.atom_count()], points(&solute));
        previous = report.waters_added;
    }
}

#[test]
fn rotated_skewed_and_left_handed_cells_fill_without_moving_solute() {
    for vectors in [
        [
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(2.5, 0.0, 0.0),
            Vector3::new(0.2, 0.4, 2.0),
        ],
        [
            Vector3::new(2.0, 0.3, 0.1),
            Vector3::new(1.8, 1.5, 0.2),
            Vector3::new(0.3, 0.4, 2.0),
        ],
    ] {
        let mut m = structure("C");
        let atom = m.topology().atom_indices().next().unwrap();
        let position = Point3::new(25.0, -11.0, 8.0);
        m.set_atom_positions([(atom, position)]).unwrap();
        let cell = PeriodicCell::new(vectors, [true; 3]).unwrap();
        build::add_periodic_box(&mut m, &BoxSizing::Cell(cell)).unwrap();
        let report = build::solvate_with(&mut m, &options()).unwrap();
        assert!(report.waters_added > 100);
        assert_eq!(m.position(atom).unwrap(), position);
        let geometry = Lattice::new(cell).unwrap();
        for water in m.topology().molecules().skip(1) {
            let oxygen = water.atoms()[0];
            let f = geometry
                .fractional(m.position(oxygen).unwrap() - position)
                .unwrap();
            assert!(f.iter().all(|v| *v >= -0.5 - 1e-12 && *v < 0.5 + 1e-12));
        }
    }
}

#[test]
fn core_periodic_kernel_checks_limits_and_shortest_skew_translation() {
    let cell = PeriodicCell::new(
        [
            Vector3::new(2.0, 0.0, 0.0),
            Vector3::new(1.9, 0.3, 0.0),
            Vector3::new(0.0, 0.0, 2.0),
        ],
        [true; 3],
    )
    .unwrap();
    let geometry = Lattice::new(cell).unwrap();
    assert!((geometry.shortest_translation().unwrap().norm() - 0.1_f64.hypot(0.3)).abs() < 1e-12);
    let error = geometry
        .minimum_image(Vector3::new(f64::NAN, 0.0, 0.0))
        .unwrap_err();
    assert_eq!(error.kind(), &GeometryErrorKind::NumericalFailure);
    assert_eq!(
        error.to_string(),
        "The periodic calculation exceeds the numerical precision or range."
    );
    let bad = PeriodicCell::new(
        [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(1.0, 1e-10, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ],
        [true; 3],
    )
    .unwrap();
    assert!(matches!(
        Lattice::new(bad).unwrap().shortest_translation().unwrap_err().kind(),
        GeometryErrorKind::Limit(limit)
            if limit.resource() == kekule_core::diagnostics::Resource::LatticeImages
                && limit.limit() == kekule_core::math::MAX_LATTICE_IMAGES
                && limit.observed() > limit.limit()
    ));
}

#[test]
fn absent_elemental_radius_requires_an_explicit_override() {
    let mut m = boxed("[Lv]");
    let before = m.clone();
    assert!(matches!(
        build::solvate_with(&mut m, &options()).unwrap_err().kind(),
        AnalysisErrorKind::MissingElementRadius { .. }
    ));
    assert_eq!(m, before);
    let radii = SoluteRadii::new(m.shared_topology(), vec![0.2]).unwrap();
    build::solvate_with(
        &mut m,
        &SolventOptions {
            solute_radii: Some(radii.clone()),
            ..options()
        },
    )
    .unwrap();
    let after = m.clone();
    assert!(matches!(
        build::solvate_with(
            &mut m,
            &SolventOptions {
                solute_radii: Some(radii),
                ..options()
            }
        ),
        Err(error) if matches!(
            error.kind(),
            AnalysisErrorKind::TopologyMismatch(TopologyMismatch::SoluteRadii)
        )
    ));
    assert_eq!(m, after);
}

#[test]
fn all_candidate_waters_can_be_replaced_without_unused_definitions() {
    let initial = boxed("C");
    let mut water_only = initial.clone();
    let count = build::solvate_with(&mut water_only, &options())
        .unwrap()
        .waters_added;
    let mut m = initial;
    let report = build::solvate_with(
        &mut m,
        &SolventOptions {
            net_charge: Some(count as i64),
            ion_separation: Length::from_nm(0.01),
            ..SolventOptions::default()
        },
    )
    .unwrap();
    assert_eq!(report.waters_added, 0);
    assert_eq!(report.negative_ions_added, count);
    assert_eq!(m.topology().unique_molecules().len(), 2);
    assert_eq!(m.atom_count(), 1 + count);
    assert_eq!(m.topology().bond_count(), 0);
}

#[test]
fn translation_that_loses_water_geometry_is_rejected_atomically() {
    let mut m = boxed("C");
    let id = m.topology().atom_indices().next().unwrap();
    m.set_atom_positions([(id, Point3::new(1e20, 0.0, 0.0))])
        .unwrap();
    let before = m.clone();
    let error = build::solvate_with(&mut m, &options()).unwrap_err();
    assert!(matches!(
        error.kind(),
        AnalysisErrorKind::Geometry(cell) if cell.kind() == &GeometryErrorKind::NumericalFailure
    ));
    assert_eq!(
        error.to_string(),
        "The periodic calculation exceeds the numerical precision or range."
    );
    assert_eq!(m, before);
}

#[test]
fn salt_rounds_half_up() {
    let initial = boxed("C");
    let mut water_only = initial.clone();
    let count = build::solvate_with(&mut water_only, &options())
        .unwrap()
        .waters_added;
    for (fraction, expected) in [(0.49, 0), (0.5, 1), (1.49, 1), (1.5, 2)] {
        let concentration = fraction * 55.4 / count as f64;
        let mut m = initial.clone();
        let report = build::solvate_with(
            &mut m,
            &SolventOptions {
                ionic_strength: concentration,
                ..options()
            },
        )
        .unwrap();
        assert_eq!(report.positive_ions_added, expected);
        assert_eq!(report.negative_ions_added, expected);
    }
}

#[test]
fn copies_of_one_seed_water_never_sit_one_distance_apart() {
    // In a 3.9 nm cube, a seed water and its copy one 3 nm tile over meet
    // across the cell boundary 0.9 nm apart, a common nonbonded cutoff, and
    // every pair of a tile recurs in the next, so hundreds of pairs shared
    // one distance. Now at most a chance two do.
    let mut m = structure("O");
    build::add_periodic_box(&mut m, &BoxSizing::Dimensions(Vector3::new(3.9, 3.9, 3.9))).unwrap();
    build::solvate_with(&mut m, &options()).unwrap();
    let oxygens = m
        .topology()
        .atoms()
        .filter(|(_, atom)| atom.element().symbol() == "O")
        .map(|(atom, _)| m.position(atom).unwrap())
        .collect::<Vec<_>>();
    let mut distances = Vec::new();
    for (index, a) in oxygens.iter().enumerate() {
        for b in &oxygens[index + 1..] {
            let d = *b - *a;
            let wrap = |value: f64| value - 3.9 * (value / 3.9).round();
            let distance = Vector3::new(wrap(d.x), wrap(d.y), wrap(d.z)).norm();
            if distance < 1.3 {
                distances.push(distance);
            }
        }
    }
    distances.sort_by(f64::total_cmp);
    let shared = distances
        .chunk_by(|a, b| b - a < 1e-12)
        .map(<[f64]>::len)
        .max()
        .unwrap();
    assert!(shared <= 2, "{shared} oxygen pairs share one distance");
    assert!(distances.iter().all(|d| (d - 0.9).abs() > 1e-9));
}
