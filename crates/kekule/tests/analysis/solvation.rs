use crate::support::{chain_record, residue_record};
use kekule::diagnostics::TopologyMismatch;
use kekule::{
    math::{Lattice, PeriodicCell, PeriodicCellError, Point3, Vector3},
    molecule::{Element, VanDerWaalsRadiusSource},
    properties::{PropertyKey, PropertyValue},
    solvation::{
        self, BoxShape, NegativeIon, PeriodicBoxOptions, PositiveIon, SolvationChargeBasis,
        SolvationError, SolvationRadii, SolventOptions,
    },
    structure::{Positions, Structure},
    topology::{AtomSiteMetadata, MoleculeClass, ResidueClass},
    units::{Quantity, ANGSTROM, METER, MOLAR, MOLE, NANOMETER},
};
use std::sync::Arc;

fn structure(smiles: &str) -> Structure {
    let m = kekule::smiles::to_molecules(smiles).unwrap().remove(0);
    Structure::from_molecule(m.clone(), &Positions::zeros(m.atom_count())).unwrap()
}
fn boxed(smiles: &str) -> Structure {
    let mut m = structure(smiles);
    solvation::add_periodic_box(
        &mut m,
        &PeriodicBoxOptions::Dimensions(Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER)),
    )
    .unwrap();
    m
}
fn options() -> SolventOptions {
    SolventOptions::default().with_neutralize(false)
}
fn points(m: &Structure) -> Vec<Point3> {
    m.positions().values().value().to_vec()
}
fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

#[test]
fn box_shapes_units_padding_and_snapshot_identity() {
    let mut m = structure("CC");
    let atoms = m.topology().atom_ids().to_vec();
    m.set_atom_positions([
        (
            atoms[0],
            Quantity::new(Point3::new(20.0, 30.0, 40.0), NANOMETER),
        ),
        (
            atoms[1],
            Quantity::new(Point3::new(22.0, 30.0, 40.0), NANOMETER),
        ),
    ])
    .unwrap();
    let source = m.clone();
    // D=2, p=1, so width=3 (not D+2p).
    for (shape, ratio) in [
        (BoxShape::Cube, 1.0),
        (BoxShape::Dodecahedron, 2.0_f64.sqrt() / 2.0),
        (BoxShape::Octahedron, 4.0 / (3.0 * 3.0_f64.sqrt())),
    ] {
        solvation::add_periodic_box(
            &mut m,
            &PeriodicBoxOptions::Padding {
                padding: Quantity::new(10.0, ANGSTROM),
                shape,
            },
        )
        .unwrap();
        assert!((m.cell().unwrap().signed_volume().into_value() - 27.0 * ratio).abs() < 1e-12);
        let middle = m.cell().unwrap().center().into_value();
        assert!((middle - Point3::new(21.0, 30.0, 40.0)).norm() < 1e-12);
        assert_eq!(m.positions(), source.positions());
        assert!(Arc::ptr_eq(&m.shared_topology(), &source.shared_topology()));
        let geometry = Lattice::new(*m.cell().unwrap()).unwrap();
        assert!((geometry.shortest_translation().unwrap().into_value().norm() - 3.0).abs() < 1e-12);
    }
    let mut single = structure("[Na+]");
    solvation::add_periodic_box(
        &mut single,
        &PeriodicBoxOptions::Padding {
            padding: Quantity::new(1.0, NANOMETER),
            shape: BoxShape::Cube,
        },
    )
    .unwrap();
    assert_eq!(single.cell().unwrap().signed_volume().into_value(), 8.0);
    let cell = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(0.0, 2.0, 0.0),
                Vector3::new(3.0, 0.0, 0.0),
                Vector3::new(0.1, 0.2, 4.0),
            ],
            NANOMETER,
        ),
        [true; 3],
    )
    .unwrap();
    solvation::add_periodic_box(&mut m, &PeriodicBoxOptions::Cell(cell)).unwrap();
    // An explicit cell keeps its vectors and is placed around the solute.
    let placed = *m.cell().unwrap();
    assert_eq!(placed.vectors().into_value(), cell.vectors().into_value());
    assert!((placed.center().into_value() - Point3::new(21.0, 30.0, 40.0)).norm() < 1e-12);
    solvation::add_periodic_box(
        &mut m,
        &PeriodicBoxOptions::Dimensions(Quantity::new(Vector3::new(20.0, 30.0, 40.0), ANGSTROM)),
    )
    .unwrap();
    assert!((m.cell().unwrap().signed_volume().into_value() - 24.0).abs() < 1e-12);
}
#[test]
fn invalid_box_inputs_are_atomic() {
    let mut m = boxed("C");
    let before = m.clone();
    for padding in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(solvation::add_periodic_box(
            &mut m,
            &PeriodicBoxOptions::Padding {
                padding: Quantity::new(padding, NANOMETER),
                shape: BoxShape::Cube
            }
        )
        .is_err());
        assert_eq!(m, before);
    }
    assert!(solvation::add_periodic_box(
        &mut m,
        &PeriodicBoxOptions::Padding {
            padding: Quantity::new(1.0, MOLAR),
            shape: BoxShape::Cube
        }
    )
    .is_err());
    assert!(solvation::add_periodic_box(
        &mut m,
        &PeriodicBoxOptions::Dimensions(Quantity::new(Vector3::new(0.0, 1.0, 1.0), NANOMETER))
    )
    .is_err());
    let cell = PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(2.0, 2.0, 2.0), NANOMETER),
        [true, false, true],
    )
    .unwrap();
    assert!(matches!(
        solvation::add_periodic_box(&mut m, &PeriodicBoxOptions::Cell(cell)),
        Err(SolvationError::NotFullyPeriodic)
    ));
    assert_eq!(m, before);
}

#[test]
fn waters_are_whole_shared_classified_and_periodically_nonclashing() {
    let radius = Element::from_symbol("C")
        .unwrap()
        .van_der_waals_radius(VanDerWaalsRadiusSource::Reference)
        .unwrap()
        .value_in(NANOMETER)
        .unwrap();
    let water_radius = 0.315_075_240_657_512_4 * 0.5612310241546865;
    for shape in [BoxShape::Cube, BoxShape::Dodecahedron, BoxShape::Octahedron] {
        let mut m = structure("C");
        solvation::add_periodic_box(
            &mut m,
            &PeriodicBoxOptions::Padding {
                padding: Quantity::new(1.0, NANOMETER),
                shape,
            },
        )
        .unwrap();
        let old = m.clone();
        let report = solvation::solvate(&mut m, &options()).unwrap();
        assert!(report.waters_added() > 100);
        assert_eq!(m.atom_count(), 1 + 3 * report.waters_added());
        assert_eq!(m.topology().bond_count(), 2 * report.waters_added());
        assert_eq!(m.topology().definition_count(), 2);
        assert_eq!(m.cell(), old.cell());
        assert_eq!(points(&m)[0], points(&old)[0]);
        assert!(!Arc::ptr_eq(&m.shared_topology(), &old.shared_topology()));
        let geometry = Lattice::new(*m.cell().unwrap()).unwrap();
        let mut oxygens = vec![];
        for water in m.topology().instances().skip(1) {
            assert_eq!(water.class(), MoleculeClass::Water);
            assert_eq!(water.molecule().atom_count(), 3);
            assert_eq!(water.molecule().bond_count(), 2);
            let atoms: Vec<_> = water.atoms().collect();
            assert_eq!(atoms[0].element().symbol(), "O");
            let p: Vec<_> = atoms
                .iter()
                .map(|view| m.position(view.id()).unwrap().into_value())
                .collect();
            for h in &p[1..] {
                assert!(((*h - p[0]).norm() - 0.09572).abs() < 0.0002);
            }
            let cos =
                (p[1] - p[0]).dot(p[2] - p[0]) / ((p[1] - p[0]).norm() * (p[2] - p[0]).norm());
            assert!((cos.acos().to_degrees() - 104.52).abs() < 0.2);
            assert!(
                geometry
                    .minimum_image(Quantity::new(p[0] - Point3::origin(), NANOMETER))
                    .unwrap()
                    .into_value()
                    .norm()
                    >= radius + water_radius - 1e-12
            );
            for previous in &oxygens {
                assert!(
                    geometry
                        .minimum_image(Quantity::new(p[0] - *previous, NANOMETER))
                        .unwrap()
                        .into_value()
                        .norm()
                        >= water_radius - 1e-12
                );
            }
            oxygens.push(p[0]);
        }
        for residue in m.topology().residues() {
            assert_eq!(residue.class(), ResidueClass::Water);
        }
        assert_eq!(m.topology().atom_sites().count(), 3 * report.waters_added());
    }
}

#[test]
fn charge_salt_rounding_and_seeded_ion_placement() {
    for (source, charge) in [("[Na+]", 1_i64), ("[Cl-]", -1), ("[Mg+2]", 2), ("C", 0)] {
        let initial = boxed(source);
        let mut water_only = initial.clone();
        let nw = solvation::solvate(&mut water_only, &options())
            .unwrap()
            .waters_added();
        let opts = SolventOptions::default().with_ionic_strength(Quantity::new(0.2, MOLAR));
        let mut a = initial.clone();
        let mut b = initial.clone();
        let report = solvation::solvate(&mut a, &opts).unwrap();
        assert_eq!(solvation::solvate(&mut b, &opts).unwrap(), report);
        assert_eq!(a.positions(), b.positions());
        let pairs =
            (((nw - charge.unsigned_abs() as usize) as f64 * 0.2 / 55.4) + 0.5).floor() as usize;
        assert_eq!(
            report.positive_ions_added(),
            pairs + (-charge).max(0) as usize
        );
        assert_eq!(report.negative_ions_added(), pairs + charge.max(0) as usize);
        assert_eq!(
            report.waters_added() + report.positive_ions_added() + report.negative_ions_added(),
            nw
        );
        assert_eq!(
            a.topology()
                .atoms()
                .map(|atom| i64::from(atom.formal_charge()))
                .sum::<i64>(),
            0
        );
        let geom = Lattice::new(*a.cell().unwrap()).unwrap();
        let ions: Vec<_> = a
            .topology()
            .instances()
            .filter(|m| m.class() == MoleculeClass::Ion)
            .map(|m| {
                a.position(m.atoms().next().unwrap().id())
                    .unwrap()
                    .into_value()
            })
            .collect();
        for i in 0..ions.len() {
            for j in i + 1..ions.len() {
                assert!(
                    geom.minimum_image(Quantity::new(ions[i] - ions[j], NANOMETER))
                        .unwrap()
                        .into_value()
                        .norm()
                        > 0.5
                );
            }
        }
        let mut changed = initial;
        solvation::solvate(&mut changed, &opts.with_seed(42)).unwrap();
        assert_ne!(changed.positions(), a.positions());
    }
}

#[test]
fn overrides_validate_topology_units_charge_and_ion_species() {
    let mut m = boxed("C");
    let radii =
        SolvationRadii::new(m.shared_topology(), Quantity::new(vec![2.0], ANGSTROM)).unwrap();
    let other = boxed("C");
    let wrong =
        SolvationRadii::new(other.shared_topology(), Quantity::new(vec![0.2], NANOMETER)).unwrap();
    let before = m.clone();
    assert!(matches!(
        solvation::solvate(
            &mut m,
            &SolventOptions::default().with_solute_radii(Some(wrong))
        ),
        Err(SolvationError::TopologyMismatch(
            TopologyMismatch::SoluteRadii
        ))
    ));
    assert_eq!(m, before);
    assert!(SolvationRadii::new(m.shared_topology(), Quantity::new(vec![], NANOMETER)).is_err());
    for r in [f64::NAN, f64::INFINITY, -1.0] {
        assert!(
            SolvationRadii::new(m.shared_topology(), Quantity::new(vec![r], NANOMETER)).is_err()
        );
    }
    assert!(SolvationRadii::new(m.shared_topology(), Quantity::new(vec![1.0], MOLAR)).is_err());
    for (pos, neg) in [
        (PositiveIon::Lithium, NegativeIon::Fluoride),
        (PositiveIon::Potassium, NegativeIon::Bromide),
        (PositiveIon::Rubidium, NegativeIon::Iodide),
        (PositiveIon::Cesium, NegativeIon::Chloride),
    ] {
        let mut m = before.clone();
        let report = solvation::solvate(
            &mut m,
            &SolventOptions::default()
                .with_solute_radii(Some(radii.clone()))
                .with_net_charge(Some(-2))
                .with_positive_ion(pos)
                .with_negative_ion(neg)
                .with_ionic_strength(Quantity::new(0.1, MOLAR)),
        )
        .unwrap();
        assert_eq!(
            report.positive_ions_added(),
            report.negative_ions_added() + 2
        );
        assert_eq!(report.charge_basis(), SolvationChargeBasis::Override);
        assert_eq!(m.topology().atoms().next().unwrap().formal_charge(), 0);
    }
    let composed = MOLE.try_div(METER.try_powi(3).unwrap()).unwrap();
    assert_eq!(
        Quantity::new(1000.0, composed)
            .into_unit(MOLAR)
            .unwrap()
            .into_value(),
        1.0
    );
}

#[test]
fn errors_leave_every_part_of_structure_unchanged() {
    let mut no_cell = structure("C");
    let before = no_cell.clone();
    assert!(matches!(
        solvation::solvate(&mut no_cell, &options()),
        Err(SolvationError::MissingCell)
    ));
    assert_eq!(no_cell, before);
    let mut m = boxed("C");
    let before = m.clone();
    let bad = [
        options().with_ionic_strength(Quantity::new(-1.0, MOLAR)),
        options().with_ionic_strength(Quantity::new(f64::NAN, MOLAR)),
        options().with_ionic_strength(Quantity::new(0.1, NANOMETER)),
        options().with_ion_separation(Quantity::new(0.0, NANOMETER)),
        options().with_max_candidates(1),
        SolventOptions::default().with_net_charge(Some(i64::MAX)),
        SolventOptions::default()
            .with_net_charge(Some(1))
            .with_ion_separation(Quantity::new(100.0, NANOMETER)),
        options().with_ionic_strength(Quantity::new(1000.0, MOLAR)),
    ];
    for opts in bad {
        assert!(solvation::solvate(&mut m, &opts).is_err());
        assert_eq!(m, before);
    }
    m.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(
            Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER),
            [true, true, false],
        )
        .unwrap(),
    ));
    let before = m.clone();
    assert!(matches!(
        solvation::solvate(&mut m, &options()),
        Err(SolvationError::NotFullyPeriodic)
    ));
    assert_eq!(m, before);
    m.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(
            Quantity::new(Vector3::new(0.1, 3.0, 3.0), NANOMETER),
            [true; 3],
        )
        .unwrap(),
    ));
    let before = m.clone();
    assert!(matches!(
        solvation::solvate(&mut m, &options()),
        Err(SolvationError::NoSolventSpace)
    ));
    assert_eq!(m, before);
}

#[test]
fn original_entities_properties_and_existing_water_survive() {
    let mut builder = structure("[H]O[H]").into_builder();
    let ids = builder.topology().atom_ids().to_vec();
    let chain = builder
        .topology_mut()
        .hierarchy_mut()
        .add_chain("SOL1", None)
        .unwrap();
    let residue = builder
        .topology_mut()
        .hierarchy_mut()
        .add_residue(chain, "HOH", None, Some("123".into()), None)
        .unwrap();
    for (i, id) in ids.iter().enumerate() {
        builder
            .topology_mut()
            .hierarchy_mut()
            .add_atom_site(
                residue,
                *id,
                AtomSiteMetadata::default().with_label_atom_id(Some(format!("old{i}"))),
            )
            .unwrap();
    }
    builder
        .topology_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("topology_note"), PropertyValue::Int(1))
        .unwrap();
    let mut m = builder.build().unwrap();
    m.geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("model_note"), PropertyValue::Int(2))
        .unwrap();
    let row = m.topology().atom_index(ids[0]).unwrap();
    m.geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key("atom_note"), row, Some(PropertyValue::Int(3)))
        .unwrap();
    solvation::add_periodic_box(
        &mut m,
        &PeriodicBoxOptions::Dimensions(Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER)),
    )
    .unwrap();
    let before = m.clone();
    let report = solvation::solvate(&mut m, &options()).unwrap();
    assert_eq!(&m.topology().atom_ids()[..ids.len()], ids);
    assert_eq!(&points(&m)[..ids.len()], points(&before));
    assert_eq!(
        m.atom(ids[0]).unwrap().geometry_property(&key("atom_note")),
        Some(PropertyValue::Int(3))
    );
    assert_eq!(
        m.atom(m.topology().atom_ids()[3])
            .unwrap()
            .geometry_property(&key("atom_note")),
        None
    );
    assert_eq!(
        report.cleared_topology_properties(),
        vec![key("topology_note")]
    );
    assert_eq!(
        report.cleared_geometry_properties(),
        vec![key("model_note")]
    );
    assert_eq!(
        chain_record(m.topology().chain(chain).unwrap()),
        chain_record(before.topology().chain(chain).unwrap())
    );
    assert_eq!(
        residue_record(m.topology().residue(residue).unwrap()),
        residue_record(before.topology().residue(residue).unwrap())
    );
    assert!(m.topology().chains().any(|c| c.label_id() == "SOL2"));
    assert_eq!(before.topology().instance_count(), 1);
}

#[test]
fn externally_supplied_solute_and_increasing_boxes() {
    // Existing externally sourced CIP corpus molecule; no generated benchmark solute.
    let doc = kekule::sdf::parse_str(
        include_str!("../fixtures/cip/VS132.sdf"),
        Default::default(),
    )
    .unwrap();
    let solute = doc.records()[0]
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    let mut previous = 0;
    for size in [3.0, 4.0, 6.0] {
        let mut m = solute.clone();
        solvation::add_periodic_box(
            &mut m,
            &PeriodicBoxOptions::Dimensions(Quantity::new(
                Vector3::new(size, size, size),
                NANOMETER,
            )),
        )
        .unwrap();
        let report = solvation::solvate(&mut m, &options()).unwrap();
        assert!(report.waters_added() > previous);
        let density = report.waters_added() as f64 / size.powi(3);
        assert!((25.0..35.0).contains(&density), "density={density}");
        assert_eq!(&points(&m)[..solute.atom_count()], points(&solute));
        previous = report.waters_added();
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
        let atom = m.topology().atom_ids()[0];
        let position = Point3::new(25.0, -11.0, 8.0);
        m.set_atom_positions([(atom, Quantity::new(position, NANOMETER))])
            .unwrap();
        let cell = PeriodicCell::new(Quantity::new(vectors, NANOMETER), [true; 3]).unwrap();
        solvation::add_periodic_box(&mut m, &PeriodicBoxOptions::Cell(cell)).unwrap();
        let report = solvation::solvate(&mut m, &options()).unwrap();
        assert!(report.waters_added() > 100);
        assert_eq!(m.position(atom).unwrap().into_value(), position);
        let geometry = Lattice::new(cell).unwrap();
        for water in m.topology().instances().skip(1) {
            let oxygen = water.atoms().next().unwrap().id();
            let f = geometry
                .fractional(Quantity::new(
                    m.position(oxygen).unwrap().into_value() - position,
                    NANOMETER,
                ))
                .unwrap();
            assert!(f.iter().all(|v| *v >= -0.5 - 1e-12 && *v < 0.5 + 1e-12));
        }
    }
}

#[test]
fn core_periodic_kernel_checks_limits_and_shortest_skew_translation() {
    let cell = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(2.0, 0.0, 0.0),
                Vector3::new(1.9, 0.3, 0.0),
                Vector3::new(0.0, 0.0, 2.0),
            ],
            NANOMETER,
        ),
        [true; 3],
    )
    .unwrap();
    let geometry = Lattice::new(cell).unwrap();
    assert!(
        (geometry.shortest_translation().unwrap().into_value().norm() - 0.1_f64.hypot(0.3)).abs()
            < 1e-12
    );
    assert!(matches!(
        geometry.minimum_image(Quantity::new(Vector3::new(f64::NAN, 0.0, 0.0), NANOMETER)),
        Err(PeriodicCellError::NumericalFailure)
    ));
    let bad = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(1.0, 1e-10, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
            ],
            NANOMETER,
        ),
        [true; 3],
    )
    .unwrap();
    assert!(matches!(
        Lattice::new(bad).unwrap().shortest_translation(),
        Err(PeriodicCellError::LimitExceeded(limit))
            if limit.resource() == kekule::diagnostics::Resource::LatticeImages
                && limit.limit() == kekule::math::MAX_LATTICE_IMAGES
                && limit.observed() > limit.limit()
    ));
}

#[test]
fn absent_elemental_radius_requires_an_explicit_override() {
    let mut m = boxed("[Lv]");
    let before = m.clone();
    assert!(matches!(
        solvation::solvate(&mut m, &options()),
        Err(SolvationError::MissingElementRadius(_))
    ));
    assert_eq!(m, before);
    let radii =
        SolvationRadii::new(m.shared_topology(), Quantity::new(vec![0.2], NANOMETER)).unwrap();
    solvation::solvate(&mut m, &options().with_solute_radii(Some(radii.clone()))).unwrap();
    let after = m.clone();
    assert!(matches!(
        solvation::solvate(&mut m, &options().with_solute_radii(Some(radii))),
        Err(SolvationError::TopologyMismatch(
            TopologyMismatch::SoluteRadii
        ))
    ));
    assert_eq!(m, after);
}

#[test]
fn all_candidate_waters_can_be_replaced_without_unused_definitions() {
    let initial = boxed("C");
    let mut water_only = initial.clone();
    let count = solvation::solvate(&mut water_only, &options())
        .unwrap()
        .waters_added();
    let mut m = initial;
    let report = solvation::solvate(
        &mut m,
        &SolventOptions::default()
            .with_net_charge(Some(count as i64))
            .with_ion_separation(Quantity::new(0.01, NANOMETER)),
    )
    .unwrap();
    assert_eq!(report.waters_added(), 0);
    assert_eq!(report.negative_ions_added(), count);
    assert_eq!(m.topology().definition_count(), 2);
    assert_eq!(m.atom_count(), 1 + count);
    assert_eq!(m.topology().bond_count(), 0);
}

#[test]
fn translation_that_loses_water_geometry_is_rejected_atomically() {
    let mut m = boxed("C");
    let id = m.topology().atom_ids()[0];
    m.set_atom_positions([(id, Quantity::new(Point3::new(1e20, 0.0, 0.0), NANOMETER))])
        .unwrap();
    let before = m.clone();
    assert!(matches!(
        solvation::solvate(&mut m, &options()),
        Err(SolvationError::Cell(error)) if *error == PeriodicCellError::NumericalFailure
    ));
    assert_eq!(m, before);
}

#[test]
fn salt_rounds_half_up_and_molarity_accepts_composed_units() {
    let initial = boxed("C");
    let mut water_only = initial.clone();
    let count = solvation::solvate(&mut water_only, &options())
        .unwrap()
        .waters_added();
    for (fraction, expected) in [(0.49, 0), (0.5, 1), (1.49, 1), (1.5, 2)] {
        let concentration = fraction * 55.4 / count as f64;
        let mut m = initial.clone();
        let report = solvation::solvate(
            &mut m,
            &options().with_ionic_strength(Quantity::new(concentration, MOLAR)),
        )
        .unwrap();
        assert_eq!(report.positive_ions_added(), expected);
        assert_eq!(report.negative_ions_added(), expected);
    }
    let composed = MOLE.try_div(METER.try_powi(3).unwrap()).unwrap();
    let mut a = initial.clone();
    let mut b = initial;
    let a_report = solvation::solvate(
        &mut a,
        &options().with_ionic_strength(Quantity::new(150.0, composed)),
    )
    .unwrap();
    let b_report = solvation::solvate(
        &mut b,
        &options().with_ionic_strength(Quantity::new(0.15, MOLAR)),
    )
    .unwrap();
    assert_eq!(a_report, b_report);
    assert_eq!(a.positions(), b.positions());
}

#[test]
fn copies_of_one_seed_water_never_sit_one_distance_apart() {
    // In a 3.9 nm cube, a seed water and its copy one 3 nm tile over meet
    // across the cell boundary 0.9 nm apart, a common nonbonded cutoff, and
    // every pair of a tile recurs in the next, so hundreds of pairs shared
    // one distance. Now at most a chance two do.
    let mut m = structure("O");
    solvation::add_periodic_box(
        &mut m,
        &PeriodicBoxOptions::Dimensions(Quantity::new(Vector3::new(3.9, 3.9, 3.9), NANOMETER)),
    )
    .unwrap();
    solvation::solvate(&mut m, &options()).unwrap();
    let oxygens = m
        .topology()
        .atoms()
        .filter(|atom| atom.element().symbol() == "O")
        .map(|atom| m.position(atom.id()).unwrap().into_value())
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
