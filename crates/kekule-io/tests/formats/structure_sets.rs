//! Readers that interpret structure sets: what each format states of the
//! geometries, and the sets they build.

use kekule_core::diagnostics::{
    DiagnosticKind, SourceLocation, UnrepresentablePolicy, WriteOmission,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::properties::{PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::structure::{Geometry, Positions, Structure, StructureSet, Velocities};
use kekule_core::topology::{AtomIndex, AtomSelection};
use kekule_core::units::{Length, Time};
use kekule_io::mmcif::{self, MmcifWriteOptions};
use kekule_io::molfile::{MolfileRead, MolfileVersion};
use kekule_io::pdb::{self, PdbWriteOptions};
use kekule_io::sdf::{self, SdfDataField, SdfRead, SdfWriteOptions};
use kekule_io::xyz;

const WATERS: &str = "3
first
O 0.0 0.0 0.0
H 0.957 0.0 0.0
H -0.24 0.927 0.0
3
second
O 0.0 0.0 0.1
H 0.957 0.0 0.1
H -0.24 0.927 0.1
";

/// Frame `frame` of [`WATERS`], read as a structure.
fn xyz_water(frame: usize) -> xyz::XyzRead {
    xyz::read(
        WATERS,
        &xyz::XyzReadOptions {
            frame: xyz::XyzFrameSelection::Index(frame),
            ..Default::default()
        },
    )
    .unwrap()
}

/// The two frames of [`WATERS`] as geometries of the first frame's topology.
fn xyz_waters() -> StructureSet {
    let mut set = StructureSet::new(xyz_water(0).structure.shared_topology());
    for frame in 0..2 {
        let (_, geometry) = xyz_water(frame).structure.into_parts();
        set.push(geometry).unwrap();
    }
    set
}

/// Two waters as a two-model PDB entry.
fn pdb_waters() -> String {
    let set = xyz_waters();
    pdb::write(
        &set,
        PdbWriteOptions {
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            ..PdbWriteOptions::default()
        },
    )
    .unwrap()
    .0
}

#[test]
fn pdb_and_mmcif_structure_sets_are_their_models() {
    let text = pdb_waters();
    let model = |z: &str| {
        [
            ("1", "O1", "0.000", "0.000", "O"),
            ("2", "H2", "0.957", "0.000", "H"),
            ("3", "H3", "-0.240", "0.927", "H"),
        ]
        .map(|(serial, name, x, y, element)| {
            format!(
                "HETATM{serial:>5}  {name:<3} UNL A   1    {x:>8}{y:>8}{z:>8}                       \
                 {element}"
            )
        })
        .join("\n")
    };
    assert_eq!(
        text,
        format!(
            "MODEL        1\n{}\nENDMDL\nMODEL        2\n{}\nENDMDL\nEND\n",
            model("0.000"),
            model("0.100")
        )
    );
    let document = pdb::parse_str(&text, Default::default()).unwrap();
    let set = document
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(set.reports().len(), 2);
    assert_eq!(set.structure_set().len(), 2);
    assert!(set
        .structure_set()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    assert_waters(set.structure_set());
    // The interpretation writes back the same entry, losing nothing.
    let (written, report) = pdb::write(&set, PdbWriteOptions::default()).unwrap();
    assert_eq!(written, text);
    assert!(report.is_empty());

    let text = mmcif::write([&set], MmcifWriteOptions::default())
        .unwrap()
        .0;
    assert_eq!(text.matches("data_").count(), 1, "{text}");
    let rows = text
        .lines()
        .filter(|line| line.starts_with("HETATM"))
        .map(|line| {
            let fields = line.split_whitespace().collect::<Vec<_>>();
            // The atom name, coordinates, and model number.
            [fields[3], fields[10], fields[11], fields[12], fields[20]].join(" ")
        })
        .collect::<Vec<_>>();
    assert_eq!(
        rows,
        [
            "O1 0.000 0.000 0.000 1",
            "H2 0.957 0.000 0.000 1",
            "H3 -0.240 0.927 0.000 1",
            "O1 0.000 0.000 0.100 2",
            "H2 0.957 0.000 0.100 2",
            "H3 -0.240 0.927 0.100 2",
        ]
    );
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let set = document
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(set.reports().len(), 2);
    assert!(set
        .structure_set()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    assert_waters(set.structure_set());
    let block = &document.blocks()[0];
    let from_block = block.interpret_structure_set(Default::default()).unwrap();
    assert_eq!(from_block.reports(), set.reports());
    assert_eq!(from_block.topology(), set.structure_set().topology());
    for (left, right) in from_block.structure_set().iter().zip(set.structure_set()) {
        assert_eq!(left.payload(), right.payload());
    }
}

/// Asserts that `set` holds the two waters of [`WATERS`]: one water topology
/// and the second geometry 0.1 A above the first.
fn assert_waters(set: &StructureSet) {
    assert_eq!(set.len(), 2);
    let elements = set
        .topology()
        .atoms()
        .map(|(_, atom)| atom.element().symbol())
        .collect::<Vec<_>>();
    assert_eq!(elements, ["O", "H", "H"]);
    assert_eq!(set.topology().bond_count(), 2);
    let expected = [[0.0, 0.0, 0.0], [0.957, 0.0, 0.0], [-0.24, 0.927, 0.0]];
    for (geometry, z) in set.iter().zip([0.0, 0.1]) {
        for (index, [x, y, _]) in expected.into_iter().enumerate() {
            let point = geometry
                .positions()
                .get(index)
                .unwrap()
                .scaled(Length::from_nm(1.0).as_angstrom());
            for (actual, expected) in [point.x, point.y, point.z].into_iter().zip([x, y, z]) {
                assert!((actual - expected).abs() <= 1e-9, "{actual} != {expected}");
            }
        }
    }
}

fn interpret_records(text: &str) -> Vec<SdfRead> {
    sdf::records(text.as_bytes(), &Default::default())
        .collect::<Result<Vec<_>, _>>()
        .unwrap()
}

/// A record of `structure` with an empty header and `data_fields`, as a
/// host builds one.
fn sdf_record(structure: Structure, data_fields: Vec<SdfDataField>) -> SdfRead {
    SdfRead {
        record: 1,
        location: SourceLocation::at_line(1),
        molfile: MolfileRead {
            structure,
            version: MolfileVersion::V2000,
            title: String::new(),
            program: String::new(),
            comment: String::new(),
            chiral_flag: false,
            data_fields: Vec::new(),
            atom_lines: Vec::new(),
            bond_lines: Vec::new(),
            created_stereo_elements: Vec::new(),
            omitted: Vec::new(),
            issues: Vec::new(),
        },
        data_fields,
    }
}

/// Two methane conformers at 0 and 1 A along x.
fn methanes() -> StructureSet {
    let topology = kekule_chem::smiles::read("C", &Default::default())
        .unwrap()
        .topology;
    let structures = [0.0, 1.0].map(|x| {
        Structure::new(
            topology.clone(),
            Positions::from_angstrom([kekule_core::math::Point3::new(x, 0.0, 0.0)]).unwrap(),
        )
        .unwrap()
    });
    StructureSet::from_structures(structures).unwrap()
}

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// A three-geometry set of one methane carbon, geometry `i` with the own
/// properties `step` 4 i and `angle` 30 i - 60 degrees.
fn methane_series() -> StructureSet {
    let topology = kekule_chem::smiles::read("C", &Default::default())
        .unwrap()
        .topology;
    let geometries = (0..3_i32).map(|index| {
        let mut geometry = Geometry::new(Positions::zeros(1));
        geometry
            .properties_mut()
            .owner_mut()
            .insert(key("step"), PropertyValue::Int(i64::from(index) * 4))
            .unwrap();
        geometry
            .properties_mut()
            .owner_mut()
            .insert(
                key("angle"),
                PropertyValue::Real {
                    value: f64::from(index) * 30.0 - 60.0,
                    unit: PropertyUnit::Degree,
                },
            )
            .unwrap();
        geometry
    });
    StructureSet::from_geometries(topology, geometries).unwrap()
}

/// The data fields of each record, as name and value.
fn record_fields(records: &[SdfRead]) -> Vec<Vec<(String, String)>> {
    records
        .iter()
        .map(|record| {
            record
                .data_fields
                .iter()
                .map(|field| (field.name().to_owned(), field.value().to_owned()))
                .collect()
        })
        .collect()
}

#[test]
fn sdf_structure_sets_carry_the_properties_of_their_geometries() {
    // A set of geometries without properties reads back as a set of the same
    // positions without properties.
    let set = methanes();
    let text = sdf::write(&set, SdfWriteOptions::default()).unwrap().0;
    assert!(!text.contains("kekule."), "{text}");
    let records = interpret_records(&text);
    assert!(records.iter().all(|record| record.data_fields.is_empty()));
    let read = sdf::structure_set(&records).unwrap();
    assert_eq!(read.len(), 2);
    for (left, right) in read.iter().zip(&set) {
        assert_eq!(left.positions(), right.positions());
        assert!(left.properties().owner().is_empty());
    }

    // Each geometry's own properties are its record's data fields, in key
    // order, a real's unit beside it, and they read back as the geometry's
    // own properties.
    let series = methane_series();
    let text = sdf::write(&series, SdfWriteOptions::default()).unwrap().0;
    let records = interpret_records(&text);
    let expected = [("-60.0", "0"), ("-30.0", "4"), ("0.0", "8")]
        .map(|(angle, step)| {
            [("angle", angle), ("angle.unit", "deg"), ("step", step)]
                .map(|(name, value)| (name.to_owned(), value.to_owned()))
                .to_vec()
        })
        .to_vec();
    assert_eq!(record_fields(&records), expected);
    let set = sdf::structure_set(&records).unwrap();
    assert_eq!(set.len(), 3);
    for (left, right) in set.iter().zip(series.iter()) {
        assert_eq!(left.payload(), right.payload());
        assert_eq!(left.properties().owner(), right.properties().owner());
    }
    // The set writes back the same records.
    assert_eq!(
        sdf::write(&set, SdfWriteOptions::default()).unwrap().0,
        text
    );

    // A record without a field its neighbours have gives its geometry no
    // such property.
    let mut records = records;
    let bare = interpret_records(
        &sdf::write(
            [sdf::SdfRecordSource::structure(
                &methanes().get(0).unwrap().to_structure(),
            )],
            SdfWriteOptions::default(),
        )
        .unwrap()
        .0,
    );
    records.push(bare[0].clone());
    let set = sdf::structure_set(&records).unwrap();
    assert_eq!(set.len(), 4);
    for (left, right) in set.iter().zip(series.iter()) {
        assert_eq!(left.properties().owner(), right.properties().owner());
    }
    assert!(set.get(3).unwrap().properties().owner().is_empty());
}

#[test]
fn sdf_records_of_different_topologies_do_not_form_a_structure_set() {
    let water = Structure::new(
        kekule_chem::smiles::read("O", &Default::default())
            .unwrap()
            .topology,
        Positions::from_angstrom([Point3::new(0.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    let records = [methane_record(0.0, &[]), sdf_record(water, Vec::new())];
    let error = sdf::structure_set(&records).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.to_string(),
        "Cannot interpret the SDF input in record 2. The records do not form a structure set."
    );
    assert!(std::error::Error::source(&error).is_some());
}

/// One methane record at `x` with `fields`.
fn methane_record(x: f64, fields: &[(&str, &str)]) -> SdfRead {
    let topology = kekule_chem::smiles::read("C", &Default::default())
        .unwrap()
        .topology;
    let structure = Structure::new(
        topology,
        Positions::from_angstrom([Point3::new(x, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    let fields = fields
        .iter()
        .map(|(name, value)| SdfDataField::new(*name, *value))
        .collect();
    sdf_record(structure, fields)
}

/// The set an SDF text of `set` reads back as.
fn sdf_round_trip(set: &StructureSet, options: SdfWriteOptions) -> StructureSet {
    sdf::structure_set(&interpret_records(&sdf::write(set, options).unwrap().0)).unwrap()
}

#[test]
fn sdf_structure_sets_state_only_what_the_records_state() {
    // Records without data fields give geometries without times, steps, or
    // properties.
    let bare = [methane_record(0.0, &[]), methane_record(1.0, &[])];
    let set = sdf::structure_set(&bare).unwrap();
    assert_eq!(set.len(), 2);
    let plain = |set: &StructureSet| {
        set.iter().all(|geometry| {
            geometry.time().is_none()
                && geometry.step().is_none()
                && geometry.properties().owner().is_empty()
        })
    };
    assert!(plain(&set));
    let close = |(left, right): (f64, f64), expected: (f64, f64)| {
        (left - expected.0).abs() <= 1e-12 && (right - expected.1).abs() <= 1e-12
    };
    let x = |set: &StructureSet, geometry: usize| {
        set.get(geometry)
            .unwrap()
            .positions()
            .get(0)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x
    };
    assert!(close((x(&set, 0), x(&set, 1)), (0.0, 1.0)));
    let read = sdf_round_trip(&set, SdfWriteOptions::default());
    assert_eq!(read.len(), 2);
    assert!(plain(&read));
    assert!(close((x(&read, 0), x(&read, 1)), (0.0, 1.0)));

    // Fields named for states and representatives are ordinary data: they
    // become the geometries' own properties, typed as every record's value
    // reads, and give no time or step.
    let text = |value: &str| PropertyValue::String(value.to_owned());
    let old = [
        (
            [
                methane_record(
                    0.0,
                    &[("kekule.state", "0"), ("kekule.representative", "true")],
                ),
                methane_record(1.0, &[("kekule.state", "0")]),
            ],
            [
                vec![
                    ("kekule.representative", PropertyValue::Bool(true)),
                    ("kekule.state", PropertyValue::Int(0)),
                ],
                vec![("kekule.state", PropertyValue::Int(0))],
            ],
        ),
        (
            [
                methane_record(0.0, &[("kekule.temperature.K", "300")]),
                methane_record(1.0, &[("kekule.temperature.K", "310")]),
            ],
            [
                vec![("kekule.temperature.K", PropertyValue::Int(300))],
                vec![("kekule.temperature.K", PropertyValue::Int(310))],
            ],
        ),
        (
            [
                methane_record(0.0, &[("kekule.weight", "2")]),
                methane_record(
                    1.0,
                    &[("kekule.weight", "heavy"), ("kekule.member", "true")],
                ),
            ],
            [
                vec![("kekule.weight", text("2"))],
                vec![
                    ("kekule.member", PropertyValue::Bool(true)),
                    ("kekule.weight", text("heavy")),
                ],
            ],
        ),
    ];
    for (records, expected) in &old {
        let set = sdf::structure_set(records).unwrap();
        assert!(set
            .iter()
            .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
        assert!(close((x(&set, 0), x(&set, 1)), (0.0, 1.0)));
        for (geometry, expected) in set.iter().zip(expected) {
            let properties = geometry
                .properties()
                .owner()
                .iter()
                .map(|(key, value)| (key.as_str(), value.clone()))
                .collect::<Vec<_>>();
            assert_eq!(properties, *expected);
        }
        assert!(records.iter().all(|record| record
            .data_fields
            .iter()
            .all(|field| field.name().starts_with("kekule."))));
    }
}

/// A two-geometry methane set whose geometries have the own real `angle`
/// -1.5 and 0.25 in `unit`.
fn angle_set(unit: PropertyUnit) -> StructureSet {
    let topology = kekule_chem::smiles::read("C", &Default::default())
        .unwrap()
        .topology;
    let geometries = [(0.0, -1.5), (1.0, 0.25)].map(|(x, value)| {
        let mut geometry =
            Geometry::new(Positions::from_angstrom([Point3::new(x, 0.0, 0.0)]).unwrap());
        geometry
            .properties_mut()
            .owner_mut()
            .insert(key("angle"), PropertyValue::Real { value, unit })
            .unwrap();
        geometry
    });
    StructureSet::from_geometries(topology, geometries).unwrap()
}

#[test]
fn sdf_property_units_are_the_unit_constants() {
    for &unit in PropertyUnit::ALL {
        let set = angle_set(unit);
        let read = sdf_round_trip(&set, SdfWriteOptions::default());
        assert_eq!(read.len(), 2, "{unit}");
        for (left, right) in read.iter().zip(&set) {
            assert_eq!(
                left.properties().owner(),
                right.properties().owner(),
                "{unit}"
            );
            let Some(PropertyValue::Real {
                unit: read_unit, ..
            }) = left.properties().owner().get(&key("angle"))
            else {
                panic!("{unit} gives a real property");
            };
            assert_eq!(read_unit.to_string(), unit.to_string());
        }
    }
}

#[test]
fn sdf_unit_fields_that_differ_between_records_name_no_unit() {
    let records = [
        methane_record(0.0, &[("angle", "1"), ("angle.unit", "A")]),
        methane_record(1.0, &[("angle", "2"), ("angle.unit", "nm")]),
    ];
    let set = sdf::structure_set(&records).unwrap();
    for (geometry, (angle, unit)) in set.iter().zip([(1, "A"), (2, "nm")]) {
        let owner = geometry.properties().owner();
        assert_eq!(owner.len(), 2);
        assert_eq!(owner.get(&key("angle")), Some(&PropertyValue::Int(angle)));
        assert_eq!(
            owner.get(&key("angle.unit")),
            Some(&PropertyValue::String(unit.to_owned()))
        );
    }
}

#[test]
fn xyz_frames_carry_no_times_or_steps() {
    let frames = (0..2).map(xyz_water).collect::<Vec<_>>();
    assert_eq!(
        frames
            .iter()
            .map(|read| (read.frame, read.comment.as_str()))
            .collect::<Vec<_>>(),
        [(0, "first"), (1, "second")]
    );
    assert!(frames.iter().all(|read| {
        let geometry = read.structure.as_structure_view();
        geometry.time().is_none() && geometry.step().is_none()
    }));
    assert_waters(&xyz_waters());
}

/// Four frames of one water, each with a cell, velocities, a time, and a
/// step.
fn water_frames() -> StructureSet {
    let structure = kekule_io::xyz::read(
        "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n",
        &Default::default(),
    )
    .unwrap()
    .structure;
    let cell = PeriodicCell::orthorhombic(
        (Vector3::new(20.0, 21.0, 22.0)) * Length::from_angstrom(1.0).as_nm(),
        [true; 3],
    )
    .unwrap();
    let mut frames = StructureSet::new(structure.shared_topology());
    for index in 0..4_u32 {
        let shift = f64::from(index) * 0.25;
        let points = structure
            .positions()
            .values()
            .iter()
            .map(|point| Point3::new(point.x + shift, point.y, point.z - shift))
            .collect::<Vec<_>>();
        let mut geometry = Geometry::new(Positions::from_nm(points).unwrap()).with_cell(cell);
        geometry
            .set_velocities(Some(
                Velocities::new([Vector3::new(1.0, 2.0, 3.0); 3]).unwrap(),
            ))
            .unwrap();
        geometry
            .set_time(Some(Time::from_ps(f64::from(index))))
            .unwrap();
        geometry.set_step(Some(u64::from(index) * 10));
        frames.push(geometry).unwrap();
    }
    frames
}

/// The frames `[3, 1, 3]` as a set without times, steps, or velocities.
fn ensemble_of_frames(frames: &StructureSet, atoms: Option<&AtomSelection>) -> StructureSet {
    let mut ensemble = frames.select([3, 1, 3]).unwrap();
    ensemble.clear_velocities_and_forces();
    for index in 0..ensemble.len() {
        let mut geometry = ensemble.get_mut(index).unwrap();
        geometry.set_time(None).unwrap();
        geometry.set_step(None);
    }
    if let Some(atoms) = atoms {
        ensemble = ensemble.subset(atoms).unwrap();
    }
    ensemble
}

/// A selection of trajectory frames writes one model per sampled frame, its
/// positions shifted as the frame's.
#[test]
fn ensembles_of_trajectory_frames_write_one_model_per_sampled_frame() {
    let frames = water_frames();
    let atoms = AtomSelection::from_atoms(
        frames.shared_topology(),
        [AtomIndex::new(0), AtomIndex::new(1)],
    )
    .unwrap();
    let omit = UnrepresentablePolicy::Omit;
    let hydrogens = |atoms| WriteOmission::ImplicitHydrogens { atoms };
    let cases = [
        (ensemble_of_frames(&frames, None), 3, vec![hydrogens(3)]),
        (
            ensemble_of_frames(&frames, Some(&atoms)),
            2,
            vec![hydrogens(2)],
        ),
    ];
    // Frame i is the water shifted by 0.25 i nm along x and back along z:
    // frames 3, 1, and 3 in angstroms, as the writers round them.
    let water = [("O1", 0.0, 0.0), ("H2", 0.957, 0.0), ("H3", -0.24, 0.927)];
    let shifts = [7.5, 2.5, 7.5];
    for (ensemble, atoms, omissions) in cases {
        assert_eq!(ensemble.len(), 3);
        assert!(ensemble
            .iter()
            .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
        let pdb_options = PdbWriteOptions {
            implicit_hydrogens: omit,
            ..PdbWriteOptions::default()
        };
        let mmcif_options = MmcifWriteOptions {
            implicit_hydrogens: omit,
            ..MmcifWriteOptions::default()
        };
        let (text, report) = pdb::write(&ensemble, pdb_options).unwrap();
        assert_eq!(report.omissions, omissions);
        assert!(text.starts_with(
            "CRYST1   20.000   21.000   22.000  90.00  90.00  90.00 P 1           1\n"
        ));
        assert_eq!(text.matches("MODEL ").count(), 3, "{text}");
        let expected = shifts
            .iter()
            .flat_map(|shift| {
                water[..atoms]
                    .iter()
                    .enumerate()
                    .map(move |(serial, (name, x, y))| {
                        format!(
                            "HETATM{:>5}  {name:<3} UNL A   1    {:>8.3}{:>8.3}{:>8.3}",
                            serial + 1,
                            x + shift,
                            y,
                            -shift
                        )
                    })
            })
            .collect::<Vec<_>>();
        let atom_rows = text
            .lines()
            .filter(|line| line.starts_with("HETATM"))
            .map(|line| line[..54].to_owned())
            .collect::<Vec<_>>();
        assert_eq!(atom_rows, expected);
        let (text, report) = mmcif::write([&ensemble], mmcif_options).unwrap();
        assert_eq!(report.omissions, omissions);
        let rows = text
            .lines()
            .filter(|line| line.starts_with("HETATM"))
            .map(|line| {
                let fields = line.split_whitespace().collect::<Vec<_>>();
                [fields[3], fields[10], fields[11], fields[12], fields[20]].join(" ")
            })
            .collect::<Vec<_>>();
        let expected = shifts
            .iter()
            .enumerate()
            .flat_map(|(model, shift)| {
                water[..atoms].iter().map(move |(name, x, y)| {
                    format!("{name} {:.3} {y:.3} {:.3} {}", x + shift, -shift, model + 1)
                })
            })
            .collect::<Vec<_>>();
        assert_eq!(rows, expected);
    }
}
