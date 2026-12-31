use kekule_chem::perception::{Perceived, Perception};
use kekule_core::diagnostics::Countable;
use kekule_core::diagnostics::LengthMismatch;
use std::sync::Arc;
use std::{io, io::Write};

use kekule_chem::smiles::{self, SmilesWriteMode, SmilesWriteOptions};
use kekule_core::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, FormatStage, GeometryField,
    UnrepresentablePolicy, WriteOmission,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::properties::PropertyUnit;
use kekule_core::structure::{
    Forces, Geometry, Positions, Structure, StructureSet, StructureView, Velocities,
};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};
use kekule_core::units::{Length, Time};
use kekule_io::mmcif::{self, MmcifEntityClassifications, MmcifWriteErrorKind, MmcifWriteOptions};
use kekule_io::molfile::{self, MolfileWriteOptions, MolfileWriteVersion};
use kekule_io::pdb::{self, PdbWriteOptions};
use kekule_io::provenance::EntityKind;
use kekule_io::sdf::{self, SdfDataField, SdfRead, SdfWriteOptions};

fn molecule(source: &str) -> Topology {
    let topology = smiles::read(source, &Default::default())
        .expect("SMILES interprets")
        .topology;
    assert_eq!(topology.molecule_count(), 1);
    topology
}

/// One topology of `parts` in order, as a host joins molecules.
fn joined<'a>(parts: impl IntoIterator<Item = &'a Topology>) -> Topology {
    let mut editor = TopologyEditor::new();
    for part in parts {
        editor.append(part).unwrap();
    }
    editor.finish().unwrap().0
}

fn structure(source: &str, points: &[[f64; 3]]) -> Structure {
    let topology = smiles::read(source, &Default::default())
        .expect("topology interprets")
        .topology;
    let positions = Positions::from_angstrom(
        points
            .iter()
            .map(|point| Point3::new(point[0], point[1], point[2]))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    Structure::new(topology, positions).unwrap()
}

fn classifications(structure: &Structure) -> MmcifEntityClassifications {
    let mut classifications = MmcifEntityClassifications::new();
    for molecule in structure.topology().molecules() {
        classifications
            .insert(molecule.index(), EntityKind::NonPolymer)
            .unwrap();
    }
    classifications
}

struct BoundedChunkWriter {
    bytes: Vec<u8>,
    maximum_chunk: usize,
}

impl Write for BoundedChunkWriter {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        if buffer.len() > self.maximum_chunk {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "writer received a buffered document-sized chunk",
            ));
        }
        self.bytes.extend_from_slice(buffer);
        Ok(buffer.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn smiles_writes_molecules_and_repeated_topology_instances_in_authoritative_order() {
    let water = molecule("O");
    let sodium = molecule("[Na+]");
    let topology = joined([&water, &water, &sodium]);
    assert_eq!(topology.unique_molecules().len(), 2);

    assert_eq!(
        smiles::write(&water, SmilesWriteOptions::ordinary())
            .map(|(text, _)| text)
            .unwrap(),
        "O"
    );
    assert_eq!(
        smiles::write(&topology, SmilesWriteOptions::ordinary())
            .map(|(text, _)| text)
            .unwrap(),
        "O.O.[Na+]"
    );

    let chiral = molecule("F[C@H](Cl)Br");
    assert_eq!(
        smiles::write(
            &chiral,
            SmilesWriteOptions {
                mode: SmilesWriteMode::Isomeric,
            }
        )
        .map(|(text, _)| text)
        .unwrap(),
        smiles::write(&chiral, smiles::SmilesWriteOptions::isomeric())
            .map(|(text, _)| text)
            .unwrap()
    );
    assert_eq!(
        smiles::write(
            &molecule("OCC"),
            SmilesWriteOptions {
                mode: SmilesWriteMode::Canonical,
            }
        )
        .map(|(text, _)| text)
        .unwrap(),
        "CCO"
    );
}

#[test]
fn smiles_write_to_emits_each_record_as_one_line() {
    let mut output = Vec::new();
    for source in ["OCC", "[Na+].[Cl-]"] {
        let report = smiles::write_to(
            &mut output,
            &smiles::read(source, &Default::default()).unwrap().topology,
            SmilesWriteOptions::canonical(),
        )
        .unwrap();
        assert!(report.is_empty());
    }
    assert_eq!(String::from_utf8(output).unwrap(), "CCO\n[Cl-].[Na+]\n");
}

#[test]
fn molfile_rejects_asserted_stereo_its_coordinates_contradict() {
    // These coordinates are F[C@H](Cl)Br; a 3D reader takes the configuration
    // from them, so writing the opposite assertion would invert it.
    let points = [
        [0.6, 0.6, 0.6],
        [0.0, 0.0, 0.0],
        [0.6, -0.6, -0.6],
        [-0.6, 0.6, -0.6],
    ];
    for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
        molfile::write(
            &structure("F[C@H](Cl)Br", &points),
            MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap();
        let error = molfile::write(
            &structure("F[C@@H](Cl)Br", &points),
            MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap_err();
        assert_eq!(
            (error.kind(), error.message()),
            (
                DiagnosticKind::Unsupported,
                "The specified tetrahedral stereo at atom 1 contradicts the written coordinates."
            ),
            "{version:?}"
        );
    }
}

#[test]
fn molfile_3d_wedges_read_right_as_a_drawing() {
    // An editor that opens a 3D file as a drawing drops z and keeps the
    // marks, so each written wedge must give the coordinates' configuration
    // in the xy projection too. Alanine: CA, N, C, CB, O, O.
    let alanine = |mirror: bool| {
        let m = if mirror { -1.0 } else { 1.0 };
        let scaled = |s: f64, [x, y, z]: [f64; 3]| [m * s * x, s * y, s * z];
        let n = scaled(0.849, [1.0, 1.0, 1.0]);
        let c = scaled(0.878, [1.0, -1.0, -1.0]);
        let cb = scaled(0.883, [-1.0, 1.0, -1.0]);
        [
            ("C", [0.0, 0.0, 0.0]),
            ("N", n),
            ("C", c),
            ("C", cb),
            ("O", [c[0] + m, c[1] - 0.6, c[2]]),
            ("O", [c[0], c[1] - 0.6, c[2] - 1.0]),
        ]
    };
    let rotated = |[x, y, z]: [f64; 3], ax: f64, ay: f64| {
        let (y, z) = (y * ax.cos() - z * ax.sin(), y * ax.sin() + z * ax.cos());
        [x * ay.cos() + z * ay.sin(), y, -x * ay.sin() + z * ay.cos()]
    };
    let canonical = |topology: &Topology| {
        smiles::write(topology, SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .unwrap()
    };
    let read = |text: &str| {
        molfile::read(text, &Default::default())
            .unwrap_or_else(|error| panic!("{error}\n{text}"))
            .structure
    };
    for mirror in [false, true] {
        for (ax, ay) in [(0.0, 0.0), (0.4, 0.7), (2.0, 0.3), (-1.0, 2.5), (1.3, -0.9)] {
            let mut text =
                "alanine\n  kekule            3D\n\n  6  5  0  0  0  0            999 V2000\n"
                    .to_owned();
            for (symbol, point) in alanine(mirror) {
                let [x, y, z] = rotated(point, ax, ay);
                text.push_str(&format!(
                    "{x:>10.4}{y:>10.4}{z:>10.4} {symbol:<3} 0  0  0  0  0  0\n"
                ));
            }
            for (from, to, order) in [(1, 2, 1), (1, 3, 1), (1, 4, 1), (3, 5, 2), (3, 6, 1)] {
                text.push_str(&format!("{from:>3}{to:>3}{order:>3}  0\n"));
            }
            text.push_str("M  END\n");
            let source = read(&text);
            let expected = canonical(source.topology());
            assert!(expected.contains('@'), "{expected}");
            for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
                let written = molfile::write(
                    &source,
                    MolfileWriteOptions {
                        version,
                        ..MolfileWriteOptions::default()
                    },
                )
                .unwrap()
                .0;
                let drawing = flattened(&written);
                assert_eq!(
                    canonical(read(&drawing).topology()),
                    expected,
                    "{version:?}, mirror {mirror}, rotation ({ax}, {ay})\n{drawing}"
                );
            }
        }
    }
}

/// A written Molfile with every z set to zero.
fn flattened(text: &str) -> String {
    let mut lines = text.lines().map(str::to_owned).collect::<Vec<_>>();
    if lines[3].trim_end().ends_with("V2000") {
        let atoms: usize = lines[3][..3].trim().parse().unwrap();
        for line in &mut lines[4..4 + atoms] {
            line.replace_range(20..30, &format!("{:>10.4}", 0.0));
        }
    } else {
        let start = lines
            .iter()
            .position(|line| line == "M  V30 BEGIN ATOM")
            .unwrap();
        for line in &mut lines[start + 1..] {
            if line == "M  V30 END ATOM" {
                break;
            }
            let mut fields = line.split(' ').map(str::to_owned).collect::<Vec<_>>();
            // "M", "", "V30", index, symbol, x, y, z, ...
            let z = fields
                .iter()
                .enumerate()
                .filter(|(_, field)| !field.is_empty())
                .nth(6)
                .unwrap()
                .0;
            fields[z] = "0".to_owned();
            *line = fields.join(" ");
        }
    }
    lines.join("\n") + "\n"
}

#[test]
fn molfile_v3000_continues_records_past_80_columns() {
    // CTfile lines hold at most 80 characters; a longer V3000 record ends
    // each line but its last with `-` and breaks after a space, because
    // readers trim leading whitespace from continuation lines.
    let charged = structure(
        "[13CH3-]",
        &[[-1.2345678901234567, -2.345678901234568, -3.456789012345679]],
    );
    let text = molfile::write(
        &charged,
        MolfileWriteOptions {
            version: MolfileWriteVersion::V3000,
            ..MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    let stored = charged
        .positions()
        .get(0)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom());
    let atom_block = text
        .lines()
        .skip_while(|line| *line != "M  V30 BEGIN ATOM")
        .skip(1)
        .take_while(|line| *line != "M  V30 END ATOM")
        .collect::<Vec<_>>();
    // `CHG=-1` would end the first line at column 81, so it starts the second.
    let first = format!("M  V30 1 C {} {} {} 0 -", stored.x, stored.y, stored.z);
    assert_eq!(first.len(), 74);
    assert_eq!(
        atom_block,
        [first.as_str(), "M  V30 CHG=-1 MASS=13 VAL=3"],
        "{text}"
    );
    let reread = molfile::read(&text, &Default::default()).unwrap();
    let (_, atom) = reread.structure.topology().atoms().next().unwrap();
    assert_eq!(atom.formal_charge(), -1);
    assert_eq!(atom.isotope().map(|mass| mass.get()), Some(13));
    // Positions convert units when read, so the written numbers do as well.
    let written = structure("[13CH3-]", &[[stored.x, stored.y, stored.z]]);
    assert_eq!(
        reread.structure.positions().get(0),
        written.positions().get(0)
    );
}

#[test]
fn molfile_chiral_flag_states_whether_stereo_is_absolute() {
    // An unset flag makes BIOVIA-convention readers, and RDKit's
    // TranslateChiralFlagToStereoGroups, treat ungrouped centers as one
    // racemic AND group; Kekule reads ungrouped stereo as absolute.
    let layout = [
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, -0.5, 0.0],
        [-1.0, -0.5, 0.0],
    ];
    for (source, version, chiral) in [
        ("CC(N)O", MolfileWriteVersion::V2000, false),
        ("C[C@H](N)O", MolfileWriteVersion::V2000, true),
        ("C[C@H](N)O", MolfileWriteVersion::V3000, true),
        ("C[C@H](N)O |a:1|", MolfileWriteVersion::V3000, true),
        ("C[C@H](N)O |&1:1|", MolfileWriteVersion::V3000, false),
        ("C[C@H](N)O |o1:1|", MolfileWriteVersion::V3000, false),
    ] {
        let text = molfile::write(
            &structure(source, &layout),
            MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        let read = molfile::read(&text, &Default::default()).unwrap();
        assert_eq!(read.chiral_flag, chiral, "{source} {version:?}\n{text}");
    }
}

#[test]
fn automatic_molfile_version_writes_what_explicit_v3000_writes_when_v2000_cannot() {
    let layout = [
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, -0.5, 0.0],
        [-1.0, -0.5, 0.0],
    ];
    let enhanced = structure("C[C@H](N)O |&1:1|", &layout);
    let sodium = molecule("[Na+]");
    let large = Structure::new(
        joined(std::iter::repeat_n(&sodium, 1_000)),
        Positions::zeros(1_000),
    )
    .unwrap();
    for structure in [&enhanced, &large] {
        let explicit = molfile::write(
            structure,
            MolfileWriteOptions {
                version: MolfileWriteVersion::V3000,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        assert_eq!(
            molfile::write(structure, MolfileWriteOptions::default())
                .unwrap()
                .0,
            explicit
        );
    }
}

#[test]
fn molfile_structure_flattens_disconnected_topology_and_preserves_coordinates() {
    let structure = structure(
        "CO.O",
        &[[1.25, 2.5, 3.75], [2.0, 2.5, 3.75], [-4.0, 0.5, 8.0]],
    );
    let text = molfile::write(&structure, MolfileWriteOptions::default())
        .unwrap()
        .0;
    assert!(text.contains("V2000"));

    let round_trip_structure = molfile::read(&text, &Default::default()).unwrap().structure;
    assert_eq!(round_trip_structure.topology().molecule_count(), 2);
    for (index, expected) in [
        Point3::new(1.25, 2.5, 3.75),
        Point3::new(2.0, 2.5, 3.75),
        Point3::new(-4.0, 0.5, 8.0),
    ]
    .into_iter()
    .enumerate()
    {
        let actual = round_trip_structure
            .positions()
            .get(index)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
        assert!((actual.x - expected.x).abs() <= 1e-4);
        assert!((actual.y - expected.y).abs() <= 1e-4);
        assert!((actual.z - expected.z).abs() <= 1e-4);
    }
}

#[test]
fn molfile_version_policy_promotes_counts_and_explicit_v2000_fails() {
    let sodium = molecule("[Na+]");
    let topology = joined(std::iter::repeat_n(&sodium, 1_000));
    let structure = Structure::new(topology, Positions::zeros(1_000)).unwrap();

    let error = molfile::write(
        &structure,
        MolfileWriteOptions {
            version: MolfileWriteVersion::V2000,
            ..MolfileWriteOptions::default()
        },
    )
    .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);

    let promoted = molfile::write(&structure, MolfileWriteOptions::default())
        .unwrap()
        .0;
    assert!(promoted.contains("V3000"));
    assert!(promoted.contains("M  V30 COUNTS 1000 0 0 0 0"));
    assert_eq!(
        molfile::read(&promoted, &Default::default())
            .unwrap()
            .structure
            .topology()
            .molecule_count(),
        1_000
    );
}

const DRAWING_HEADER: &str = "  kekule            2D";
const CONFORMATION_HEADER: &str = "  kekule            3D";

#[test]
fn molfile_header_dimension_code_states_the_emitted_coordinate_kind() {
    // CTfile header line 2 is `IIPPPPPPPPMMDDYYHHmmdd...`: blank initials,
    // the program name in columns 3-10, a blank timestamp, and the
    // dimensional code in columns 21-22. Readers such as RDKit take any
    // nonzero z as 3D, so the code is 2D exactly when every emitted z is zero.
    use molfile::MolfileSource;
    use MolfileWriteVersion::{V2000, V3000};
    let conformer = structure("CO", &[[0.0, 0.0, 0.0], [1.2, 0.3, -0.4]]);
    let drawing = structure("CO", &[[0.0, 0.0, 0.0], [1.2, 0.3, 0.0]]);
    // An unmarked flat record keeps its plane, so its z is emitted as given.
    let raised_plane = structure("CO", &[[0.0, 0.0, 1.5], [1.2, 0.3, 1.5]]);
    // Both z values print as 0.0000 in V2000 but stay distinct in V3000.
    let sub_precision_relief = structure("CO", &[[0.0, 0.0, 0.0], [1.2, 0.0, 0.00004]]);
    let coordinate_free = molecule("CO");
    for (source, version, expected) in [
        (MolfileSource::from(&conformer), V2000, CONFORMATION_HEADER),
        ((&conformer).into(), V3000, CONFORMATION_HEADER),
        ((&drawing).into(), V2000, DRAWING_HEADER),
        ((&drawing).into(), V3000, DRAWING_HEADER),
        ((&raised_plane).into(), V2000, CONFORMATION_HEADER),
        ((&raised_plane).into(), V3000, CONFORMATION_HEADER),
        ((&sub_precision_relief).into(), V2000, DRAWING_HEADER),
        ((&sub_precision_relief).into(), V3000, CONFORMATION_HEADER),
        ((&coordinate_free).into(), V2000, DRAWING_HEADER),
        ((&coordinate_free).into(), V3000, DRAWING_HEADER),
    ] {
        let text = molfile::write(
            source,
            MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        assert_eq!(text.lines().nth(1), Some(expected), "{version:?}\n{text}");
        assert_eq!(text.lines().nth(2), Some(""));
    }

    let text = sdf::write(
        [
            sdf::SdfRecordSource {
                title: "conformer",
                ..sdf::SdfRecordSource::structure(&conformer)
            },
            sdf::SdfRecordSource {
                title: "drawing",
                ..sdf::SdfRecordSource::structure(&drawing)
            },
        ],
        SdfWriteOptions::default(),
    )
    .unwrap()
    .0;
    let headers = text
        .split("$$$$\n")
        .filter(|record| !record.is_empty())
        .map(|record| record.lines().take(2).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    assert_eq!(
        headers,
        [
            ["conformer", CONFORMATION_HEADER],
            ["drawing", DRAWING_HEADER]
        ]
    );
}

#[test]
fn molfile_writes_a_marked_flat_drawing_on_the_z_zero_plane() {
    // RDKit reads any nonzero z as 3D and then ignores bond marks, so a raised
    // drawing whose wedge carries stereo is emitted on z = 0 with XY intact.
    let layout = [
        [0.0, 1.0, 1.5],
        [0.0, 0.0, 1.5],
        [1.0, -0.5, 1.5],
        [-1.0, -0.5, 1.5],
    ];
    let raised_drawing = structure("C[C@H](N)O", &layout);
    let canonical = |topology: &Topology| {
        smiles::write(topology, SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .unwrap()
    };
    assert_eq!(canonical(raised_drawing.topology()), "C[C@H](N)O");
    for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
        let text = molfile::write(
            &raised_drawing,
            MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        assert_eq!(
            text.lines().nth(1),
            Some(DRAWING_HEADER),
            "{version:?}\n{text}"
        );
        let read = molfile::read(&text, &Default::default()).unwrap();
        // The bond mark is the fourth V2000 column and `CFG` in V3000.
        let marked = match version {
            MolfileWriteVersion::V2000 => text
                .lines()
                .skip(4 + layout.len())
                .take(3)
                .filter(|bond| bond[9..12].trim() != "0")
                .count(),
            _ => text
                .lines()
                .skip_while(|line| *line != "M  V30 BEGIN BOND")
                .take_while(|line| *line != "M  V30 END BOND")
                .filter(|bond| bond.contains(" CFG="))
                .count(),
        };
        assert_eq!(marked, 1, "{version:?}\n{text}");
        let written = read.structure;
        let z = (0..written.atom_count())
            .map(|atom| {
                let position = written.positions().get(atom).unwrap();
                position.scaled(Length::from_nm(1.0).as_angstrom()).z
            })
            .collect::<Vec<_>>();
        assert_eq!(z, [0.0; 4], "{version:?}\n{text}");
        assert_eq!(
            canonical(written.topology()),
            "C[C@H](N)O",
            "{version:?}\n{text}"
        );
    }
}

fn interpret_records(text: &str) -> Vec<SdfRead> {
    sdf::records(text.as_bytes(), &Default::default())
        .collect::<Result<Vec<_>, _>>()
        .unwrap()
}

#[test]
fn sdf_writes_independent_structures_and_set_geometries_in_order() {
    let first = structure("C", &[[1.0, 0.0, 0.0]]);
    let second = structure("O", &[[2.0, 0.0, 0.0]]);
    let text = sdf::write(&[first.clone(), second.clone()], SdfWriteOptions::default())
        .unwrap()
        .0;
    let interpreted = interpret_records(&text);
    assert_eq!(interpreted.len(), 2);
    assert_eq!(
        interpreted[0]
            .molfile
            .structure
            .topology()
            .atoms()
            .next()
            .unwrap()
            .1
            .element()
            .symbol(),
        "C"
    );
    assert_eq!(
        interpreted[1]
            .molfile
            .structure
            .topology()
            .atoms()
            .next()
            .unwrap()
            .1
            .element()
            .symbol(),
        "O"
    );

    let shared = first.shared_topology();
    let later = Structure::new(
        shared,
        Positions::from_angstrom([Point3::new(9.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    let set = StructureSet::from_structures([first, later]).unwrap();
    let set_text = sdf::write(&set, SdfWriteOptions::default()).unwrap().0;
    let records = interpret_records(&set_text);
    assert_eq!(records.len(), 2);
    // An unordered set's geometries carry no data fields.
    assert_eq!(data_fields(&records), [Vec::new(), Vec::new()]);
    assert!(records.iter().all(|record| record.molfile.title.is_empty()));
    assert!(
        (records[0]
            .molfile
            .structure
            .positions()
            .get(0)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x
            - 1.0)
            .abs()
            <= 1e-9
    );
    assert!(
        (records[1]
            .molfile
            .structure
            .positions()
            .get(0)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x
            - 9.0)
            .abs()
            <= 1e-9
    );
}

/// Two methane conformers at 1 and 9 Å along x.
fn conformer_set() -> StructureSet {
    let first = structure("C", &[[1.0, 0.0, 0.0]]);
    let later = Structure::new(
        first.shared_topology(),
        Positions::from_angstrom([Point3::new(9.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    StructureSet::from_structures([first, later]).unwrap()
}

fn data_fields(records: &[SdfRead]) -> Vec<Vec<(String, String)>> {
    records
        .iter()
        .map(|record| {
            record
                .data_fields
                .iter()
                .map(|field| (field.name().to_owned(), field.value().to_owned()))
                .collect::<Vec<_>>()
        })
        .collect()
}

#[test]
fn sdf_writes_a_set_without_properties_without_fields() {
    // The geometries of a set without own properties write no field.
    let set = conformer_set();
    let (text, report) = sdf::write(&set, SdfWriteOptions::default()).unwrap();
    assert!(report.is_empty());
    assert!(!text.contains("kekule."), "{text}");
    let records = interpret_records(&text);
    assert_eq!(data_fields(&records), [Vec::new(), Vec::new()]);
    // So does each geometry alone, and a Molfile of it loses nothing.
    let (single, report) = sdf::write(
        [sdf::SdfRecordSource::view(set.get(1).unwrap())],
        SdfWriteOptions::default(),
    )
    .unwrap();
    assert!(report.is_empty());
    assert!(!single.contains("kekule."), "{single}");
    let (_, report) = molfile::write(
        molfile::MolfileSource::structure(&set.get(1).unwrap()),
        MolfileWriteOptions::default(),
    )
    .unwrap();
    assert!(report.is_empty());
}

#[test]
fn sdf_reads_the_old_distribution_fields_as_ordinary_data() {
    use kekule_core::properties::PropertyColumn;
    // Records an earlier writer gave a distribution, a member marker, and a
    // malformed weight.
    let old = [
        ("kekule.weight", "heavy"),
        ("kekule.state", "1"),
        ("kekule.representative", "true"),
        ("kekule.energy.kJ_per_mol", "-2.5"),
        ("kekule.temperature.K", "300"),
    ];
    let outside = [("kekule.member", "false"), ("kekule.weight", "-3")];
    let fields = |pairs: &[(&str, &str)]| {
        pairs
            .iter()
            .map(|(name, value)| SdfDataField::new(*name, *value))
            .collect::<Vec<_>>()
    };
    let set = conformer_set();
    let first = fields(&old);
    let second = fields(&outside);
    let records = [
        sdf::SdfRecordSource {
            data_fields: &first,
            ..sdf::SdfRecordSource::view(set.get(0).unwrap())
        },
        sdf::SdfRecordSource {
            data_fields: &second,
            ..sdf::SdfRecordSource::view(set.get(1).unwrap())
        },
    ];
    // The writer reserves none of the names: they are a caller's fields.
    let (text, report) = sdf::write(records, SdfWriteOptions::default()).unwrap();
    assert!(report.is_empty());
    let records = interpret_records(&text);
    let owned = |pairs: &[(&str, &str)]| {
        pairs
            .iter()
            .map(|(name, value)| ((*name).to_owned(), (*value).to_owned()))
            .collect::<Vec<_>>()
    };
    assert_eq!(data_fields(&records), [owned(&old), owned(&outside)]);
    // The records form a structure set of both geometries, which has no
    // distribution to state; the fields become the geometries' ordinary own
    // properties, a field of another type in each record a text one.
    let read = sdf::structure_set(&records).unwrap();
    assert_eq!(read.len(), 2);
    assert!(read
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    for (left, right) in read.iter().zip(set.iter()) {
        assert_eq!(left.positions(), right.positions());
    }
    let column = |name: &str| column_of(&read, name);
    assert_eq!(read.get(0).unwrap().properties().owner().len(), old.len());
    assert_eq!(
        read.get(1).unwrap().properties().owner().len(),
        outside.len()
    );
    assert_eq!(
        column("kekule.weight"),
        Some(PropertyColumn::String(vec![
            Some("heavy".to_owned()),
            Some("-3".to_owned())
        ]))
    );
    assert_eq!(
        column("kekule.state"),
        Some(PropertyColumn::Int(vec![Some(1), None]))
    );
    assert_eq!(
        column("kekule.representative"),
        Some(PropertyColumn::Bool(vec![Some(true), None]))
    );
    assert_eq!(
        column("kekule.member"),
        Some(PropertyColumn::Bool(vec![None, Some(false)]))
    );
    assert_eq!(
        column("kekule.energy.kJ_per_mol"),
        Some(PropertyColumn::Real {
            unit: PropertyUnit::Dimensionless,
            values: vec![Some(-2.5), None]
        })
    );
    // Writing the set again writes the properties as the fields.
    let rewritten = sdf::write(&read, SdfWriteOptions::default()).unwrap().0;
    assert_eq!(data_fields(&interpret_records(&rewritten)), {
        let mut sorted = [owned(&old), owned(&outside)];
        for record in &mut sorted {
            record.sort();
        }
        sorted
    });
    let reread = sdf::structure_set(&interpret_records(&rewritten)).unwrap();
    assert_eq!(owners(&reread), owners(&read));
}

/// [`conformer_set`] whose two geometries have the own values of `column`'s
/// two cells under `name`, a missing cell giving no value.
fn with_column(name: &str, column: kekule_core::properties::PropertyColumn) -> StructureSet {
    let mut set = conformer_set();
    insert_column(&mut set, name, &column);
    set
}

/// Gives each geometry of `set` its cell of `column` as its own value `name`.
fn insert_column(
    set: &mut StructureSet,
    name: &str,
    column: &kekule_core::properties::PropertyColumn,
) {
    let key = kekule_core::properties::PropertyKey::new(name).unwrap();
    for index in 0..set.len() {
        if let Some(value) = column.value(index).unwrap() {
            set.get_mut(index)
                .unwrap()
                .properties_mut()
                .owner_mut()
                .insert(key.clone(), value)
                .unwrap();
        }
    }
}

/// The own values `name` of the geometries of `set`, as a column.
fn column_of(set: &StructureSet, name: &str) -> Option<kekule_core::properties::PropertyColumn> {
    set.column(&kekule_core::properties::PropertyKey::new(name).unwrap())
}

/// The own properties of each geometry of `set`.
fn owners(set: &StructureSet) -> Vec<kekule_core::properties::OwnerProperties> {
    set.iter()
        .map(|geometry| geometry.properties().owner().clone())
        .collect()
}

#[test]
fn sdf_unit_fields_need_room_in_a_property_key() {
    use kekule_core::properties::{PropertyColumn, MAX_PROPERTY_KEY_LEN};
    let energies = || PropertyColumn::Real {
        unit: PropertyUnit::KilojoulePerMole,
        values: vec![Some(1.5), Some(-2.0)],
    };
    // A key leaving just room for `.unit` round-trips with its unit.
    let fits = "e".repeat(MAX_PROPERTY_KEY_LEN - ".unit".len());
    let set = with_column(&fits, energies());
    let (text, report) = sdf::write(&set, SdfWriteOptions::default()).unwrap();
    assert!(report.is_empty());
    let read = sdf::structure_set(&interpret_records(&text)).unwrap();
    assert_eq!(column_of(&read, &fits), Some(energies()));

    // A longer one has no unit field the reader would take back.
    let long = format!("{fits}e");
    let set = with_column(&long, energies());
    let error = sdf::write(&set, SdfWriteOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::UnrepresentableState(
            GeometryField::Properties
        ))
    );
    let omit = MolfileWriteOptions {
        properties: UnrepresentablePolicy::Omit,
        ..MolfileWriteOptions::default()
    };
    let (text, report) = sdf::write(&set, SdfWriteOptions::from(omit)).unwrap();
    assert!(!text.contains(&long), "{text}");
    assert_eq!(
        report.omissions,
        [WriteOmission::GeometryState {
            field: GeometryField::Properties,
            geometries: 2
        }]
    );

    // Another writer's unit field under a name too long for a key still
    // names the unit.
    let fields = [
        SdfDataField::new(&long, "1.5"),
        SdfDataField::new(
            format!("{long}.unit"),
            PropertyUnit::KilojoulePerMole.to_string(),
        ),
    ];
    let bare = conformer_set();
    let records = [sdf::SdfRecordSource {
        data_fields: &fields,
        ..sdf::SdfRecordSource::view(bare.get(0).unwrap())
    }];
    let text = sdf::write(records, SdfWriteOptions::default()).unwrap().0;
    let read = sdf::structure_set(&interpret_records(&text)).unwrap();
    assert_eq!(read.get(0).unwrap().properties().owner().len(), 1);
    assert_eq!(
        column_of(&read, &long),
        Some(PropertyColumn::Real {
            unit: PropertyUnit::KilojoulePerMole,
            values: vec![Some(1.5)]
        })
    );
}

#[test]
fn sdf_energies_travel_in_the_energy_field_with_their_unit() {
    use kekule_core::properties::PropertyColumn;
    let energies = |unit| PropertyColumn::Real {
        unit,
        values: vec![Some(-12.5), Some(-11.0)],
    };
    for unit in [
        PropertyUnit::KilojoulePerMole,
        PropertyUnit::KilocaloriePerMole,
    ] {
        let set = with_column(sdf::ENERGY_FIELD, energies(unit));
        let (text, report) = sdf::write(&set, SdfWriteOptions::default()).unwrap();
        assert!(report.is_empty());
        assert!(text.contains(">  <kekule.energy>\n"), "{text}");
        assert!(
            text.contains(&format!(">  <kekule.energy.unit>\n{unit}\n")),
            "{text}"
        );
        let read = sdf::structure_set(&interpret_records(&text)).unwrap();
        assert_eq!(column_of(&read, sdf::ENERGY_FIELD), Some(energies(unit)));
    }
}

#[test]
fn sdf_carries_no_types_so_text_that_reads_as_a_number_comes_back_as_one() {
    use kekule_core::properties::PropertyColumn;
    let text = |values: [&str; 2]| {
        PropertyColumn::String(values.map(|value| Some(value.to_owned())).to_vec())
    };
    let mut set = with_column("count", text(["1", "2"]));
    for (name, column) in [
        ("flag", text(["true", "false"])),
        ("label", text(["1", "a"])),
    ] {
        insert_column(&mut set, name, &column);
    }
    let written = sdf::write(&set, SdfWriteOptions::default()).unwrap().0;
    let read = sdf::structure_set(&interpret_records(&written)).unwrap();
    assert_eq!(
        column_of(&read, "count"),
        Some(PropertyColumn::Int(vec![Some(1), Some(2)]))
    );
    assert_eq!(
        column_of(&read, "flag"),
        Some(PropertyColumn::Bool(vec![Some(true), Some(false)]))
    );
    // Text that does not read as one type in every record stays text.
    assert_eq!(column_of(&read, "label"), Some(text(["1", "a"])));
}

#[test]
fn sdf_missing_tokens_in_a_field_of_numbers_are_missing_cells() {
    use kekule_core::properties::PropertyColumn;
    let set = conformer_set();
    let rows = [
        [
            ("score", "-7.5"),
            ("rank", "1"),
            ("pose", "NaN"),
            ("mixed", "1"),
            ("label", "N/A"),
        ],
        [
            ("score", "N/A"),
            ("rank", ""),
            ("pose", "na"),
            ("mixed", "nan"),
            ("label", "a"),
        ],
        [
            ("score", "-6.25"),
            ("rank", "3"),
            ("pose", "n/a"),
            ("mixed", "2.5"),
            ("label", "b"),
        ],
    ];
    let fields = rows.map(|row| row.map(|(name, value)| SdfDataField::new(name, value)));
    let records = fields
        .iter()
        .enumerate()
        .map(|(index, fields)| sdf::SdfRecordSource {
            data_fields: fields,
            ..sdf::SdfRecordSource::view(set.get(index % 2).unwrap())
        });
    let text = sdf::write(records, SdfWriteOptions::default()).unwrap().0;
    let read = sdf::structure_set(&interpret_records(&text)).unwrap();
    let reals = |values: Vec<Option<f64>>| PropertyColumn::Real {
        unit: PropertyUnit::Dimensionless,
        values,
    };
    // One N/A among reals.
    assert_eq!(
        column_of(&read, "score"),
        Some(reals(vec![Some(-7.5), None, Some(-6.25)]))
    );
    // An empty value among integers.
    assert_eq!(
        column_of(&read, "rank"),
        Some(PropertyColumn::Int(vec![Some(1), None, Some(3)]))
    );
    // Integers and reals read as reals.
    assert_eq!(
        column_of(&read, "mixed"),
        Some(reals(vec![Some(1.0), None, Some(2.5)]))
    );
    // A field of only missing values gives no value.
    assert_eq!(column_of(&read, "pose"), None);
    // Text keeps the token.
    assert_eq!(
        column_of(&read, "label"),
        Some(PropertyColumn::String(
            ["N/A", "a", "b"]
                .map(|value| Some(value.to_owned()))
                .to_vec()
        ))
    );

    // A missing value writes no field, and the field stays numeric.
    let written = sdf::write(&read, SdfWriteOptions::default()).unwrap().0;
    let records = interpret_records(&written);
    assert!(records[1]
        .data_fields
        .iter()
        .all(|field| field.name() != "score"));
    let reread = sdf::structure_set(&records).unwrap();
    assert_eq!(owners(&reread), owners(&read));
}

#[test]
fn sdf_refuses_a_property_named_like_the_unit_field_of_a_real_property() {
    use kekule_core::properties::{PropertyColumn, PropertyKey};
    let mut set = with_column(
        "x",
        PropertyColumn::Real {
            unit: PropertyUnit::Dimensionless,
            values: vec![Some(1.0), Some(2.0)],
        },
    );
    insert_column(
        &mut set,
        "x.unit",
        &PropertyColumn::String(vec![Some("A".to_owned()), None]),
    );
    let omit = MolfileWriteOptions {
        properties: UnrepresentablePolicy::Omit,
        ..MolfileWriteOptions::default()
    };
    for options in [SdfWriteOptions::default(), SdfWriteOptions::from(omit)] {
        let error = sdf::write(&set, options).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
        assert_eq!(
            error.detail(),
            Some(&FormatErrorDetail::DataField {
                name: "x.unit".to_owned()
            })
        );
    }
    // Without the real value, the name is an ordinary one.
    for index in 0..set.len() {
        set.get_mut(index)
            .unwrap()
            .properties_mut()
            .owner_mut()
            .remove(&PropertyKey::new("x").unwrap())
            .unwrap();
    }
    let written = sdf::write(&set, SdfWriteOptions::default()).unwrap().0;
    let read = sdf::structure_set(&interpret_records(&written)).unwrap();
    assert_eq!(owners(&read), owners(&set));
}

#[test]
fn sdf_a_field_repeated_in_a_record_is_no_geometry_property() {
    use kekule_core::properties::PropertyColumn;
    let set = conformer_set();
    let first = [
        SdfDataField::new("score", "1"),
        SdfDataField::new("score", "2"),
        SdfDataField::new("rank", "3"),
    ];
    let second = [
        SdfDataField::new("score", "4"),
        SdfDataField::new("rank", "5"),
    ];
    let records = [
        sdf::SdfRecordSource {
            data_fields: &first,
            ..sdf::SdfRecordSource::view(set.get(0).unwrap())
        },
        sdf::SdfRecordSource {
            data_fields: &second,
            ..sdf::SdfRecordSource::view(set.get(1).unwrap())
        },
    ];
    let text = sdf::write(records, SdfWriteOptions::default()).unwrap().0;
    let records = interpret_records(&text);
    let read = sdf::structure_set(&records).unwrap();
    assert_eq!(column_of(&read, "score"), None);
    assert_eq!(
        column_of(&read, "rank"),
        Some(PropertyColumn::Int(vec![Some(3), Some(5)]))
    );
    // The records keep every field.
    assert_eq!(records[0].data_fields.len(), 3);
}

/// One-atom methane geometries with exactly one piece of geometry state each:
/// none, a time of 2 ps, MD step 7, velocities, forces.
struct StatefulFrames {
    topology: Arc<Topology>,
    geometries: Vec<Geometry>,
}

impl StatefulFrames {
    fn new() -> Self {
        let topology = structure("C", &[[0.0; 3]]).shared_topology();
        let mut geometries = vec![Geometry::new(Positions::zeros(1)); 5];
        geometries[1].set_time(Some(Time::from_ps(2.0))).unwrap();
        geometries[2].set_step(Some(7));
        let zero = || vec![Vector3::new(0.0, 0.0, 0.0)];
        let velocities = Velocities::new(zero()).unwrap();
        geometries[3].set_velocities(Some(velocities)).unwrap();
        let forces = Forces::new(zero()).unwrap();
        geometries[4].set_forces(Some(forces)).unwrap();
        Self {
            topology,
            geometries,
        }
    }

    /// The geometries viewed with their topology.
    fn views(&self) -> Vec<StructureView<'_>> {
        self.geometries
            .iter()
            .map(|geometry| StructureView::new(&self.topology, geometry).unwrap())
            .collect()
    }
}

/// The structure `view` borrows, without the time, MD step, velocities,
/// forces, and own properties that `to_structure` keeps: what a writer
/// gives once a geometry's state is omitted.
fn bare_structure(view: StructureView<'_>) -> Structure {
    let mut structure = view.to_structure();
    let mut geometry = structure.geometry_mut();
    geometry.set_time(None).unwrap();
    geometry.set_step(None);
    geometry.take_velocities();
    geometry.take_forces();
    geometry.properties_mut().owner_mut().clear();
    structure
}

/// Writes one structure view as a Molfile, an SDF record and an mmCIF
/// block, each with geometry state set to `policy`.
fn write_structure(
    view: StructureView<'_>,
    policy: UnrepresentablePolicy,
) -> [Result<String, FormatError>; 3] {
    [
        molfile::write(
            molfile::MolfileSource::structure(&view),
            MolfileWriteOptions {
                geometry_metadata: policy,
                ..MolfileWriteOptions::default()
            },
        )
        .map(|(text, _)| text),
        sdf::write(
            [sdf::SdfRecordSource::structure(&view)],
            SdfWriteOptions::from(MolfileWriteOptions {
                geometry_metadata: policy,
                ..MolfileWriteOptions::default()
            }),
        )
        .map(|(text, _)| text),
        mmcif::write(
            [mmcif::MmcifBlockSource::structure(&view)],
            MmcifWriteOptions {
                geometry_metadata: policy,
                ..MmcifWriteOptions::default()
            },
        )
        .map(|(text, _)| text),
    ]
}

#[test]
fn structure_writers_fail_on_geometry_state_unless_told_to_omit_it() {
    use GeometryField::{Forces as ForceField, Step, Time, Velocities as VelocityField};
    let frames = StatefulFrames::new();
    let frames = frames.views();
    // Expected detail per writer (Molfile, SDF, mmCIF).
    let rows: [(StructureView<'_>, [Option<GeometryField>; 3]); 5] = [
        (frames[0], [None; 3]),
        (frames[1], [Some(Time); 3]),
        (frames[2], [Some(Step); 3]),
        (frames[3], [Some(VelocityField); 3]),
        (frames[4], [Some(ForceField); 3]),
    ];
    let formats = [Format::Molfile, Format::Sdf, Format::Mmcif];
    for (row, (view, expected)) in rows.into_iter().enumerate() {
        let bare = bare_structure(view);
        let plain = write_structure(bare.as_structure_view(), UnrepresentablePolicy::Fail);
        let failed = write_structure(view, UnrepresentablePolicy::Fail);
        let omitted = write_structure(view, UnrepresentablePolicy::Omit);
        // A standalone structure keeps the geometry's state, and the writers
        // hold it to the same policy.
        let structure = view.to_structure();
        let standalone_failed =
            write_structure(structure.as_structure_view(), UnrepresentablePolicy::Fail);
        let standalone_omitted =
            write_structure(structure.as_structure_view(), UnrepresentablePolicy::Omit);
        for (writer, field) in expected.into_iter().enumerate() {
            let format = formats[writer];
            match field {
                Some(field) => {
                    let error = failed[writer].as_ref().unwrap_err();
                    assert_eq!(
                        (error.format(), error.kind(), error.detail()),
                        (
                            format,
                            DiagnosticKind::Unsupported,
                            Some(&FormatErrorDetail::UnrepresentableState(field)),
                        ),
                        "row {row}, {format}"
                    );
                    // Omitting the state writes exactly the bare structure.
                    assert_eq!(
                        omitted[writer].as_ref().unwrap(),
                        plain[writer].as_ref().unwrap(),
                        "row {row}, {format}"
                    );
                    let error = standalone_failed[writer].as_ref().unwrap_err();
                    assert_eq!(
                        (error.kind(), error.detail()),
                        (
                            DiagnosticKind::Unsupported,
                            Some(&FormatErrorDetail::UnrepresentableState(field)),
                        ),
                        "row {row}, {format}"
                    );
                    assert_eq!(
                        standalone_omitted[writer].as_ref().unwrap(),
                        plain[writer].as_ref().unwrap(),
                        "row {row}, {format}"
                    );
                }
                None => assert_eq!(
                    failed[writer].as_ref().unwrap(),
                    plain[writer].as_ref().unwrap(),
                    "row {row}, {format}"
                ),
            }
        }
    }
    let error = sdf::write(
        frames.iter().copied().map(sdf::SdfRecordSource::view),
        SdfWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the SDF output in record 2. The time of the structure has no SDF representation."
    );
    let error = molfile::write(
        molfile::MolfileSource::structure(&frames[2]),
        MolfileWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the Molfile output. The MD step of the structure has no Molfile representation."
    );
}

/// A three-step optimization history whose geometries have the own integer
/// `step` 0, 4, and 9, and a two-point distance scan whose geometries have
/// the own real `distance` 1.25 and 1.5 A, of one methane carbon.
fn methane_series() -> (StructureSet, StructureSet) {
    use kekule_core::properties::{PropertyKey, PropertyValue};
    let topology = structure("C", &[[0.0; 3]]).shared_topology();
    let geometries = |name: &str, values: Vec<PropertyValue>| {
        values
            .into_iter()
            .map(|value| {
                let mut geometry = Geometry::new(Positions::zeros(1));
                geometry
                    .properties_mut()
                    .owner_mut()
                    .insert(PropertyKey::new(name).unwrap(), value)
                    .unwrap();
                geometry
            })
            .collect::<Vec<_>>()
    };
    let steps = [0, 4, 9].map(PropertyValue::Int).to_vec();
    let history =
        StructureSet::from_geometries(Arc::clone(&topology), geometries("step", steps)).unwrap();
    let distances = [1.25, 1.5]
        .map(|value| PropertyValue::Real {
            value,
            unit: PropertyUnit::Angstrom,
        })
        .to_vec();
    let scan = StructureSet::from_geometries(topology, geometries("distance", distances)).unwrap();
    (history, scan)
}

#[test]
fn sdf_geometries_carry_their_own_properties_through_data_fields() {
    let (history, scan) = methane_series();
    let field = |name: &str, value: &str| (name.to_owned(), value.to_owned());
    // A methane carbon at the origin, then `fields`.
    let record = |fields: &[(&str, &str)]| {
        let fields = fields
            .iter()
            .map(|(name, value)| format!(">  <{name}>\n{value}\n\n"))
            .collect::<String>();
        format!(
            "\n  kekule            2D\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    \
             0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n{fields}$$$$\n"
        )
    };
    let text = sdf::write(&history, SdfWriteOptions::default()).unwrap().0;
    assert_eq!(
        text,
        ["0", "4", "9"]
            .map(|step| record(&[("step", step)]))
            .concat()
    );
    assert_eq!(
        data_fields(&interpret_records(&text)),
        [
            vec![field("step", "0")],
            vec![field("step", "4")],
            vec![field("step", "9")],
        ]
    );
    let text = sdf::write(&scan, SdfWriteOptions::default()).unwrap().0;
    assert_eq!(
        text,
        ["1.25", "1.5"]
            .map(|distance| record(&[("distance", distance), ("distance.unit", "A")]))
            .concat()
    );
    assert_eq!(
        data_fields(&interpret_records(&text)),
        [
            vec![field("distance", "1.25"), field("distance.unit", "A")],
            vec![field("distance", "1.5"), field("distance.unit", "A")],
        ]
    );

    // A caller's fields come first, such as a geometry's energy, but cannot
    // repeat a name of the geometry's properties.
    let energy = [SdfDataField::new("energy", "-3.5")];
    let geometry = sdf::SdfRecordSource {
        data_fields: &energy,
        ..sdf::SdfRecordSource::view(history.get(1).unwrap())
    };
    let text = sdf::write([geometry], SdfWriteOptions::default())
        .unwrap()
        .0;
    assert_eq!(text, record(&[("energy", "-3.5"), ("step", "4")]));
    assert_eq!(
        data_fields(&interpret_records(&text)),
        [vec![field("energy", "-3.5"), field("step", "4")]]
    );
    for (set, name) in [
        (&history, "step"),
        (&scan, "distance"),
        (&scan, "distance.unit"),
    ] {
        let fields = [SdfDataField::new(name, "1")];
        let geometry = sdf::SdfRecordSource {
            data_fields: &fields,
            ..sdf::SdfRecordSource::view(set.get(0).unwrap())
        };
        assert_eq!(
            described(sdf::write([geometry], SdfWriteOptions::default()).unwrap_err()),
            (
                DiagnosticKind::Inconsistent,
                Some(FormatErrorDetail::DataField {
                    name: name.to_owned()
                }),
                format!(
                    "The data field {name:?} of the geometry's properties is already in the record."
                ),
            )
        );
    }
}

/// One methane carbon in a 2 x 3 x 4 nm box periodic along `periodic`.
fn boxed_structure(periodic: [bool; 3]) -> Structure {
    let mut structure = structure("C", &[[1.0, 2.0, 3.0]]);
    structure.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(2.0, 3.0, 4.0), periodic).unwrap(),
    ));
    structure
}

#[test]
fn molfile_and_sdf_fail_on_a_periodic_cell_unless_told_to_omit_it() {
    let boxed = boxed_structure([true; 3]);
    let mut open = boxed.clone();
    open.geometry_mut().set_cell(None);
    let message = "The periodic cell of the structure has no Molfile representation.";
    for version in [
        MolfileWriteVersion::Auto,
        MolfileWriteVersion::V2000,
        MolfileWriteVersion::V3000,
    ] {
        let options = MolfileWriteOptions {
            version,
            ..MolfileWriteOptions::default()
        };
        let error = molfile::write(&boxed, options).unwrap_err();
        assert_eq!(
            (error.kind(), error.message()),
            (DiagnosticKind::Unsupported, message)
        );
        let omitted = MolfileWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            ..options
        };
        assert_eq!(
            molfile::write(&boxed, omitted).unwrap().0,
            molfile::write(&open, options).unwrap().0
        );
    }
    let error = sdf::write([&boxed], SdfWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the SDF output in record 1. \
         The periodic cell of the structure has no SDF representation."
    );
    let omitted = SdfWriteOptions::from(MolfileWriteOptions {
        cell: UnrepresentablePolicy::Omit,
        ..MolfileWriteOptions::default()
    });
    assert_eq!(
        sdf::write([&boxed], omitted).unwrap().0,
        sdf::write([&open], SdfWriteOptions::default()).unwrap().0
    );
}

#[test]
fn mmcif_writes_a_whole_periodic_cell_as_p1_and_reads_it_back() {
    let cell_of = |text: &str| {
        mmcif::parse_str(text, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap()
            .structure()
            .cell()
            .copied()
    };
    let boxed = boxed_structure([true; 3]);
    let text = mmcif::write([&boxed], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(text.starts_with(
        "data_model\n#\n_cell.length_a 20.000\n_cell.length_b 30.000\n_cell.length_c 40.000\n\
         _cell.angle_alpha 90.000\n_cell.angle_beta 90.000\n_cell.angle_gamma 90.000\n#\n\
         _symmetry.space_group_name_H-M 'P 1'\n#\n"
    ));
    let reread = cell_of(&text).unwrap();
    assert!(reread.is_orthorhombic());
    let lengths = |cell: PeriodicCell| {
        let [a, b, c] = cell.vectors();
        [a.x, b.y, c.z]
    };
    for (actual, expected) in lengths(reread).into_iter().zip([2.0, 3.0, 4.0]) {
        assert!((actual - expected).abs() < 1e-12);
    }

    let slab = boxed_structure([true, true, false]);
    assert_eq!(
        mmcif::write([&slab], MmcifWriteOptions::default())
            .map(|(text, _)| text)
            .unwrap_err()
            .to_string(),
        "Cannot write the mmCIF output. The cell is not periodic along all three axes."
    );
    let omit = MmcifWriteOptions {
        cell: UnrepresentablePolicy::Omit,
        ..MmcifWriteOptions::default()
    };
    assert_eq!(
        cell_of(
            &mmcif::write([&slab], omit.clone())
                .map(|(text, _)| text)
                .unwrap()
        ),
        None
    );

    let mut set = StructureSet::from_structures([boxed.clone(), boxed]).unwrap();
    let text = mmcif::write([&set], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    // One block states the shared cell once, before both models.
    assert_eq!(text.matches("data_").count(), 1, "{text}");
    assert_eq!(text.matches("_cell.length_a 20.000\n").count(), 1, "{text}");
    assert!(
        text.contains("_symmetry.space_group_name_H-M 'P 1'\n"),
        "{text}"
    );
    assert_eq!(
        text.lines()
            .filter(|line| line.starts_with("HETATM"))
            .collect::<Vec<_>>(),
        [
            "HETATM 1 C C1 . MOL M1 1 . . 1.000 2.000 3.000 . . 0 . MOL M1 C1 1",
            "HETATM 2 C C1 . MOL M1 1 . . 1.000 2.000 3.000 . . 0 . MOL M1 C1 2",
        ]
    );
    let members = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret_structure_set(Default::default())
        .unwrap()
        .structure_set()
        .iter()
        .map(|member| member.cell().is_some())
        .collect::<Vec<_>>();
    assert_eq!(members, [true, true]);
    set.get_mut(1).unwrap().set_cell(None);
    assert_eq!(
        mmcif::write([&set], MmcifWriteOptions::default())
            .map(|(text, _)| text)
            .unwrap_err()
            .to_string(),
        "Cannot write the mmCIF output. The geometries have different cells."
    );
    let pdb_options = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    assert_eq!(
        pdb::write(&set, pdb_options).unwrap_err().to_string(),
        "Cannot write the PDB output. The geometries have different cells."
    );
    let (text, report) = mmcif::write([&set], omit).unwrap();
    assert!(!text.contains("_cell."), "{text}");
    assert!(!text.contains("_symmetry."), "{text}");
    assert_eq!(report.omissions, [WriteOmission::Cell { structures: 1 }]);
    assert_eq!(
        text.lines()
            .filter(|line| line.starts_with("HETATM"))
            .collect::<Vec<_>>(),
        [
            "HETATM 1 C C1 . MOL M1 1 . . 1.000 2.000 3.000 . . 0 . MOL M1 C1 1",
            "HETATM 2 C C1 . MOL M1 1 . . 1.000 2.000 3.000 . . 0 . MOL M1 C1 2",
        ]
    );
}

#[test]
fn sdf_rejects_titles_and_data_fields_that_would_break_record_framing() {
    let methane = structure("C", &[[0.0, 0.0, 0.0]]);
    let title = |message: &str| {
        (
            DiagnosticKind::Unsupported,
            Some(FormatErrorDetail::Title),
            message.to_owned(),
        )
    };
    let field = |name: &str, message: &str| {
        (
            DiagnosticKind::Unsupported,
            Some(FormatErrorDetail::DataField {
                name: name.to_owned(),
            }),
            message.to_owned(),
        )
    };
    let name = |name: &str| {
        format!(
            "The data field name {name:?} is empty, padded, or holds angle brackets or line breaks."
        )
    };
    for (record_title, fields, expected) in [
        (
            "two\nlines",
            vec![],
            title("The title contains a line break."),
        ),
        (" $$$$ ", vec![], title("The title is \"$$$$\".")),
        (
            "",
            vec![SdfDataField::new("", "value")],
            field("", &name("")),
        ),
        (
            "",
            vec![SdfDataField::new(" ID", "value")],
            field(" ID", &name(" ID")),
        ),
        (
            "",
            vec![SdfDataField::new("A<B", "value")],
            field("A<B", &name("A<B")),
        ),
        (
            "",
            vec![SdfDataField::new("ID", "one\r\ntwo")],
            field(
                "ID",
                "The value of data field \"ID\" contains a carriage return.",
            ),
        ),
        (
            "",
            vec![SdfDataField::new("ID", "one\n\ntwo")],
            field(
                "ID",
                "The value of data field \"ID\" contains a blank line.",
            ),
        ),
        (
            "",
            vec![SdfDataField::new("ID", "one\n$$$$")],
            field(
                "ID",
                "The value of data field \"ID\" contains a \"$$$$\" line.",
            ),
        ),
    ] {
        let record = sdf::SdfRecordSource {
            title: record_title,
            data_fields: &fields,
            ..sdf::SdfRecordSource::structure(&methane)
        };
        let error = sdf::write([record], SdfWriteOptions::default()).unwrap_err();
        assert_eq!(error.record(), Some(1));
        assert_eq!(described(error), expected);
    }
}

#[test]
fn sdf_explicit_records_preserve_title_and_data_fields() {
    let structure = structure("CO.O", &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0]]);
    let fields = [SdfDataField::new("SOURCE", "round trip")];
    let record = sdf::SdfRecordSource {
        title: "named record",
        data_fields: &fields,
        ..sdf::SdfRecordSource::structure(&structure)
    };
    let text = sdf::write([record], SdfWriteOptions::default()).unwrap().0;
    let records = interpret_records(&text);
    assert_eq!(records[0].molfile.title, "named record");
    assert_eq!(records[0].data_fields[0].name(), "SOURCE");
    assert_eq!(records[0].data_fields[0].value(), "round trip");
    assert_eq!(records[0].molfile.structure.topology().molecule_count(), 2);
    // A read record writes back with its title and data fields.
    assert_eq!(
        sdf::write(&records, SdfWriteOptions::default()).unwrap().0,
        text
    );
}

#[test]
fn mmcif_blocks_take_their_own_names_and_read_back_under_them() {
    let first = structure("CO", &[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let second = structure("N", &[[3.0, 0.0, 0.0]]);
    let third = structure("O", &[[4.0, 0.0, 0.0]]);
    let source = |structure, name: Option<&'static str>| {
        let mut block = mmcif::MmcifBlockSource::structure(structure);
        block.block_name = name;
        block
    };

    // Named blocks keep their names; an unnamed block keeps its position's
    // number.
    let (text, report) = mmcif::write(
        [
            source(&first, Some("ligand")),
            source(&second, None),
            source(&third, Some("Water.1")),
        ],
        MmcifWriteOptions::default(),
    )
    .unwrap();
    assert!(report.is_empty());
    assert_eq!(source(&first, Some("ligand")).block_name, Some("ligand"));
    assert_eq!(source(&first, None).block_name, None);
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let names = document
        .blocks()
        .iter()
        .map(|block| block.name())
        .collect::<Vec<_>>();
    assert_eq!(names, ["ligand", "model_2", "Water.1"]);
    let atoms = document
        .blocks()
        .iter()
        .map(|block| {
            block
                .interpret(Default::default())
                .unwrap()
                .structure()
                .topology()
                .atom_count()
        })
        .collect::<Vec<_>>();
    assert_eq!(atoms, [2, 1, 1]);
    assert!(document.block("water.1").is_some());

    // A lone named block takes its name rather than the options'.
    let (lone, _) = mmcif::write(
        [source(&first, Some("ligand"))],
        MmcifWriteOptions::default(),
    )
    .unwrap();
    assert!(lone.starts_with(
        "data_ligand
"
    ));

    // Names must be valid block names.
    let mut invalid = mmcif::MmcifBlockSource::structure(&first);
    invalid.block_name = Some("two words");
    let invalid = mmcif::write([invalid], MmcifWriteOptions::default()).unwrap_err();
    assert_eq!(
        invalid.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
        Some(&MmcifWriteErrorKind::InvalidBlockName(
            "two words".to_owned()
        ))
    );

    // Names clash case-insensitively, including with generated names, and a
    // clash fails before anything is written.
    for (blocks, clash) in [
        (
            [
                source(&first, Some("Ligand")),
                source(&second, Some("LIGAND")),
            ],
            "LIGAND",
        ),
        (
            [source(&first, None), source(&second, Some("MODEL_1"))],
            "MODEL_1",
        ),
    ] {
        let mut sink = Vec::new();
        let error = mmcif::write_to(&mut sink, blocks, MmcifWriteOptions::default()).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
        assert_eq!(
            error.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
            Some(&MmcifWriteErrorKind::DuplicateBlockName(clash.to_owned()))
        );
        assert!(sink.is_empty());
    }
}

#[test]
fn mmcif_distinguishes_independent_structures_from_a_structure_set() {
    let first = structure("CO", &[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let unrelated = structure("N", &[[3.0, 0.0, 0.0]]);
    let independent = mmcif::write(
        [first.clone(), unrelated.clone()]
            .iter()
            .zip(&[classifications(&first), classifications(&unrelated)])
            .map(|(structure, classifications)| {
                let mut block = mmcif::MmcifBlockSource::structure(structure);
                block.entities = mmcif::MmcifEntities::Classifications(classifications);
                block
            }),
        MmcifWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .unwrap();
    let independent_document = mmcif::parse_str(&independent, Default::default()).unwrap();
    assert_eq!(independent_document.blocks().len(), 2);
    assert!(independent.starts_with("data_model_1\n"));
    assert!(independent.contains("data_model_2\n"));
    assert!(independent_document
        .interpret_structure_set(Default::default())
        .is_err());

    let shared = first.shared_topology();
    let second = Structure::new(
        Arc::clone(&shared),
        Positions::from_angstrom([Point3::new(10.0, 0.0, 0.0), Point3::new(20.0, 0.0, 0.0)])
            .unwrap(),
    )
    .unwrap();
    let set = StructureSet::from_structures([first.clone(), second]).unwrap();
    let first_classifications = classifications(&first);
    let mut block2 = mmcif::MmcifBlockSource::structure_set(&set);
    block2.entities = mmcif::MmcifEntities::Classifications(&first_classifications);
    let set_text = mmcif::write([block2], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    // One block: both geometries' atoms under their model numbers, and the
    // shared C-O bond once, in the component's table.
    assert_eq!(set_text.matches("data_").count(), 1, "{set_text}");
    assert_eq!(
        set_text
            .lines()
            .filter(|line| line.starts_with("HETATM"))
            .collect::<Vec<_>>(),
        [
            "HETATM 1 C C1 . MOL M1 1 . . 1.000 0.000 0.000 . . 0 . MOL M1 C1 1",
            "HETATM 2 O O2 . MOL M1 1 . . 2.000 0.000 0.000 . . 0 . MOL M1 O2 1",
            "HETATM 3 C C1 . MOL M1 1 . . 10.000 0.000 0.000 . . 0 . MOL M1 C1 2",
            "HETATM 4 O O2 . MOL M1 1 . . 20.000 0.000 0.000 . . 0 . MOL M1 O2 2",
        ]
    );
    assert_eq!(
        set_text
            .lines()
            .filter(|line| line.starts_with("MOL "))
            .collect::<Vec<_>>(),
        ["MOL non-polymer", "MOL C1 O2 sing ? N"]
    );
    assert!(!set_text.contains("_struct_conn."), "{set_text}");
    let set_document = mmcif::parse_str(&set_text, Default::default()).unwrap();
    assert_eq!(set_document.blocks().len(), 1);
    let parsed = set_document
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(parsed.reports().len(), 2);
    assert_eq!(parsed.structure_set().len(), 2);
    assert!(parsed
        .structure_set()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    let topology = parsed.structure_set().topology();
    assert_eq!(topology.molecule_count(), 1);
    assert_eq!(
        topology
            .atoms()
            .map(|(_, atom)| atom.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "O"]
    );
    assert!(
        (parsed
            .structure_set()
            .get(0)
            .unwrap()
            .positions()
            .get(0)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x
            - 1.0)
            .abs()
            <= 1e-9
    );
    assert!(
        (parsed
            .structure_set()
            .get(1)
            .unwrap()
            .positions()
            .get(0)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x
            - 10.0)
            .abs()
            <= 1e-9
    );

    let round_trip = mmcif::write([&parsed], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    assert_eq!(round_trip, set_text);
    let reparsed = (mmcif::parse_str(&round_trip, Default::default()).unwrap())
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(reparsed.structure_set().len(), 2);
}

#[test]
fn mmcif_structure_is_one_block_with_coordinate_model_one_and_automatic_classification() {
    let structure = structure("C", &[[4.0, 5.0, 6.0]]);
    let automatic = mmcif::write([&structure], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(automatic.contains("1 non-polymer"));
    let structure_classifications = classifications(&structure);
    let mut block = mmcif::MmcifBlockSource::structure(&structure);
    block.entities = mmcif::MmcifEntities::Classifications(&structure_classifications);
    let text = mmcif::write([block], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    assert_eq!(
        mmcif::parse_str(&text, Default::default())
            .unwrap()
            .blocks()
            .len(),
        1
    );
    assert!(text.lines().any(|line| line.ends_with(" 1")));
}

#[test]
fn mmcif_export_writes_dense_order_with_repeated_molecules_and_unassigned_atoms() {
    use kekule_core::molecule::{Atom, Element};

    let water = molecule("O");
    let oxygen = AtomIndex::new(0);
    let mut editor = TopologyEditor::new();
    let waters = (0..3)
        .map(|_| editor.append(&water).unwrap().atom(oxygen).unwrap())
        .collect::<Vec<_>>();
    let sodium = Atom::new(Element::from_symbol("Na").unwrap()).with_formal_charge(1);
    editor.add_atom(sodium).unwrap();
    let chain = editor.add_chain("W", Some("solvent".into())).unwrap();
    // Hierarchy order intentionally differs from topology atom order.
    for index in [2, 0, 1] {
        let residue = editor
            .add_residue(chain, "HOH", None, Some((index + 1).to_string()), None)
            .unwrap();
        editor
            .set_atom_residue(waters[index], Some(residue))
            .unwrap();
        editor
            .set_label_atom_name(waters[index], Some("O"))
            .unwrap();
    }
    let positions = Positions::from_angstrom(
        (0..4)
            .map(|i| Point3::new(i as f64 + 1.0, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let mut structure = Structure::new(editor.finish().unwrap().0, positions).unwrap();
    for (index, &atom) in waters.iter().enumerate() {
        assert_eq!(atom, AtomIndex::new(index as u32));
        structure
            .geometry_mut()
            .set_occupancy(atom, Some((index + 1) as f64 / 10.0))
            .unwrap();
    }
    let text = mmcif::write([&structure], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let rows = document.blocks()[0].loop_with_tag("_atom_site.id").unwrap();
    assert_eq!(rows.row_count(), 4);
    // Rows follow dense atom order, not hierarchy order, so coordinate files
    // written in this topology's order stay aligned with the block.
    for (row, index) in [0, 1, 2].into_iter().enumerate() {
        assert_eq!(
            rows.value(row, "_atom_site.label_atom_id").unwrap().text(),
            "O"
        );
        assert_eq!(
            rows.value(row, "_atom_site.auth_seq_id").unwrap().text(),
            (index + 1).to_string()
        );
        assert_eq!(
            rows.value(row, "_atom_site.Cartn_x")
                .unwrap()
                .text()
                .parse::<f64>()
                .unwrap(),
            index as f64 + 1.0
        );
        assert_eq!(
            rows.value(row, "_atom_site.occupancy")
                .unwrap()
                .text()
                .parse::<f64>()
                .unwrap(),
            (index + 1) as f64 / 10.0
        );
    }
    assert_eq!(
        rows.value(3, "_atom_site.type_symbol").unwrap().text(),
        "Na"
    );
    assert_eq!(
        rows.value(3, "_atom_site.Cartn_x")
            .unwrap()
            .text()
            .parse::<f64>()
            .unwrap(),
        4.0
    );
    let reread = document.interpret(Default::default()).unwrap();
    assert_eq!(
        reread
            .structure()
            .positions()
            .values()
            .iter()
            .map(|point| (point.x * 10.0).round())
            .collect::<Vec<_>>(),
        [1.0, 2.0, 3.0, 4.0]
    );
}

/// Chain A, a Gly-Gly polymer, and chain B, an ethylene glycol esterified
/// by the second glycine's carboxyl, both in author chain P.
const LINKED_DIPEPTIDE: &str = r#"data_dipeptide
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
covale1 covale A GLY 2 C B EDO . O1
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
ATOM 1 N N GLY A 1 1 0.000 0.000 0.000 1 P
ATOM 2 C CA GLY A 1 1 1.458 0.000 0.000 1 P
ATOM 3 C C GLY A 1 1 2.009 1.420 0.000 1 P
ATOM 4 O O GLY A 1 1 1.251 2.390 0.000 1 P
ATOM 5 N N GLY A 1 2 3.332 1.536 0.000 2 P
ATOM 6 C CA GLY A 1 2 3.988 2.839 0.000 2 P
ATOM 7 C C GLY A 1 2 5.504 2.693 0.000 2 P
ATOM 8 O O GLY A 1 2 6.030 1.580 0.000 2 P
HETATM 9 O O1 EDO B 2 . 6.275 3.789 0.000 101 P
HETATM 10 C C1 EDO B 2 . 7.725 3.789 0.000 101 P
HETATM 11 C C2 EDO B 2 . 8.485 5.105 0.000 101 P
HETATM 12 O O2 EDO B 2 . 9.915 5.105 0.000 101 P
"#;

#[test]
fn mmcif_writes_appended_copies_as_chains_of_their_own_that_keep_author_names() {
    let source = mmcif::parse_str(LINKED_DIPEPTIDE, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .structure()
        .clone();
    // Three bonds in each glycine and in the glycol, the peptide bond, and
    // the ester link.
    assert_eq!(source.topology().bond_count(), 11);
    // Three copies, 20 Å apart, as a host merges copies of one structure or
    // a crystal's symmetry mates: chains A and B, three times.
    let mut editor = source.topology().edit();
    let mut added = Vec::new();
    for copy in 1..3 {
        editor.append(source.topology()).unwrap();
        for atom in source.topology().atom_ids() {
            let point = source
                .position(atom)
                .unwrap()
                .scaled(Length::from_nm(1.0).as_angstrom());
            added.push(
                (point + Vector3::new(20.0 * copy as f64, 0.0, 0.0))
                    .scaled(Length::from_angstrom(1.0).as_nm()),
            );
        }
    }
    let (topology, map) = editor.finish().unwrap();
    let merged = source.edited(topology, &map, &added).unwrap();
    let labels = |structure: &Structure| {
        structure
            .topology()
            .chains()
            .map(|chain| {
                (
                    chain.label_id().to_owned(),
                    chain.author_id().map(str::to_owned),
                )
            })
            .collect::<Vec<_>>()
    };
    let author = Some("P".to_owned());
    assert_eq!(
        labels(&merged)
            .into_iter()
            .map(|(label, _)| label)
            .collect::<Vec<_>>(),
        ["A", "B", "A", "B", "A", "B"]
    );

    let text = mmcif::write([&merged], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let block = &document.blocks()[0];
    let asyms = block.loop_with_tag("_struct_asym.id").unwrap();
    assert_eq!(
        (0..asyms.row_count())
            .map(|row| asyms
                .value(row, "_struct_asym.id")
                .unwrap()
                .text()
                .to_owned())
            .collect::<Vec<_>>(),
        ["A", "B", "A-2", "B-2", "A-3", "B-3"]
    );
    // Each copy's ester link names its own copy's asyms.
    let connections = block.loop_with_tag("_struct_conn.id").unwrap();
    assert_eq!(
        (0..connections.row_count())
            .map(|row| {
                [
                    "_struct_conn.ptnr1_label_asym_id",
                    "_struct_conn.ptnr2_label_asym_id",
                ]
                .map(|tag| connections.value(row, tag).unwrap().text().to_owned())
            })
            .collect::<Vec<_>>(),
        [["A", "B"], ["A-2", "B-2"], ["A-3", "B-3"]]
    );

    // The reader makes the written asyms its chains' labels, under the
    // author chain names the copies share.
    let reread = document.interpret(Default::default()).unwrap();
    let reread = reread.structure();
    assert_eq!(
        labels(reread),
        ["A", "B", "A-2", "B-2", "A-3", "B-3"].map(|label| (label.to_owned(), author.clone()))
    );
    assert_eq!(reread.atom_count(), merged.atom_count());
    assert_eq!(
        reread.topology().bond_count(),
        merged.topology().bond_count()
    );
    assert_eq!(reread.topology().bond_count(), 33);
    for (written, read) in merged
        .positions()
        .values()
        .iter()
        .zip(reread.positions().values().iter())
    {
        assert!((*written - *read).norm() < 1e-3, "{written:?} {read:?}");
    }
}

#[test]
fn mmcif_export_still_rejects_a_partially_assigned_molecule() {
    let molecule = molecule("CO");
    let atoms = molecule.atom_ids().collect::<Vec<_>>();
    let mut editor = TopologyEditor::new();
    let map = editor.append(&molecule).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
    // Put only the second atom in hierarchy so testing the first atom alone
    // cannot incorrectly choose the hierarchy-free output path.
    editor
        .set_atom_residue(map.atom(atoms[1]).unwrap(), Some(residue))
        .unwrap();
    let draft_first = map.atom(atoms[0]).unwrap();
    let (topology, ids) = editor.finish().unwrap();
    let first = ids.atom(draft_first).unwrap();
    let structure = Structure::new(topology, Positions::zeros(2)).unwrap();
    assert_eq!(
        mmcif_issue(mmcif::write([&structure], MmcifWriteOptions::default()).map(|(text, _)| text)),
        Some(MmcifWriteErrorKind::MissingResidue(first))
    );
}

#[test]
fn mmcif_streaming_matches_string_output_for_structures_and_a_structure_set() {
    let first = structure("CO", &[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let unrelated = structure("N", &[[3.0, 0.0, 0.0]]);
    let structures = [first.clone(), unrelated.clone()];
    let structure_classifications = [classifications(&first), classifications(&unrelated)];
    let expected_structures = mmcif::write(
        structures
            .iter()
            .zip(&structure_classifications)
            .map(|(structure, classifications)| {
                let mut block = mmcif::MmcifBlockSource::structure(structure);
                block.entities = mmcif::MmcifEntities::Classifications(classifications);
                block
            }),
        MmcifWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .unwrap();
    let mut streamed_structures = BoundedChunkWriter {
        bytes: Vec::new(),
        maximum_chunk: 64,
    };
    mmcif::write_to(
        &mut streamed_structures,
        structures
            .iter()
            .zip(&structure_classifications)
            .map(|(structure, classifications)| {
                let mut block = mmcif::MmcifBlockSource::structure(structure);
                block.entities = mmcif::MmcifEntities::Classifications(classifications);
                block
            }),
        MmcifWriteOptions::default(),
    )
    .unwrap();
    assert_eq!(streamed_structures.bytes, expected_structures.as_bytes());
    assert_eq!(
        mmcif::parse_str(
            std::str::from_utf8(&streamed_structures.bytes).unwrap(),
            Default::default()
        )
        .unwrap()
        .blocks()
        .len(),
        2
    );

    let second = Structure::new(
        first.shared_topology(),
        Positions::from_angstrom([Point3::new(10.0, 0.0, 0.0), Point3::new(20.0, 0.0, 0.0)])
            .unwrap(),
    )
    .unwrap();
    let set = StructureSet::from_structures([first.clone(), second]).unwrap();
    let first_classifications = classifications(&first);
    let mut block = mmcif::MmcifBlockSource::structure_set(&set);
    block.entities = mmcif::MmcifEntities::Classifications(&first_classifications);
    let expected_set = mmcif::write([block], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap();
    assert_eq!(expected_set.matches("data_").count(), 1, "{expected_set}");
    let mut streamed_set = BoundedChunkWriter {
        bytes: Vec::new(),
        maximum_chunk: 64,
    };
    let first_classifications = classifications(&first);
    let mut block2 = mmcif::MmcifBlockSource::structure_set(&set);
    block2.entities = mmcif::MmcifEntities::Classifications(&first_classifications);
    mmcif::write_to(&mut streamed_set, [block2], MmcifWriteOptions::default()).unwrap();
    assert_eq!(streamed_set.bytes, expected_set.as_bytes());

    let document = mmcif::parse_str(
        std::str::from_utf8(&streamed_set.bytes).unwrap(),
        Default::default(),
    )
    .unwrap();
    assert_eq!(document.blocks().len(), 1);
    assert_eq!(
        document
            .interpret_structure_set(Default::default())
            .unwrap()
            .structure_set()
            .len(),
        2
    );
}

#[test]
fn mmcif_report_count_mismatch_is_context_neutral() {
    let first = structure("C", &[[1.0, 0.0, 0.0]]);
    let second = Structure::new(
        first.shared_topology(),
        Positions::from_angstrom([Point3::new(2.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();

    // Each structure block carries its own reports, so a mismatch is reported
    // per block in the same shape as a structure set block's.
    let mut block2 = mmcif::MmcifBlockSource::structure(&first);
    block2.entities = mmcif::MmcifEntities::Provenance(&[]);
    let structure_error = mmcif::write([block2], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap_err();
    assert_eq!(
        structure_error.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
        Some(&MmcifWriteErrorKind::ProvenanceCountMismatch(
            LengthMismatch::new(Countable::Provenance, 1, 0)
        ))
    );
    assert_eq!(
        structure_error.to_string(),
        "Cannot write the mmCIF output. There are 0 provenance records instead of 1."
    );

    let set = StructureSet::from_structures([first, second]).unwrap();
    let mut block3 = mmcif::MmcifBlockSource::structure_set(&set);
    block3.entities = mmcif::MmcifEntities::Provenance(&[]);
    let set_error = mmcif::write([block3], MmcifWriteOptions::default())
        .map(|(text, _)| text)
        .unwrap_err();
    assert_eq!(
        set_error.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
        Some(&MmcifWriteErrorKind::ProvenanceCountMismatch(
            LengthMismatch::new(Countable::Provenance, 2, 0)
        ))
    );
    assert_eq!(
        set_error.to_string(),
        "Cannot write the mmCIF output. There are 0 provenance records instead of 2."
    );
}

/// The kind, typed detail and message of a format error.
fn described(error: FormatError) -> (DiagnosticKind, Option<FormatErrorDetail>, String) {
    (
        error.kind(),
        error.detail().cloned(),
        error.message().to_owned(),
    )
}

/// The mmCIF writer issue of a failed write.
fn mmcif_issue<T>(result: Result<T, FormatError>) -> Option<MmcifWriteErrorKind> {
    result
        .err()?
        .format_detail::<MmcifWriteErrorKind>()
        .cloned()
}

struct FailingWriter;

impl Write for FailingWriter {
    fn write(&mut self, _buffer: &[u8]) -> io::Result<usize> {
        Err(io::Error::new(io::ErrorKind::BrokenPipe, "closed"))
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The format, stage, kind and sink error kind of a failed write.
fn sink_failure(
    error: FormatError,
) -> (Format, FormatStage, DiagnosticKind, Option<io::ErrorKind>) {
    let sink = std::error::Error::source(&error)
        .and_then(|source| source.downcast_ref::<io::Error>())
        .map(io::Error::kind);
    (error.format(), error.stage(), error.kind(), sink)
}

#[test]
fn streaming_writers_report_structured_io_failures() {
    let structure = structure("C", &[[0.0, 0.0, 0.0]]);
    let expected = |format| {
        (
            format,
            FormatStage::Write,
            DiagnosticKind::Io,
            Some(io::ErrorKind::BrokenPipe),
        )
    };
    assert_eq!(
        sink_failure(
            smiles::write_to(
                &mut FailingWriter,
                &molecule("C"),
                SmilesWriteOptions::ordinary()
            )
            .unwrap_err()
        ),
        expected(Format::Smiles)
    );
    assert_eq!(
        sink_failure(
            molfile::write_to(
                &mut FailingWriter,
                &structure,
                MolfileWriteOptions::default()
            )
            .unwrap_err()
        ),
        expected(Format::Molfile)
    );
    assert_eq!(
        sink_failure(
            sdf::write_to(&mut FailingWriter, [&structure], SdfWriteOptions::default())
                .unwrap_err()
        ),
        expected(Format::Sdf)
    );
    let structure_classifications = classifications(&structure);
    let mut source = mmcif::MmcifBlockSource::structure(&structure);
    source.entities = mmcif::MmcifEntities::Classifications(&structure_classifications);
    assert_eq!(
        sink_failure(
            mmcif::write_to(&mut FailingWriter, [source], MmcifWriteOptions::default())
                .unwrap_err()
        ),
        expected(Format::Mmcif)
    );
}

#[test]
fn molfile_titles_and_smiles_names_round_trip_and_reject_unreadable_text() {
    let ethanol = molecule("CCO");
    let positioned = structure("CCO", &[[0.0; 3], [1.5, 0.0, 0.0], [2.0, 1.0, 0.0]]);
    for source in [
        molfile::MolfileSource::topology(&ethanol),
        molfile::MolfileSource::structure(&positioned),
    ] {
        let mut titled = source;
        titled.title = "ethanol 1";
        let text = molfile::write(titled, Default::default()).unwrap().0;
        let read = molfile::read(&text, &Default::default()).unwrap();
        assert_eq!(read.title, "ethanol 1");
        let mut titled = source;
        titled.title = "a\nb";
        assert_eq!(
            described(molfile::write(titled, Default::default()).unwrap_err()),
            (
                DiagnosticKind::Unsupported,
                Some(FormatErrorDetail::Title),
                "The title contains a line break.".to_owned(),
            )
        );
    }

    let mut named = smiles::SmilesSource::molecule(ethanol.molecules().next().unwrap());
    named.name = Some("ethanol 1");
    let line = smiles::write(named, SmilesWriteOptions::ordinary())
        .map(|(text, _)| text)
        .unwrap();
    assert_eq!(line, "CCO ethanol 1");
    let read = smiles::read(&line, &Default::default()).unwrap();
    assert_eq!(read.name.as_deref(), Some("ethanol 1"));
    let topology = smiles::read("CCO.O", &Default::default()).unwrap().topology;
    let mut named2 = smiles::SmilesSource::topology(&topology);
    named2.name = Some("solution");
    assert_eq!(
        smiles::write(named2, SmilesWriteOptions::ordinary())
            .map(|(text, _)| text)
            .unwrap(),
        "CCO.O solution"
    );
    for name in ["", " padded", "two\nlines"] {
        assert_eq!(
            described(
                smiles::write(
                    {
                        let mut source =
                            smiles::SmilesSource::molecule(ethanol.molecules().next().unwrap());
                        source.name = Some(name);
                        source
                    },
                    SmilesWriteOptions::ordinary()
                )
                .map(|(text, _)| text)
                .unwrap_err()
            ),
            (
                DiagnosticKind::Unsupported,
                Some(FormatErrorDetail::Title),
                "The record name is empty, has surrounding spaces or spans lines.".to_owned(),
            ),
            "{name:?}"
        );
    }
}

/// A write's text and omissions.
fn written(
    result: Result<(String, kekule_core::diagnostics::WriteReport), FormatError>,
) -> Result<(String, Vec<WriteOmission>), FormatError> {
    result.map(|(text, report)| (text, report.omissions.to_vec()))
}

/// A view, the one piece of state it carries, and the data fields SDF
/// writes for that state.
type ViewCase<'a> = (
    StructureView<'a>,
    Option<GeometryField>,
    Vec<(&'static str, String)>,
);

/// The Molfile, SDF, mmCIF, and PDB writers' outcomes for one view with
/// geometry state and properties set to `policy`.
fn view_outcomes(
    view: StructureView<'_>,
    policy: UnrepresentablePolicy,
) -> [Result<(String, Vec<WriteOmission>), FormatError>; 4] {
    [
        written(molfile::write(
            molfile::MolfileSource::structure(&view),
            MolfileWriteOptions {
                geometry_metadata: policy,
                properties: policy,
                ..MolfileWriteOptions::default()
            },
        )),
        written(sdf::write(
            [sdf::SdfRecordSource::structure(&view)],
            SdfWriteOptions::from(MolfileWriteOptions {
                geometry_metadata: policy,
                properties: policy,
                ..MolfileWriteOptions::default()
            }),
        )),
        written(mmcif::write(
            [mmcif::MmcifBlockSource::structure(&view)],
            MmcifWriteOptions {
                geometry_metadata: policy,
                properties: policy,
                ..MmcifWriteOptions::default()
            },
        )),
        written(pdb::write(
            pdb::PdbSource::structure(&view),
            PdbWriteOptions {
                geometry_metadata: policy,
                properties: policy,
                ..PdbWriteOptions::default()
            },
        )),
    ]
}

/// SDF data fields as their text in a record.
fn data_field_text(fields: &[(&str, String)]) -> String {
    fields
        .iter()
        .map(|(name, value)| format!(">  <{name}>\n{value}\n\n"))
        .collect()
}

#[test]
fn geometry_views_write_their_state_or_fail_on_it() {
    use GeometryField::{
        Forces as ForceField, Properties, Step, Time, Velocities as VelocityField,
    };
    let frames = StatefulFrames::new();
    let frame_views = frames.views();
    let (history, scan) = methane_series();
    // Each view, the one piece of state it carries, and the data fields SDF
    // writes for it: SDF alone carries a geometry's own properties.
    let mut cases: Vec<ViewCase<'_>> = vec![
        (frame_views[0], None, Vec::new()),
        (frame_views[1], Some(Time), Vec::new()),
        (frame_views[2], Some(Step), Vec::new()),
        (frame_views[3], Some(VelocityField), Vec::new()),
        (frame_views[4], Some(ForceField), Vec::new()),
    ];
    for (geometry, step) in history.iter().zip([0, 4, 9]) {
        cases.push((geometry, Some(Properties), vec![("step", step.to_string())]));
    }
    for (geometry, distance) in scan.iter().zip(["1.25", "1.5"]) {
        cases.push((
            geometry,
            Some(Properties),
            vec![
                ("distance", distance.to_owned()),
                ("distance.unit", "A".to_owned()),
            ],
        ));
    }
    let formats = ["Molfile", "SDF", "mmCIF", "PDB"];
    for (index, (view, field, sdf_fields)) in cases.into_iter().enumerate() {
        // What each writer gives for the bare structure, without state.
        let structure = bare_structure(view);
        let bare = view_outcomes(structure.as_structure_view(), UnrepresentablePolicy::Fail).map(
            |outcome| {
                let (text, omissions) = outcome.unwrap();
                assert!(omissions.is_empty(), "view {index}");
                text
            },
        );
        for policy in [UnrepresentablePolicy::Fail, UnrepresentablePolicy::Omit] {
            let outcomes = view_outcomes(view, policy);
            for (writer, outcome) in outcomes.into_iter().enumerate() {
                let format = formats[writer];
                let context = format!("view {index}, {format}, {policy:?}");
                match field {
                    // SDF writes the properties' data fields after the
                    // structure.
                    Some(_) if !sdf_fields.is_empty() && format == "SDF" => {
                        let (text, omissions) = outcome.unwrap();
                        let expected = bare[writer]
                            .replace("$$$$\n", &(data_field_text(&sdf_fields) + "$$$$\n"));
                        assert_eq!(text, expected, "{context}");
                        assert!(omissions.is_empty(), "{context}");
                    }
                    None => {
                        let (text, omissions) = outcome.unwrap();
                        assert_eq!(text, bare[writer], "{context}");
                        assert!(omissions.is_empty(), "{context}");
                    }
                    Some(field) if policy == UnrepresentablePolicy::Fail => {
                        let error = outcome.unwrap_err();
                        assert_eq!(error.kind(), DiagnosticKind::Unsupported, "{context}");
                        assert_eq!(
                            error.detail(),
                            Some(&FormatErrorDetail::UnrepresentableState(field)),
                            "{context}"
                        );
                        let record = if format == "SDF" { " in record 1" } else { "" };
                        let verb = if matches!(field, VelocityField | ForceField | Properties) {
                            "have"
                        } else {
                            "has"
                        };
                        assert_eq!(
                            error.to_string(),
                            format!(
                                "Cannot write the {format} output{record}. The {field} of the \
                                 structure {verb} no {format} representation."
                            ),
                            "{context}"
                        );
                    }
                    // Omitting the state writes exactly the bare structure
                    // and reports the omission.
                    Some(field) => {
                        let (text, omissions) = outcome.unwrap();
                        assert_eq!(text, bare[writer], "{context}");
                        assert_eq!(
                            omissions,
                            [WriteOmission::GeometryState {
                                field,
                                geometries: 1
                            }],
                            "{context}"
                        );
                    }
                }
            }
        }
    }
}

/// Two methane geometries, both timed and stepped, the second with velocities.
fn timed_set() -> StructureSet {
    let topology = structure("C", &[[0.0; 3]]).shared_topology();
    let mut geometries = vec![Geometry::new(Positions::zeros(1)); 2];
    let velocities = Velocities::new(vec![Vector3::new(0.0, 0.0, 0.0)]).unwrap();
    geometries[1].set_velocities(Some(velocities)).unwrap();
    for (geometry, (time, step)) in geometries.iter_mut().zip([(0.0, 0), (1.0, 10)]) {
        geometry.set_time(Some(Time::from_ps(time))).unwrap();
        geometry.set_step(Some(step));
    }
    StructureSet::from_geometries(topology, geometries).unwrap()
}

/// Two methane geometries at 1 and 2 Å.
fn plain_structures() -> [Structure; 2] {
    let first = structure("C", &[[1.0, 0.0, 0.0]]);
    let second = Structure::new(
        first.shared_topology(),
        Positions::from_angstrom([Point3::new(2.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    [first, second]
}

#[test]
fn structure_sets_write_their_geometry_state_or_fail_on_it() {
    let plain = StructureSet::from_structures(plain_structures()).unwrap();
    let (history, scan) = methane_series();
    let timed = timed_set();
    // The writers given each set without its geometry state and properties.
    let unordered = |set: &StructureSet| {
        StructureSet::from_geometries(
            set.shared_topology(),
            set.iter()
                .map(|geometry| Geometry::new(geometry.positions().clone())),
        )
        .unwrap()
    };
    let atom_rows = |text: &str| {
        text.lines()
            .filter(|line| line.starts_with("HETATM"))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    for policy in [UnrepresentablePolicy::Fail, UnrepresentablePolicy::Omit] {
        let pdb_options = PdbWriteOptions {
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            geometry_metadata: policy,
            properties: policy,
            ..PdbWriteOptions::default()
        };
        let mmcif_options = MmcifWriteOptions {
            geometry_metadata: policy,
            properties: policy,
            ..MmcifWriteOptions::default()
        };
        let sdf_options = SdfWriteOptions::from(MolfileWriteOptions {
            geometry_metadata: policy,
            properties: policy,
            ..MolfileWriteOptions::default()
        });

        // A set of bare geometries writes a model, a block's model number,
        // or a record per geometry, with nothing to omit.
        let (text, omissions) = written(pdb::write(&plain, pdb_options.clone())).unwrap();
        assert_eq!(
            text,
            "MODEL        1\n\
             HETATM    1  C1  MOL     1       1.000   0.000   0.000                       C0\n\
             ENDMDL\n\
             MODEL        2\n\
             HETATM    1  C1  MOL     1       2.000   0.000   0.000                       C0\n\
             ENDMDL\n\
             END\n"
        );
        assert!(omissions.is_empty());
        let (text, omissions) = written(mmcif::write([&plain], mmcif_options.clone())).unwrap();
        assert_eq!(text.matches("data_").count(), 1, "{text}");
        assert_eq!(
            atom_rows(&text),
            [
                "HETATM 1 C C1 . MOL M1 1 . . 1.000 0.000 0.000 . . 0 . MOL M1 C1 1",
                "HETATM 2 C C1 . MOL M1 1 . . 2.000 0.000 0.000 . . 0 . MOL M1 C1 2",
            ]
        );
        assert!(omissions.is_empty());
        let (text, omissions) = written(sdf::write(&plain, sdf_options)).unwrap();
        let records = interpret_records(&text);
        assert_eq!(data_fields(&records), [Vec::new(), Vec::new()]);
        assert_eq!(
            text,
            sdf::write(&plain_structures(), SdfWriteOptions::default())
                .unwrap()
                .0
        );
        assert!(omissions.is_empty());

        // PDB cannot carry the geometries' own properties; SDF writes them
        // as data fields.
        let field = GeometryField::Properties;
        for (set, fields) in [
            (
                &history,
                ["0", "4", "9"]
                    .map(|step| vec![("step", step.to_owned())])
                    .to_vec(),
            ),
            (
                &scan,
                ["1.25", "1.5"]
                    .map(|distance| {
                        vec![
                            ("distance", distance.to_owned()),
                            ("distance.unit", "A".to_owned()),
                        ]
                    })
                    .to_vec(),
            ),
        ] {
            let outcome = written(pdb::write(set, pdb_options.clone()));
            if policy == UnrepresentablePolicy::Fail {
                let error = outcome.unwrap_err();
                assert_eq!(error.kind(), DiagnosticKind::Unsupported);
                assert_eq!(
                    error.format_detail::<kekule_io::pdb::PdbWriteErrorKind>(),
                    Some(&pdb::PdbWriteErrorKind::UnrepresentableGeometry { geometry: 1, field })
                );
                assert_eq!(
                    error.to_string(),
                    format!(
                        "Cannot write the PDB output. The {field} of geometry 1 have no PDB \
                         representation."
                    )
                );
            } else {
                let (text, omissions) = outcome.unwrap();
                assert_eq!(
                    text,
                    pdb::write(&unordered(set), pdb_options.clone()).unwrap().0
                );
                assert_eq!(
                    omissions,
                    [WriteOmission::GeometryState {
                        field,
                        geometries: set.len()
                    }]
                );
            }
            let (text, omissions) = written(sdf::write(set, sdf_options)).unwrap();
            let expected = sdf::write(&unordered(set), SdfWriteOptions::default())
                .unwrap()
                .0
                .split_inclusive("$$$$\n")
                .zip(&fields)
                .map(|(record, fields)| {
                    record.replace("$$$$\n", &(data_field_text(fields) + "$$$$\n"))
                })
                .collect::<String>();
            assert_eq!(text, expected, "{field}");
            assert!(omissions.is_empty());
        }

        // SDF cannot hold the times, steps, and velocities of frames.
        let outcome = written(sdf::write(&timed, sdf_options));
        if policy == UnrepresentablePolicy::Fail {
            let error = outcome.unwrap_err();
            assert_eq!(
                error.detail(),
                Some(&FormatErrorDetail::UnrepresentableState(
                    GeometryField::Time
                ))
            );
            assert_eq!(
                error.to_string(),
                "Cannot write the SDF output in record 1. The time of the structure has no SDF \
                 representation."
            );
        } else {
            let (text, omissions) = outcome.unwrap();
            assert_eq!(
                text,
                sdf::write(&unordered(&timed), SdfWriteOptions::default())
                    .unwrap()
                    .0
            );
            let state = |field, geometries| WriteOmission::GeometryState { field, geometries };
            assert_eq!(
                omissions,
                [
                    state(GeometryField::Time, 2),
                    state(GeometryField::Step, 2),
                    state(GeometryField::Velocities, 1),
                ]
            );
        }
    }
}

#[test]
fn structure_sets_report_or_refuse_the_state_pdb_and_mmcif_cannot_hold() {
    let set = timed_set();
    let pdb_options = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let error = pdb::write(&set, pdb_options.clone()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The time of geometry 1 has no PDB representation."
    );
    let (text, report) = pdb::write(
        &set,
        PdbWriteOptions {
            geometry_metadata: UnrepresentablePolicy::Omit,
            ..pdb_options.clone()
        },
    )
    .unwrap();
    let state = |field, geometries| WriteOmission::GeometryState { field, geometries };
    assert!(report.omissions.starts_with(&[
        state(GeometryField::Time, 2),
        state(GeometryField::Step, 2),
        state(GeometryField::Velocities, 1),
    ]));
    // The positions are the geometries' positions.
    let structures = set.iter().map(bare_structure).collect::<Vec<_>>();
    let bare = StructureSet::from_structures(structures).unwrap();
    assert_eq!(text, pdb::write(&bare, pdb_options.clone()).unwrap().0);

    // A structure set without geometries writes nothing.
    let empty = StructureSet::new(bare.shared_topology());
    for error in [
        pdb::write(&empty, pdb_options).unwrap_err(),
        mmcif::write([&empty], MmcifWriteOptions::default()).unwrap_err(),
    ] {
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
        assert!(
            error
                .to_string()
                .ends_with("The structure set has no geometries."),
            "{error}"
        );
    }
}

#[test]
fn a_geometry_with_an_own_property_writes_only_that_field_in_sdf() {
    let mut set = StructureSet::from_structures([structure("C", &[[0.0; 3]])]).unwrap();
    set.get_mut(0)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(
            kekule_core::properties::PropertyKey::new("step").unwrap(),
            kekule_core::properties::PropertyValue::Int(7),
        )
        .unwrap();
    let view = set.get(0).unwrap();
    let text = sdf::write(
        [sdf::SdfRecordSource::structure(&view)],
        SdfWriteOptions::default(),
    )
    .unwrap()
    .0;
    // The property's field alone.
    let expected = "
  kekule            2D

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
>  <step>
7

$$$$
";
    assert_eq!(text, expected);
}

#[test]
fn mmcif_structure_sets_check_the_report_count_before_their_state() {
    let set = conformer_set();
    let reports = Vec::new();
    let mut block = mmcif::MmcifBlockSource::structure_set(&set);
    block.entities = mmcif::MmcifEntities::Provenance(&reports);
    let error = mmcif::write([block], MmcifWriteOptions::default()).unwrap_err();
    assert!(matches!(
        mmcif_issue::<()>(Err(error)),
        Some(MmcifWriteErrorKind::ProvenanceCountMismatch(payload)) if payload == LengthMismatch::new(Countable::Provenance, 2, 0)
    ),);
}

#[test]
fn structure_fields_name_the_state_a_format_loses() {
    use GeometryField::*;
    let names = [
        (Cell, "periodic cell"),
        (CellOrigin, "cell origin"),
        (Time, "time"),
        (Step, "MD step"),
        (Velocities, "velocities"),
        (Forces, "forces"),
        (AtomProperties, "per-atom geometry properties"),
        (Properties, "geometry properties"),
        (SetProperties, "structure set properties"),
        (Occupancies, "occupancies"),
        (BFactors, "B factors"),
    ];
    for (field, name) in names {
        assert_eq!(field.to_string(), name, "{field:?}");
    }
}

#[test]
fn mmcif_geometries_share_the_first_geometry_s_entities() {
    // The PDB and mmCIF readings of one entry describe its entity
    // differently, so their provenance cannot share one block.
    let from_pdb = pdb::parse_str(
        include_str!("../../../kekule/tests/fixtures/pdb/1CRN.pdb"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap();
    let from_mmcif = mmcif::parse_str(
        include_str!("../../../kekule/tests/fixtures/mmcif/1CRN.cif"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap();
    let set =
        StructureSet::from_structures([from_pdb.structure().clone(), from_pdb.structure().clone()])
            .unwrap();
    let provenance = [
        from_pdb.provenance().clone(),
        from_mmcif.provenance().clone(),
    ];
    let mut block2 = mmcif::MmcifBlockSource::structure_set(&set);
    block2.entities = mmcif::MmcifEntities::Provenance(&provenance);
    let error = mmcif::write([block2], MmcifWriteOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
        Some(&MmcifWriteErrorKind::IncompatibleGeometry {
            geometry: 2,
            category: kekule_io::mmcif::MmcifSharedCategory::Entities,
        })
    );
    assert_eq!(
        error.to_string(),
        "Cannot write the mmCIF output. Geometry 2 has a different entity representation from the first geometry."
    );
}

#[test]
fn atom_field_messages_agree_with_their_subjects() {
    let message = |source: &str, mmcif: bool| {
        let topology = smiles::read(source, &Default::default()).unwrap().topology;
        let atoms = topology.atom_count();
        let structure = Structure::new(topology, Positions::zeros(atoms)).unwrap();
        let error = if mmcif {
            mmcif::write([&structure], MmcifWriteOptions::default()).map(|(text, _)| text)
        } else {
            pdb::write(&structure, PdbWriteOptions::default()).map(|(text, _)| text)
        };
        error.unwrap_err().to_string()
    };
    assert_eq!(
        message("[CH4]", true),
        "Cannot write the mmCIF output. The fixed implicit hydrogen count of atom 0 has no mmCIF representation."
    );
    assert_eq!(
        message("[CH3]", true),
        "Cannot write the mmCIF output. The radical electrons of atom 0 have no mmCIF representation."
    );
    assert_eq!(
        message("[13CH4]", true),
        "Cannot write the mmCIF output. The isotope of atom 0 has no mmCIF representation."
    );
    assert_eq!(
        message("[CH3]", false),
        "Cannot write the PDB output. The radical electrons of atom 0 have no PDB representation."
    );
    assert_eq!(
        message("[CH4]", false),
        "Cannot write the PDB output. The fixed implicit hydrogen count of atom 0 has no PDB representation."
    );
}

#[test]
fn molfile_and_sdf_report_what_they_leave_out() {
    use GeometryField::{Forces as ForceField, Step, Time, Velocities as VelocityField};
    let omit = UnrepresentablePolicy::Omit;
    let state = |field, geometries| WriteOmission::GeometryState { field, geometries };
    let plain = structure("C", &[[0.0; 3]]);
    let (_, report) = sdf::write([&plain, &plain], SdfWriteOptions::default()).unwrap();
    assert!(report.is_empty());
    let (_, report) = molfile::write(&plain, MolfileWriteOptions::default()).unwrap();
    assert!(report.is_empty());
    let (_, report) = molfile::write(&molecule("CCO"), MolfileWriteOptions::default()).unwrap();
    assert!(report.is_empty());

    // The cells of the records written without them.
    let boxed = boxed_structure([true; 3]);
    let open = SdfWriteOptions::from(MolfileWriteOptions {
        cell: omit,
        ..MolfileWriteOptions::default()
    });
    let (_, report) = sdf::write([&boxed, &plain, &boxed], open).unwrap();
    assert_eq!(report.omissions, [WriteOmission::Cell { structures: 2 }]);
    let mut stream = Vec::new();
    let streamed = sdf::write_to(&mut stream, [&boxed, &plain, &boxed], open).unwrap();
    assert_eq!(streamed, report);
    let (_, report) = molfile::write(
        &boxed,
        MolfileWriteOptions {
            cell: omit,
            ..MolfileWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(report.omissions, [WriteOmission::Cell { structures: 1 }]);
    let mut stream = Vec::new();
    let streamed = molfile::write_to(
        &mut stream,
        &boxed,
        MolfileWriteOptions {
            cell: omit,
            ..MolfileWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(streamed, report);

    // The times, steps, velocities, and forces of frames.
    let frames = StatefulFrames::new();
    let frames = frames.views();
    let metadata = SdfWriteOptions::from(MolfileWriteOptions {
        geometry_metadata: omit,
        ..MolfileWriteOptions::default()
    });
    let (_, report) = sdf::write(
        frames.iter().copied().map(sdf::SdfRecordSource::view),
        metadata,
    )
    .unwrap();
    assert_eq!(
        report.omissions,
        [
            state(Time, 1),
            state(Step, 1),
            state(VelocityField, 1),
            state(ForceField, 1),
        ]
    );
    // Counted over a time-ordered set's geometries.
    let (_, report) = sdf::write(&timed_set(), metadata).unwrap();
    assert_eq!(
        report.omissions,
        [state(Time, 2), state(Step, 2), state(VelocityField, 1)]
    );
    let molfile_metadata = MolfileWriteOptions {
        geometry_metadata: omit,
        ..MolfileWriteOptions::default()
    };
    for (frame, field) in frames
        .iter()
        .skip(1)
        .zip([Time, Step, VelocityField, ForceField])
    {
        let (_, report) =
            molfile::write(molfile::MolfileSource::structure(frame), molfile_metadata).unwrap();
        assert_eq!(report.omissions, [state(field, 1)]);
    }
}

/// `count` methane geometries, geometry `i` at `i` Å along x.
fn methane_set(count: usize) -> StructureSet {
    let first = structure("C", &[[0.0, 0.0, 0.0]]);
    let structures = (0..count).map(|index| {
        Structure::new(
            first.shared_topology(),
            Positions::from_angstrom([Point3::new(index as f64, 0.0, 0.0)]).unwrap(),
        )
        .unwrap()
    });
    StructureSet::from_structures(structures).unwrap()
}

/// A two-atom structure with each kind of state a Molfile and an SDF record
/// cannot carry, one at a time, with the field that names it and the
/// omission that reports it.
fn structures_with_unwritable_state() -> Vec<(Structure, GeometryField, WriteOmission)> {
    use kekule_core::properties::{PropertyKey, PropertyValue};
    use kekule_core::topology::AtomIndex;

    let base = structure("CO", &[[0.0; 3], [1.4, 0.0, 0.0]]);
    let key = || PropertyKey::new("note").unwrap();
    let state = |field| WriteOmission::GeometryState {
        field,
        geometries: 1,
    };
    let mut occupied = base.clone();
    occupied
        .geometry_mut()
        .set_occupancies(Some(vec![Some(0.5), None]))
        .unwrap();
    let mut b_factors = base.clone();
    b_factors
        .geometry_mut()
        .set_b_factors(Some(vec![None, Some(0.2)]))
        .unwrap();
    let mut atoms = base.clone();
    atoms
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key(), AtomIndex::new(1), Some(PropertyValue::Int(1)))
        .unwrap();
    let mut owner = base.clone();
    owner
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(3))
        .unwrap();
    vec![
        (
            occupied,
            GeometryField::Occupancies,
            WriteOmission::Occupancies { structures: 1 },
        ),
        (
            b_factors,
            GeometryField::BFactors,
            WriteOmission::BFactors { structures: 1 },
        ),
        (
            atoms,
            GeometryField::AtomProperties,
            state(GeometryField::AtomProperties),
        ),
        (
            owner,
            GeometryField::Properties,
            state(GeometryField::Properties),
        ),
    ]
}

#[test]
fn molfile_and_sdf_refuse_or_report_sites_and_properties() {
    let omit = UnrepresentablePolicy::Omit;
    let plain = structure("CO", &[[0.0; 3], [1.4, 0.0, 0.0]]);
    let plain_molfile = molfile::write(&plain, MolfileWriteOptions::default())
        .unwrap()
        .0;
    let plain_sdf = sdf::write([&plain], SdfWriteOptions::default()).unwrap().0;
    for (structure, field, omission) in structures_with_unwritable_state() {
        let properties = !matches!(field, GeometryField::Occupancies | GeometryField::BFactors);
        // Each field follows its own policy, and the other one does not
        // omit it.
        let (molfile_omit, molfile_other) = if properties {
            (
                MolfileWriteOptions {
                    properties: omit,
                    ..MolfileWriteOptions::default()
                },
                MolfileWriteOptions {
                    geometry_metadata: omit,
                    ..MolfileWriteOptions::default()
                },
            )
        } else {
            (
                MolfileWriteOptions {
                    geometry_metadata: omit,
                    ..MolfileWriteOptions::default()
                },
                MolfileWriteOptions {
                    properties: omit,
                    ..MolfileWriteOptions::default()
                },
            )
        };
        let (sdf_omit, sdf_other) = if properties {
            (
                SdfWriteOptions::from(MolfileWriteOptions {
                    properties: omit,
                    ..MolfileWriteOptions::default()
                }),
                SdfWriteOptions::from(MolfileWriteOptions {
                    geometry_metadata: omit,
                    ..MolfileWriteOptions::default()
                }),
            )
        } else {
            (
                SdfWriteOptions::from(MolfileWriteOptions {
                    geometry_metadata: omit,
                    ..MolfileWriteOptions::default()
                }),
                SdfWriteOptions::from(MolfileWriteOptions {
                    properties: omit,
                    ..MolfileWriteOptions::default()
                }),
            )
        };
        let verb = "have";
        for options in [MolfileWriteOptions::default(), molfile_other] {
            assert_eq!(
                described(molfile::write(&structure, options).unwrap_err()),
                (
                    DiagnosticKind::Unsupported,
                    Some(FormatErrorDetail::UnrepresentableState(field)),
                    format!("The {field} of the structure {verb} no Molfile representation."),
                ),
                "{field:?}"
            );
        }
        let (text, report) = molfile::write(&structure, molfile_omit).unwrap();
        assert_eq!(text, plain_molfile, "{field:?}");
        assert_eq!(report.omissions, [omission], "{field:?}");
        if field == GeometryField::Properties {
            // SDF writes a structure's own properties as data fields of its
            // record, under every policy, and reads them back as the
            // geometry's own properties.
            for options in [SdfWriteOptions::default(), sdf_other, sdf_omit] {
                let (text, report) = sdf::write([&plain, &structure], options).unwrap();
                assert!(report.is_empty(), "{report:?}");
                assert_eq!(
                    text,
                    format!(
                        "{plain_sdf}{}",
                        plain_sdf.replace("$$$$\n", ">  <note>\n3\n\n$$$$\n")
                    )
                );
                let read = sdf::structure_set(&interpret_records(&text)).unwrap();
                assert!(read.get(0).unwrap().properties().owner().is_empty());
                assert_eq!(
                    read.get(1).unwrap().properties().owner(),
                    structure.properties().owner()
                );
            }
            continue;
        }
        for options in [SdfWriteOptions::default(), sdf_other] {
            let error = sdf::write([&plain, &structure], options).unwrap_err();
            assert_eq!(
                error.to_string(),
                format!(
                    "Cannot write the SDF output in record 2. The {field} of the structure {verb} \
                     no SDF representation."
                ),
                "{field:?}"
            );
            assert_eq!(
                error.detail(),
                Some(&FormatErrorDetail::UnrepresentableState(field))
            );
        }
        let (text, report) = sdf::write([&structure], sdf_omit).unwrap();
        assert_eq!(text, plain_sdf, "{field:?}");
        assert_eq!(report.omissions, [omission], "{field:?}");
    }

    // A geometry of a set is its record's structure.
    let (structure, _, _) = structures_with_unwritable_state().remove(0);
    let set = StructureSet::from_structures([structure]).unwrap();
    assert_eq!(
        sdf::write(&set, SdfWriteOptions::default())
            .unwrap_err()
            .to_string(),
        "Cannot write the SDF output in record 1. The occupancies of the structure have no SDF \
         representation."
    );
}

#[test]
fn sdf_and_molfile_refuse_or_report_set_properties() {
    use kekule_core::properties::{PropertyKey, PropertyValue};
    let omit = UnrepresentablePolicy::Omit;
    let key = || PropertyKey::new("note").unwrap();
    let state = |field, geometries| WriteOmission::GeometryState { field, geometries };

    // The set's own properties, which every record of its geometries loses.
    let mut set = methane_set(2);
    let bare = sdf::write(&set, SdfWriteOptions::default()).unwrap().0;
    set.properties_mut()
        .insert(key(), PropertyValue::Int(1))
        .unwrap();
    let error = sdf::write(&set, SdfWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the SDF output in record 1. The structure set properties have no SDF \
         representation."
    );
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::UnrepresentableState(
            GeometryField::SetProperties
        ))
    );
    let (text, report) = sdf::write(
        &set,
        SdfWriteOptions::from(MolfileWriteOptions {
            properties: omit,
            ..MolfileWriteOptions::default()
        }),
    )
    .unwrap();
    assert_eq!(text, bare);
    assert_eq!(report.omissions, [state(GeometryField::SetProperties, 2)]);
    // One geometry of the set, written on its own, holds no set properties
    // to lose.
    let (text, report) = molfile::write(
        molfile::MolfileSource::structure(&set.get(0).unwrap()),
        MolfileWriteOptions::default(),
    )
    .unwrap();
    assert!(report.is_empty());
    assert_eq!(
        text,
        molfile::write(
            molfile::MolfileSource::structure(&methane_set(2).get(0).unwrap()),
            MolfileWriteOptions::default()
        )
        .unwrap()
        .0
    );
}

#[test]
fn writers_refuse_or_report_own_geometry_properties() {
    use kekule_core::properties::PropertyColumn;
    use kekule_io::xyz::{self, XyzWriteOptions};
    let omit = UnrepresentablePolicy::Omit;
    // Geometry 0 alone has an own value.
    let properties = [WriteOmission::GeometryState {
        field: GeometryField::Properties,
        geometries: 1,
    }];

    let mut set = methane_set(2);
    let bare_sdf = sdf::write(&set, SdfWriteOptions::default()).unwrap().0;
    let bare_pdb = pdb::write(&set, PdbWriteOptions::default()).unwrap().0;
    let (bare_xyz, bare_report) = xyz::write(&set, XyzWriteOptions::default()).unwrap();
    insert_column(
        &mut set,
        "bias",
        &PropertyColumn::Real {
            unit: PropertyUnit::KilojoulePerMole,
            values: vec![Some(1.5), None],
        },
    );
    let detail = Some(FormatErrorDetail::UnrepresentableState(
        GeometryField::Properties,
    ));

    // SDF writes a geometry's own values as data fields of its record, a
    // real with its unit, and reads them back as the geometries' own
    // properties.
    let (text, report) = sdf::write(&set, SdfWriteOptions::default()).unwrap();
    assert!(report.is_empty());
    assert!(
        text.contains(">  <bias>\n1.5\n\n>  <bias.unit>\nkJ/mol\n"),
        "{text}"
    );
    let records = interpret_records(&text);
    assert_eq!(owners(&sdf::structure_set(&records).unwrap()), owners(&set));
    // A value SDF cannot frame fails, or is omitted from its record.
    let mut padded = set.clone();
    insert_column(
        &mut padded,
        "note",
        &PropertyColumn::String(vec![None, Some(" padded".to_owned())]),
    );
    let error = sdf::write(&padded, SdfWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the SDF output in record 2. SDF cannot represent the geometry property \
         \"note\"."
    );
    assert_eq!(error.detail(), detail.as_ref());
    let (text, report) = sdf::write(
        &padded,
        SdfWriteOptions::from(MolfileWriteOptions {
            properties: omit,
            ..MolfileWriteOptions::default()
        }),
    )
    .unwrap();
    assert!(!text.contains("padded"), "{text}");
    assert_eq!(report.omissions, properties);
    // A value named like another field of its record is refused.
    let fields = [SdfDataField::new("bias", "2")];
    let error = sdf::write(
        [sdf::SdfRecordSource {
            data_fields: &fields,
            ..sdf::SdfRecordSource::view(set.get(0).unwrap())
        }],
        SdfWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_ne!(bare_sdf, text);
    // A Molfile loses the own values of one geometry of the set, written on
    // its own.
    assert_eq!(
        molfile::write(
            molfile::MolfileSource::structure(&set.get(0).unwrap()),
            MolfileWriteOptions::default()
        )
        .unwrap_err()
        .to_string(),
        "Cannot write the Molfile output. The geometry properties of the structure have no \
         Molfile representation."
    );

    // A multi-model format checks the set once, naming the first geometry
    // with own values.
    let error = pdb::write(&set, PdbWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The geometry properties of geometry 1 have no PDB \
         representation."
    );
    let (text, report) = pdb::write(
        &set,
        PdbWriteOptions {
            properties: omit,
            ..PdbWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(text, bare_pdb);
    assert_eq!(report.omissions, properties);

    // XYZ fails once at the first geometry with own values, or omits them
    // from every geometry.
    let error = xyz::write(&set, XyzWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the XYZ output in record 1. The geometry properties of the structure \
         have no XYZ representation."
    );
    assert_eq!(error.detail(), detail.as_ref());
    let (text, report) = xyz::write(
        &set,
        XyzWriteOptions {
            properties: omit,
            ..XyzWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(text, bare_xyz);
    assert_eq!(
        report.omissions,
        [bare_report.omissions.as_slice(), &properties[..]].concat()
    );

    // The writers name the last geometry when it alone has own values; the
    // trajectory XYZ writer's tests check it frame by frame.
    let mut last = methane_set(2);
    insert_column(&mut last, "bias", &PropertyColumn::Int(vec![None, Some(2)]));
    let error = pdb::write(&last, PdbWriteOptions::default()).unwrap_err();
    assert!(error.to_string().contains("of geometry 2"), "{error}");
    let error = xyz::write(&last, XyzWriteOptions::default()).unwrap_err();
    assert!(error.to_string().contains("in record 2"), "{error}");
}

#[test]
fn pdb_and_mmcif_refuse_or_report_structure_and_set_properties() {
    use kekule_core::properties::{PropertyKey, PropertyValue};
    use kekule_core::topology::AtomIndex;
    let omit = UnrepresentablePolicy::Omit;
    let key = || PropertyKey::new("note").unwrap();
    let state = |field, geometries| WriteOmission::GeometryState { field, geometries };

    // A structure's own properties.
    let plain = structure("C", &[[0.0; 3]]);
    let mut noted = plain.clone();
    noted
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(1))
        .unwrap();
    assert_eq!(
        pdb::write(&noted, PdbWriteOptions::default())
            .unwrap_err()
            .to_string(),
        "Cannot write the PDB output. The geometry properties of the structure have no PDB \
         representation."
    );
    let (text, report) = pdb::write(
        &noted,
        PdbWriteOptions {
            properties: omit,
            ..PdbWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(
        text,
        pdb::write(&plain, PdbWriteOptions::default()).unwrap().0
    );
    assert_eq!(report.omissions, [state(GeometryField::Properties, 1)]);
    let mmcif_default = || MmcifWriteOptions::default();
    assert_eq!(
        mmcif::write([&noted], mmcif_default())
            .unwrap_err()
            .to_string(),
        "Cannot write the mmCIF output. The geometry properties of the structure have no mmCIF \
         representation."
    );
    let (text, report) = mmcif::write(
        [&noted],
        MmcifWriteOptions {
            properties: omit,
            ..mmcif_default()
        },
    )
    .unwrap();
    assert_eq!(text, mmcif::write([&plain], mmcif_default()).unwrap().0);
    assert!(report
        .omissions
        .contains(&state(GeometryField::Properties, 1)));

    // A set's properties and a geometry's.
    let mut set = StructureSet::from_structures([plain.clone(), plain.clone()]).unwrap();
    let bare_pdb = pdb::write(&set, PdbWriteOptions::default()).unwrap().0;
    let bare_mmcif = mmcif::write([&set], mmcif_default()).unwrap().0;
    set.properties_mut()
        .insert(key(), PropertyValue::Int(2))
        .unwrap();
    set.get_mut(1)
        .unwrap()
        .properties_mut()
        .atoms_mut()
        .set_value(key(), AtomIndex::new(0), Some(PropertyValue::Int(3)))
        .unwrap();
    let error = pdb::write(&set, PdbWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.format_detail::<kekule_io::pdb::PdbWriteErrorKind>(),
        Some(&pdb::PdbWriteErrorKind::UnrepresentableGeometry {
            geometry: 1,
            field: GeometryField::SetProperties,
        })
    );
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The structure set properties have no PDB representation."
    );
    let expected = [
        state(GeometryField::SetProperties, 2),
        state(GeometryField::AtomProperties, 1),
    ];
    let (text, report) = pdb::write(
        &set,
        PdbWriteOptions {
            properties: omit,
            ..PdbWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(text, bare_pdb);
    assert_eq!(report.omissions, expected);
    let (text, report) = mmcif::write(
        [&set],
        MmcifWriteOptions {
            properties: omit,
            ..mmcif_default()
        },
    )
    .unwrap();
    assert_eq!(text, bare_mmcif);
    assert!(expected
        .iter()
        .all(|omission| report.omissions.contains(omission)));
    // Without the set's properties, the geometry's name it.
    set.properties_mut().clear();
    assert_eq!(
        mmcif_issue(mmcif::write([&set], mmcif_default())),
        Some(MmcifWriteErrorKind::UnrepresentableGeometry {
            geometry: 2,
            field: GeometryField::AtomProperties,
        })
    );
    // Occupancies are written, as PDB and mmCIF carry them.
    let (occupied, _, _) = structures_with_unwritable_state().remove(0);
    assert!(pdb::write(&occupied, PdbWriteOptions::default()).is_ok());
}

#[test]
fn smiles_writers_round_trip_aromatic_heteroatom_hydrogens() {
    // A reader infers no hydrogen on an aromatic p, n, o, or s, so every
    // writer brackets one that carries hydrogen. The Kekule sources leave
    // their hydrogens to inference.
    let profile = |molecule: Perceived<'_>| {
        let mut atoms = molecule
            .atoms()
            .map(|(id, atom)| {
                (
                    atom.element().symbol(),
                    atom.formal_charge(),
                    molecule.total_hydrogens(id),
                )
            })
            .collect::<Vec<_>>();
        atoms.sort_unstable();
        atoms
    };
    for source in [
        "P1C=CC=C1",
        "N1C=CC=C1",
        "C1=CC=C2PC=CC2=C1",
        "N1C=NC=C1",
        "O=C1C=CC=CN1",
        "O=C1C=CC=CP1",
        "[pH]1cccc1",
        "[nH]1cccc1",
        "[asH]1cccc1",
        "c1ccc2[pH]ccc2c1",
        "c1ccc2[nH]ccc2c1",
        "p1ccccc1",
        "n1ccccc1",
        "[as]1ccccc1",
        "o1cccc1",
        "s1cccc1",
        "[se]1cccc1",
        "[te]1cccc1",
        "c1cc[nH]n1",
        "c1c[nH]cn1",
        "[nH+]1ccccc1",
        "[o+]1ccccc1",
    ] {
        let original = molecule(source);
        let perception = Perception::of(&original).unwrap();
        let original = Perceived::new(&original, &perception).unwrap();
        for options in [
            SmilesWriteOptions::ordinary(),
            SmilesWriteOptions::isomeric(),
            SmilesWriteOptions::canonical(),
        ] {
            let written = smiles::write(original, options)
                .map(|(text, _)| text)
                .unwrap();
            let restored = smiles::read(&written, &Default::default())
                .map(|read| read.topology)
                .unwrap_or_else(|error| panic!("{source} -> {written}: {error}"));
            let perception = Perception::of(&restored).unwrap();
            let restored = Perceived::new(&restored, &perception).unwrap();
            assert_eq!(
                profile(restored),
                profile(original),
                "{source} -> {written}"
            );
        }
    }
}
