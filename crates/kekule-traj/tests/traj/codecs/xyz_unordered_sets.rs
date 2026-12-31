//! XYZ writing of unordered structure sets, one frame per geometry.

use std::io::{Cursor, Seek, SeekFrom};
use std::sync::Arc;

use kekule::diagnostics::{GeometryField, UnrepresentablePolicy, WriteOmission, WriteReport};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyColumn, PropertyKey, PropertyUnit, PropertyValue};
use kekule::structure::{Positions, Structure, StructureSet, Velocities};
use kekule::units::Area;
use kekule::units::Time;
use kekule::xyz::{XyzFrameSelection, XyzReadOptions, XyzWriteOptions};
use kekule_traj::io::write_structure_set_to;
use kekule_traj::io::xyz::{XyzReader, XyzWriter};
use kekule_traj::io::TrajectoryWriteOptions;
use kekule_traj::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryWriter};

use crate::support::{self, Frame, FrameExt as _};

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
3
third
O 0.0 0.0 0.2
H 0.957 0.0 0.2
H -0.24 0.927 0.2
";

/// The frames of `text`, read against the topology `kekule::xyz` reads from
/// its first frame, as an unordered set.
fn read_set(text: &str) -> StructureSet {
    let first = kekule::xyz::read(
        text,
        &XyzReadOptions {
            frame: XyzFrameSelection::First,
            ..Default::default()
        },
    )
    .unwrap();
    let topology = first.structure.shared_topology();
    let mut reader = XyzReader::new(
        Cursor::new(text.as_bytes()),
        Arc::clone(&topology),
        kekule_traj::io::xyz::XyzReadOptions::default(),
    )
    .unwrap();
    let mut set = StructureSet::new(topology);
    for frame in support::read_all(&mut reader) {
        set.push(frame).unwrap();
    }
    set
}

/// The three unordered geometries of [`WATERS`].
fn waters() -> StructureSet {
    read_set(WATERS)
}

/// What any XYZ file of [`waters`] leaves out: the inferred bonds.
const BONDS: WriteOmission = WriteOmission::Bonds { bonds: 2 };

fn options() -> XyzWriteOptions {
    XyzWriteOptions {
        decimal_places: 3,
        comment: "sample".into(),
        ..Default::default()
    }
}

fn omit() -> XyzWriteOptions {
    XyzWriteOptions {
        geometry_metadata: UnrepresentablePolicy::Omit,
        ..options()
    }
}

/// Writes `set` as an XYZ stream and returns the text and report.
fn write(
    set: &StructureSet,
    options: XyzWriteOptions,
) -> Result<(String, WriteReport), TrajectoryIoError> {
    let mut stream = Cursor::new(Vec::new());
    let report = write_structure_set_to(&mut stream, set, TrajectoryWriteOptions::from(options))?;
    Ok((String::from_utf8(stream.into_inner()).unwrap(), report))
}

/// Asserts that writing `set` with `options` fails for `field`, at the
/// zero-based frame of its geometry if it has one, after writing the frames
/// before it as [`plain`] holds them, and returns the error.
fn assert_rejects(
    set: &StructureSet,
    options: XyzWriteOptions,
    field: GeometryField,
    frame: Option<usize>,
) -> TrajectoryIoError {
    let mut stream = Cursor::new(Vec::new());
    let error = write_structure_set_to(&mut stream, set, TrajectoryWriteOptions::from(options))
        .unwrap_err();
    assert_eq!(failure(&error), refused(field, frame));
    let lines = frame.map_or(0, |frame| frame * (2 + set.topology().atom_count()));
    let before = plain()
        .split_inclusive('\n')
        .take(lines)
        .collect::<String>();
    assert_eq!(String::from_utf8(stream.into_inner()).unwrap(), before);
    error
}

fn state_omission(field: GeometryField, geometries: usize) -> WriteOmission {
    WriteOmission::GeometryState { field, geometries }
}

/// The text of [`waters`] under [`options`].
fn plain() -> String {
    write(&waters(), options()).unwrap().0
}

#[test]
fn a_set_writes_one_frame_per_geometry_and_reads_back() {
    let set = waters();
    let (text, report) = write(&set, options()).unwrap();
    assert_eq!(report.omissions, [BONDS]);
    assert_eq!(
        text,
        "3\nsample\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n\
         3\nsample\nO 0.000 0.000 0.100\nH 0.957 0.000 0.100\nH -0.240 0.927 0.100\n\
         3\nsample\nO 0.000 0.000 0.200\nH 0.957 0.000 0.200\nH -0.240 0.927 0.200\n"
    );

    // Reading the file back gives the geometries without times or steps.
    let read = read_set(&text);
    assert_eq!(read.len(), set.len());
    assert!(read
        .geometries()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    for (written, read) in set.iter().zip(&read) {
        let written = written.positions().values();
        let read = read.positions().values();
        for (a, b) in written.iter().zip(read.iter()) {
            assert!((*a - *b).norm() < 1e-12);
        }
    }
}

fn cell() -> PeriodicCell {
    PeriodicCell::orthorhombic(Vector3::new(2.0, 2.0, 2.0), [true; 3]).unwrap()
}

#[test]
fn cells_are_rejected_or_omitted_with_a_report_as_for_frames() {
    let mut set = waters();
    set.get_mut(1).unwrap().set_cell(Some(cell()));
    set.get_mut(2).unwrap().set_cell(Some(cell()));
    assert_rejects(&set, options(), GeometryField::Cell, Some(1));
    // A cell is not geometry metadata.
    assert_rejects(&set, omit(), GeometryField::Cell, Some(1));
    let (text, report) = write(
        &set,
        XyzWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            ..options()
        },
    )
    .unwrap();
    assert_eq!(text, plain());
    assert_eq!(
        report.omissions,
        [BONDS, WriteOmission::Cell { structures: 2 }]
    );

    // Frames follow the same policy, and the report counts every frame and
    // geometry written.
    let topology = set.shared_topology();
    let frame = Frame::new(set.get(0).unwrap().positions().clone()).with_cell(cell());
    let mut writer = XyzWriter::new(
        Vec::new(),
        Arc::clone(&topology),
        None,
        TrajectoryWriteOptions {
            source_label: Some("f.xyz".into()),
            ..TrajectoryWriteOptions::from(options())
        },
    )
    .unwrap();
    let error = writer.write_frame(frame.view(&topology)).unwrap_err();
    assert_eq!(error.field(), Some(GeometryField::Cell));
    let mut writer = XyzWriter::new(
        Vec::new(),
        Arc::clone(&topology),
        None,
        TrajectoryWriteOptions {
            source_label: Some("f.xyz".into()),
            ..TrajectoryWriteOptions::from(XyzWriteOptions {
                cell: UnrepresentablePolicy::Omit,
                ..options()
            })
        },
    )
    .unwrap();
    writer.write_frame(frame.view(&topology)).unwrap();
    assert_eq!(
        writer.report().omissions,
        [BONDS, WriteOmission::Cell { structures: 1 }]
    );
    // A set written after the frames continues their stream.
    let mut written = Cursor::new(writer.finish().unwrap());
    written.seek(SeekFrom::End(0)).unwrap();
    let report = write_structure_set_to(
        &mut written,
        &set,
        TrajectoryWriteOptions::from(XyzWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            ..options()
        }),
    )
    .unwrap();
    assert_eq!(
        report.omissions,
        [BONDS, WriteOmission::Cell { structures: 2 }]
    );
    let written = written.into_inner();
    assert_eq!(written.iter().filter(|&&b| b == b'\n').count(), 20);
}

#[test]
fn occupancies_and_b_factors_follow_the_geometry_metadata_policy() {
    let mut set = waters();
    let mut geometry = set.get_mut(0).unwrap();
    geometry
        .set_occupancies(Some(vec![Some(1.0), Some(0.5), None]))
        .unwrap();
    geometry
        .set_b_factors(Some(
            vec![Some(10.0), None, None]
                .into_iter()
                .map(|b| b.map(|b| Area::from_angstrom2(b).as_nm2()))
                .collect(),
        ))
        .unwrap();
    set.get_mut(1)
        .unwrap()
        .set_occupancies(Some(vec![Some(1.0); 3]))
        .unwrap();
    // The occupancies of a trajectory frame are geometry metadata.
    assert_rejects(&set, options(), GeometryField::Occupancies, Some(0));
    let (text, report) = write(&set, omit()).unwrap();
    assert_eq!(text, plain());
    assert_eq!(
        report.omissions,
        [
            BONDS,
            WriteOmission::Occupancies { structures: 2 },
            WriteOmission::BFactors { structures: 1 },
        ]
    );
}

#[test]
fn properties_are_rejected_or_omitted_at_every_level() {
    let key = || PropertyKey::new("label").unwrap();
    let value = || PropertyValue::Bool(true);
    let omit_properties = || XyzWriteOptions {
        properties: UnrepresentablePolicy::Omit,
        ..options()
    };

    // The set's own properties, which no trajectory format stores, fail
    // under every policy before anything is written.
    let mut set = waters();
    set.properties_mut().insert(key(), value()).unwrap();
    assert_rejects(&set, options(), GeometryField::SetProperties, None);
    assert_rejects(&set, omit(), GeometryField::SetProperties, None);
    assert_rejects(&set, omit_properties(), GeometryField::SetProperties, None);

    let mut set = waters();
    set.get_mut(1)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(key(), value())
        .unwrap();
    // A geometry's own values are refused at the first geometry with them.
    assert_rejects(&set, options(), GeometryField::Properties, Some(1));
    let (text, report) = write(&set, omit_properties()).unwrap();
    assert_eq!(text, plain());
    assert_eq!(
        report.omissions,
        [BONDS, state_omission(GeometryField::Properties, 1)]
    );
}

/// Sets the own value `name` of each geometry of `set` to its row of
/// `column`.
fn insert_column(set: &mut StructureSet, name: &str, column: &PropertyColumn) {
    let key = PropertyKey::new(name).unwrap();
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

#[test]
fn own_geometry_properties_fail_at_their_frame_or_are_omitted_from_every_frame() {
    let topology = Arc::new(
        kekule::smiles::read("C", &Default::default())
            .unwrap()
            .topology,
    );
    let methane = |count: usize| {
        StructureSet::from_structures((0..count).map(|index| {
            let positions = Positions::from_angstrom([Point3::new(index as f64, 0.0, 0.0)]);
            Structure::new(Arc::clone(&topology), positions.unwrap()).unwrap()
        }))
        .unwrap()
    };
    // Geometry 0 alone has an own value.
    let properties = [state_omission(GeometryField::Properties, 1)];
    let (bare, bare_report) = write(&methane(2), XyzWriteOptions::default()).unwrap();
    let mut set = methane(2);
    insert_column(
        &mut set,
        "bias",
        &PropertyColumn::Real {
            unit: PropertyUnit::KilojoulePerMole,
            values: vec![Some(1.5), None],
        },
    );
    let error = write(&set, XyzWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write frame 0 of the XYZ trajectory \"xyz stream\". XYZ cannot store the \
         geometry properties."
    );
    assert_eq!(failure(&error), refused(GeometryField::Properties, Some(0)));
    let (text, report) = write(
        &set,
        XyzWriteOptions {
            properties: UnrepresentablePolicy::Omit,
            ..XyzWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(text, bare);
    assert_eq!(
        report.omissions,
        [bare_report.omissions.as_slice(), &properties[..]].concat()
    );

    // The writer names the last geometry when it alone has own values.
    let mut last = methane(2);
    insert_column(&mut last, "bias", &PropertyColumn::Int(vec![None, Some(2)]));
    let error = write(&last, XyzWriteOptions::default()).unwrap_err();
    assert_eq!(failure(&error), refused(GeometryField::Properties, Some(1)));
}

#[test]
fn empty_sets_are_rejected() {
    let empty = StructureSet::new(waters().shared_topology());
    let mut written = Cursor::new(Vec::new());
    let error = write_structure_set_to(
        &mut written,
        &empty,
        TrajectoryWriteOptions::from(options()),
    )
    .unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::InvalidFrame);
    assert_eq!(
        error.to_string(),
        "Cannot finish the XYZ trajectory \"xyz stream\". The XYZ trajectory has no frame. It \
         needs at least one."
    );
    assert!(written.into_inner().is_empty());
}

/// `set` with zero velocities on its geometry `index`.
fn with_velocities(mut set: StructureSet, index: usize) -> StructureSet {
    set.get_mut(index)
        .unwrap()
        .set_velocities(Some(
            Velocities::new(vec![Vector3::new(0.0, 0.0, 0.0); 3]).unwrap(),
        ))
        .unwrap();
    set
}

#[test]
fn geometry_state_rules_match_the_pdb_writer() {
    // The XYZ writer's geometry-state rules are kekule's PDB and mmCIF ones.
    // PDB omits the fixed implicit-hydrogen counts XYZ interpretation gives.
    let set = with_velocities(waters(), 1);
    let pdb = kekule::pdb::write(
        &set,
        kekule::pdb::PdbWriteOptions {
            geometry_metadata: UnrepresentablePolicy::Omit,
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            ..Default::default()
        },
    )
    .unwrap()
    .1;
    let (_, xyz) = write(&set, omit()).unwrap();
    let state = |report: &WriteReport| {
        report
            .omissions
            .iter()
            .copied()
            .filter(|omission| matches!(omission, WriteOmission::GeometryState { .. }))
            .collect::<Vec<_>>()
    };
    assert_eq!(state(&xyz), state(&pdb));
    assert_eq!(state(&xyz), [state_omission(GeometryField::Velocities, 1)]);
}

/// The error's kind, refused field, and frame.
fn failure(
    error: &TrajectoryIoError,
) -> (TrajectoryIoErrorKind, Option<GeometryField>, Option<usize>) {
    (error.kind(), error.field(), error.frame())
}

/// The failure for `field`, at `frame`.
fn refused(
    field: GeometryField,
    frame: Option<usize>,
) -> (TrajectoryIoErrorKind, Option<GeometryField>, Option<usize>) {
    (TrajectoryIoErrorKind::UnsupportedField, Some(field), frame)
}

#[test]
fn a_policy_changes_only_whether_what_xyz_cannot_store_is_dropped() {
    let mut boxed = waters();
    boxed.get_mut(1).unwrap().set_cell(Some(cell()));
    let mut occupied = waters();
    occupied
        .get_mut(0)
        .unwrap()
        .set_occupancies(Some(vec![Some(0.5), None, None]))
        .unwrap();
    let mut labelled = waters();
    labelled
        .get_mut(1)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("label").unwrap(),
            PropertyValue::Bool(true),
        )
        .unwrap();
    let plain = plain();
    for policy in [UnrepresentablePolicy::Fail, UnrepresentablePolicy::Omit] {
        let options = || XyzWriteOptions {
            geometry_metadata: policy,
            cell: policy,
            ..options()
        };

        // Positions and elements are all XYZ stores, under either policy.
        let (text, report) = write(&waters(), options()).unwrap();
        assert_eq!(text, plain);
        assert_eq!(report.omissions, [BONDS]);

        // A geometry's own values are refused under either policy, at the
        // first geometry with them.
        assert_eq!(
            failure(&write(&labelled, options()).unwrap_err()),
            refused(GeometryField::Properties, Some(1))
        );

        // Occupancies are refused or dropped by the geometry metadata
        // policy, and a cell by the cell policy.
        for (set, field, frame, omission) in [
            (
                &occupied,
                GeometryField::Occupancies,
                0,
                WriteOmission::Occupancies { structures: 1 },
            ),
            (
                &boxed,
                GeometryField::Cell,
                1,
                WriteOmission::Cell { structures: 1 },
            ),
        ] {
            let written = write(set, options());
            match policy {
                UnrepresentablePolicy::Fail => {
                    assert_eq!(failure(&written.unwrap_err()), refused(field, Some(frame)))
                }
                _ => {
                    let (text, report) = written.unwrap();
                    assert_eq!(text, plain);
                    assert_eq!(report.omissions, [BONDS, omission]);
                }
            }
        }
    }
}

#[test]
fn geometry_state_xyz_cannot_hold_is_rejected_or_omitted_with_a_report() {
    let plain = plain();

    // Geometries with times.
    let mut timed = waters();
    for index in 0..3 {
        timed
            .get_mut(index)
            .unwrap()
            .set_time(Some(Time::from_ps(index as f64)))
            .unwrap();
    }
    assert_rejects(&timed, options(), GeometryField::Time, Some(0));
    let (text, report) = write(&timed, omit()).unwrap();
    assert_eq!(text, plain);
    assert_eq!(
        report.omissions,
        [BONDS, state_omission(GeometryField::Time, 3)]
    );

    // Velocities on one geometry.
    let moving = with_velocities(waters(), 1);
    assert_rejects(&moving, options(), GeometryField::Velocities, Some(1));
    let (text, report) = write(&moving, omit()).unwrap();
    assert_eq!(text, plain);
    assert_eq!(
        report.omissions,
        [BONDS, state_omission(GeometryField::Velocities, 1)]
    );
}

#[test]
fn path_writers_report_the_cells_their_frames_omit() {
    let set = waters();
    let frames = set
        .iter()
        .map(|geometry| Frame::new(geometry.positions().clone()).with_cell(cell()));
    let frames = support::time_ordered(set.shared_topology(), frames);
    let path = std::env::temp_dir().join(format!("kekule-traj-{}-cells.xyz", std::process::id()));
    let saved = kekule_traj::io::write_structure_set(
        &path,
        &frames,
        kekule_traj::io::TrajectoryWriteOptions {
            xyz_options: XyzWriteOptions {
                cell: UnrepresentablePolicy::Omit,
                ..options()
            },
            ..Default::default()
        },
    );
    let _ = std::fs::remove_file(&path);
    assert_eq!(
        saved.unwrap().omissions,
        [BONDS, WriteOmission::Cell { structures: 3 }]
    );
}
