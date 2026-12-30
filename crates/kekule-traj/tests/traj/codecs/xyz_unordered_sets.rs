//! XYZ writing of unordered structure sets, one frame per geometry.

use std::sync::Arc;

use kekule::diagnostics::{
    DiagnosticKind, FormatError, FormatErrorDetail, GeometryField, UnrepresentablePolicy,
    WriteOmission, WriteReport,
};
use kekule::math::{PeriodicCell, Vector3};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::structure::{StructureSet, Velocities};
use kekule::units::Area;
use kekule::units::Time;
use kekule::xyz::XyzWriteOptions;
use kekule_traj::io::xyz::XyzWriter;
use kekule_traj::io::TrajectoryWriteOptions;
use kekule_traj::TrajectoryWriter;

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

/// The three unordered geometries `kekule::xyz` interprets from [`WATERS`].
fn waters() -> StructureSet {
    kekule::xyz::parse_str(WATERS, Default::default())
        .unwrap()
        .interpret_structure_set(Default::default())
        .unwrap()
        .into_structure_set()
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

/// Writes `set` and returns the text and report.
fn write(
    set: &StructureSet,
    options: XyzWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    kekule::xyz::write(set, options)
}

/// Asserts that writing `set` with `options` fails before any byte for
/// `field`, in the 1-based record of its geometry if it has one, and
/// returns the error.
fn assert_rejects(
    set: &StructureSet,
    options: XyzWriteOptions,
    field: GeometryField,
    record: Option<usize>,
) -> FormatError {
    let mut written = Vec::new();
    let error = kekule::xyz::write_to(&mut written, set, options).unwrap_err();
    assert_eq!(failure(error.clone()), refused(field, record));
    assert!(written.is_empty());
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
    let read = kekule::xyz::parse_str(&text, Default::default())
        .unwrap()
        .interpret_structure_set(Default::default())
        .unwrap()
        .into_structure_set();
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
    assert_rejects(&set, options(), GeometryField::Cell, Some(2));
    // A cell is not geometry metadata.
    assert_rejects(&set, omit(), GeometryField::Cell, Some(2));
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
    let mut written = writer.finish().unwrap();
    let report = kekule::xyz::write_to(
        &mut written,
        &set,
        XyzWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            ..options()
        },
    )
    .unwrap();
    assert_eq!(
        report.omissions,
        [BONDS, WriteOmission::Cell { structures: 2 }]
    );
    assert_eq!(written.iter().filter(|&&b| b == b'\n').count(), 20);
}

#[test]
fn occupancies_and_b_factors_are_always_omitted_with_a_report() {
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
    let (text, report) = write(&set, options()).unwrap();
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

    // The set's own properties fail once for the set, or are omitted from
    // every geometry.
    let mut set = waters();
    set.properties_mut().insert(key(), value()).unwrap();
    assert_rejects(&set, options(), GeometryField::SetProperties, None);
    assert_rejects(&set, omit(), GeometryField::SetProperties, None);
    let (text, report) = write(&set, omit_properties()).unwrap();
    assert_eq!(text, plain());
    assert_eq!(
        report.omissions,
        [BONDS, state_omission(GeometryField::SetProperties, 3)]
    );

    let mut set = waters();
    set.get_mut(1)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(key(), value())
        .unwrap();
    // A geometry's own values are refused at the first geometry with them.
    assert_rejects(&set, options(), GeometryField::Properties, Some(2));
    let (text, report) = write(&set, omit_properties()).unwrap();
    assert_eq!(text, plain());
    assert_eq!(
        report.omissions,
        [BONDS, state_omission(GeometryField::Properties, 1)]
    );
}

#[test]
fn empty_sets_are_rejected() {
    let empty = StructureSet::new(waters().shared_topology());
    let mut written = Vec::new();
    let error = kekule::xyz::write_to(&mut written, &empty, options()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.to_string(),
        "Cannot write the XYZ output. The structure set has no geometries."
    );
    assert!(written.is_empty());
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

/// The error's kind, refused field, and record.
fn failure(error: FormatError) -> (DiagnosticKind, Option<GeometryField>, Option<usize>) {
    let field = match error.detail() {
        Some(FormatErrorDetail::UnrepresentableState(field)) => Some(*field),
        _ => None,
    };
    (error.kind(), field, error.record())
}

/// The failure for `field`, in `record`.
fn refused(
    field: GeometryField,
    record: Option<usize>,
) -> (DiagnosticKind, Option<GeometryField>, Option<usize>) {
    (DiagnosticKind::Unsupported, Some(field), record)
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

        // Occupancies are always dropped and reported, never refused.
        let (text, report) = write(&occupied, options()).unwrap();
        assert_eq!(text, plain);
        assert_eq!(
            report.omissions,
            [BONDS, WriteOmission::Occupancies { structures: 1 }]
        );

        // A geometry's own values are refused under either policy, at the
        // first geometry with them.
        assert_eq!(
            failure(write(&labelled, options()).unwrap_err()),
            refused(GeometryField::Properties, Some(2))
        );

        // A cell is refused or dropped by the cell policy.
        let written = write(&boxed, options());
        match policy {
            UnrepresentablePolicy::Fail => assert_eq!(
                failure(written.unwrap_err()),
                refused(GeometryField::Cell, Some(2))
            ),
            _ => {
                let (text, report) = written.unwrap();
                assert_eq!(text, plain);
                assert_eq!(
                    report.omissions,
                    [BONDS, WriteOmission::Cell { structures: 1 }]
                );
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
    assert_rejects(&timed, options(), GeometryField::Time, Some(1));
    let (text, report) = write(&timed, omit()).unwrap();
    assert_eq!(text, plain);
    assert_eq!(
        report.omissions,
        [BONDS, state_omission(GeometryField::Time, 3)]
    );

    // Velocities on one geometry.
    let moving = with_velocities(waters(), 1);
    assert_rejects(&moving, options(), GeometryField::Velocities, Some(2));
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
