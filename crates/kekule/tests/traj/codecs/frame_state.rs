//! Frame state a codec cannot carry, occupancies and B-factors among it,
//! omitted and reported under the `geometry_metadata` policies, frames without
//! a time or step numbered for
//! XTC and TRR under `FrameTimingPolicy::Number`, and frames numbered on the
//! DCD step sequence under `FrameTimingPolicy::Number`.

use std::io::Cursor;
use std::sync::{Arc, OnceLock};

use kekule::diagnostics::{GeometryField, UnrepresentablePolicy, WriteOmission, WriteReport};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule::structure::{Forces, Order, OrderPlace, Positions, StructureSet, TimeAxis, Velocities};
use kekule::topology::Topology;
use kekule::traj::io::dcd::{DcdReadOptions, DcdReader, DcdTimePolicy, DcdWriteOptions, DcdWriter};
use kekule::traj::io::trr::{
    TrrLambdaPolicy, TrrReadOptions, TrrReader, TrrWriteOptions, TrrWriter, TRR_LAMBDA_PROPERTY,
};
use kekule::traj::io::xtc::{XtcReadOptions, XtcReader, XtcWriteOptions, XtcWriter};
use kekule::traj::io::xyz::XyzWriter;
use kekule::traj::io::{
    write_structure_set_to, FrameTimingPolicy, TrajectoryWriteOptions, ZeroBoxPolicy,
};
use kekule::traj::{
    FrameView, TrajectoryFormat, TrajectoryIoErrorKind, TrajectoryIoOperation, TrajectoryWriter,
};
use kekule::units::{
    Quantity, ANGSTROM, CANONICAL_FORCE_UNIT, CANONICAL_VELOCITY_UNIT, DIMENSIONLESS, NANOMETER,
    PICOSECOND, SQUARE_ANGSTROM,
};
use kekule::xyz::XyzWriteOptions;

use crate::support;
use support::{codec_error, read_all, seen, Frame};

const OMIT: UnrepresentablePolicy = UnrepresentablePolicy::Omit;

/// One topology for every writer and frame, whose layouts must agree.
fn shared_topology() -> &'static Arc<Topology> {
    static TOPOLOGY: OnceLock<Arc<Topology>> = OnceLock::new();
    TOPOLOGY.get_or_init(|| support::topology(&["C", "H", "O"], &[(0, 1), (0, 2)]))
}

fn topology() -> Arc<Topology> {
    Arc::clone(shared_topology())
}

/// `frame` as a writer takes it.
fn view(frame: &Frame) -> FrameView<'_> {
    frame.view(shared_topology())
}

/// Frame `index` with positions only.
fn bare_frame(index: usize) -> Frame {
    let shift = index as f64;
    Frame::new(
        Positions::new(Quantity::new(
            [
                Point3::new(shift, 1.0, 2.0),
                Point3::new(3.0, 4.0 + shift, 5.0),
                Point3::new(6.0, 7.0, 8.0 + shift),
            ],
            ANGSTROM,
        ))
        .unwrap(),
    )
}

fn set_velocities(frame: &mut Frame) {
    frame
        .set_velocities(Some(
            Velocities::new(Quantity::new(
                [Vector3::new(1.0, 2.0, 3.0); 3],
                CANONICAL_VELOCITY_UNIT,
            ))
            .unwrap(),
        ))
        .unwrap();
}

fn set_forces(frame: &mut Frame) {
    frame
        .set_forces(Some(
            Forces::new(Quantity::new(
                [Vector3::new(4.0, 5.0, 6.0); 3],
                CANONICAL_FORCE_UNIT,
            ))
            .unwrap(),
        ))
        .unwrap();
}

/// Gives every frame atom, bond, and frame properties.
fn with_properties(mut frames: Vec<Frame>) -> Vec<Frame> {
    for frame in &mut frames {
        let mut properties = frame.properties_mut();
        properties
            .owner_mut()
            .insert(PropertyKey::new("frame").unwrap(), PropertyValue::Int(7))
            .unwrap();
        properties
            .atoms_mut()
            .insert(
                PropertyKey::new("atom").unwrap(),
                PropertyColumn::Int(vec![Some(1), Some(2), Some(3)]),
            )
            .unwrap();
        properties
            .bonds_mut()
            .insert(
                PropertyKey::new("bond").unwrap(),
                PropertyColumn::Int(vec![Some(4), None]),
            )
            .unwrap();
    }
    frames
}

/// Frames bound to the topology, written one by one with whatever times
/// and steps each has.
fn trajectory(frames: impl IntoIterator<Item = Frame>) -> Vec<Frame> {
    frames
        .into_iter()
        .map(|frame| frame.bound(shared_topology()))
        .collect()
}

fn time(picoseconds: f64) -> Option<Quantity<f64>> {
    Some(Quantity::new(picoseconds, PICOSECOND))
}

fn xtc_cell() -> PeriodicCell {
    PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER),
        [true; 3],
    )
    .unwrap()
}

fn omitted(field: GeometryField, geometries: usize) -> WriteOmission {
    WriteOmission::GeometryState { field, geometries }
}

/// Writes every frame of `frames` with `writer` and returns its stream and
/// report.
fn write_all<W: TrajectoryWriter>(
    mut writer: W,
    frames: &[Frame],
    finish: impl FnOnce(W) -> (Vec<u8>, WriteReport),
) -> (Vec<u8>, WriteReport) {
    for frame in frames {
        writer.write_frame(view(frame)).unwrap();
    }
    finish(writer)
}

fn xyz(options: XyzWriteOptions, frames: &[Frame]) -> (Vec<u8>, WriteReport) {
    let writer = XyzWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::from(options).with_source_label("state.xyz"),
    )
    .unwrap();
    write_all(writer, frames, |writer| {
        let report = writer.report().clone();
        (writer.finish().unwrap(), report)
    })
}

fn dcd(options: DcdWriteOptions, frames: &[Frame]) -> (Vec<u8>, WriteReport) {
    let writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        topology(),
        TrajectoryWriteOptions::from(options).with_source_label("state.dcd"),
    )
    .unwrap();
    write_all(writer, frames, |writer| {
        let report = writer.report().clone();
        (writer.finish().unwrap().into_inner(), report)
    })
}

fn trr(options: TrrWriteOptions, frames: &[Frame]) -> (Vec<u8>, WriteReport) {
    let writer = TrrWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::from(options).with_source_label("state.trr"),
    )
    .unwrap();
    write_all(writer, frames, |writer| {
        let report = writer.report().clone();
        (writer.finish().unwrap(), report)
    })
}

fn xtc(options: XtcWriteOptions, frames: &[Frame]) -> (Vec<u8>, WriteReport) {
    let writer = XtcWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::from(options).with_source_label("state.xtc"),
    )
    .unwrap();
    write_all(writer, frames, |writer| {
        let report = writer.report().clone();
        (writer.finish().unwrap(), report)
    })
}

/// Two frames as `base` makes them, and the same frames with `extra` state
/// and properties.
fn plain_and_rich(
    base: impl Fn(usize) -> Frame,
    extra: impl Fn(&mut Frame),
) -> (Vec<Frame>, Vec<Frame>) {
    let plain = trajectory((0..2).map(&base));
    let rich = with_properties(trajectory((0..2).map(|index| {
        let mut frame = base(index);
        extra(&mut frame);
        frame
    })));
    (plain, rich)
}

#[test]
fn xyz_omits_and_reports_every_frame_state_it_cannot_carry() {
    let (plain, rich) = plain_and_rich(bare_frame, |frame| {
        set_velocities(frame);
        set_forces(frame);
        frame.set_time(time(1.0)).unwrap();
        frame.set_step(Some(10));
    });
    let (expected, topology_report) = xyz(XyzWriteOptions::default(), &plain);
    let (bytes, report) = xyz(
        XyzWriteOptions::default()
            .with_geometry_metadata(OMIT)
            .with_properties(OMIT),
        &rich,
    );
    assert_eq!(bytes, expected);
    // The order of every writer's check: time and step before velocities.
    let state = [
        GeometryField::Time,
        GeometryField::Step,
        GeometryField::Velocities,
        GeometryField::Forces,
        GeometryField::AtomProperties,
        GeometryField::BondProperties,
        GeometryField::Properties,
    ]
    .map(|field| omitted(field, 2));
    let expected_report: WriteReport = topology_report
        .omissions()
        .iter()
        .copied()
        .chain(state)
        .collect();
    assert_eq!(report, expected_report);
    assert_ne!(report, topology_report);

    let writer = XyzWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::new(TrajectoryFormat::Xyz).with_source_label("state.xyz"),
    );
    assert_eq!(
        writer.unwrap().write_frame(view(&rich[0])).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::UnsupportedField,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xyz,
            "state.xyz",
            Some(0),
            "XYZ cannot store the time.",
        )
        .with_field(GeometryField::Time))
    );
}

#[test]
fn dcd_omits_and_reports_times_under_the_absent_policy_and_frame_state() {
    let stepped = |index: usize| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(index as u64));
        frame
    };
    let (plain, rich) = plain_and_rich(stepped, |frame| {
        set_velocities(frame);
        set_forces(frame);
        frame.set_time(time(0.5)).unwrap();
    });
    let (expected, plain_report) = dcd(DcdWriteOptions::default(), &plain);
    assert!(plain_report.is_empty());
    let (bytes, report) = dcd(
        DcdWriteOptions::default()
            .with_geometry_metadata(OMIT)
            .with_properties(OMIT),
        &rich,
    );
    assert_eq!(bytes, expected);
    let expected_report: WriteReport = [
        GeometryField::Time,
        GeometryField::Velocities,
        GeometryField::Forces,
        GeometryField::AtomProperties,
        GeometryField::BondProperties,
        GeometryField::Properties,
    ]
    .map(|field| omitted(field, 2))
    .into_iter()
    .collect();
    assert_eq!(report, expected_report);

    // A frame time alone, as frames read from XTC have.
    let timed = trajectory((0..2).map(|index| {
        let mut frame = stepped(index);
        frame.set_time(time(0.5)).unwrap();
        frame
    }));
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        topology(),
        TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("state.dcd"),
    )
    .unwrap();
    assert_eq!(
        writer.write_frame(view(&timed[0])).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::UnsupportedField,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "state.dcd",
            Some(0),
            "DCD cannot store the time.",
        )
        .with_field(GeometryField::Time))
    );
    let (bytes, report) = dcd(
        DcdWriteOptions::default().with_geometry_metadata(OMIT),
        &timed,
    );
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), [omitted(GeometryField::Time, 2)]);
}

#[test]
fn dcd_without_unit_cells_omits_and_reports_cells_under_the_cell_policy() {
    let stepped = |index: usize| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(index as u64));
        frame
    };
    let plain = trajectory((0..2).map(stepped));
    let boxed = trajectory((0..2).map(|index| {
        let mut frame = stepped(index);
        frame.set_cell(Some(xtc_cell()));
        frame
    }));
    let (expected, _) = dcd(DcdWriteOptions::default(), &plain);

    // By default a frame with a cell fails without unit cells.
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        topology(),
        TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("state.dcd"),
    )
    .unwrap();
    assert_eq!(
        writer.write_frame(view(&boxed[0])).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::UnsupportedField,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "state.dcd",
            Some(0),
            "DCD cannot store the periodic cell.",
        )
        .with_field(GeometryField::Cell))
    );

    // Omitting it writes the frames as without a cell.
    let (bytes, report) = dcd(DcdWriteOptions::default().with_cell(OMIT), &boxed);
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), [WriteOmission::Cell { structures: 2 }]);

    // With unit cells, every frame needs one, whatever the policy.
    let unit_cells = DcdWriteOptions::default().with_unit_cells(true);
    let (_, report) = dcd(unit_cells, &boxed);
    assert!(report.is_empty());
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        topology(),
        TrajectoryWriteOptions::from(unit_cells.with_cell(OMIT)).with_source_label("state.dcd"),
    )
    .unwrap();
    assert_eq!(
        writer.write_frame(view(&plain[0])).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "state.dcd",
            None,
            "The frame has no periodic cell. The header's unit-cell flag needs one.",
        ))
    );
}

#[test]
fn xtc_omits_and_reports_velocities_forces_and_properties() {
    let timed = |index: usize| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(index as u64));
        frame.set_time(time(index as f64)).unwrap();
        frame.set_cell(Some(xtc_cell()));
        frame
    };
    let (plain, rich) = plain_and_rich(timed, |frame| {
        set_velocities(frame);
        set_forces(frame);
    });
    let (expected, plain_report) = xtc(XtcWriteOptions::default(), &plain);
    assert!(plain_report.is_empty());
    let (bytes, report) = xtc(
        XtcWriteOptions::default()
            .with_geometry_metadata(OMIT)
            .with_properties(OMIT),
        &rich,
    );
    assert_eq!(bytes, expected);
    let expected_report: WriteReport = [
        GeometryField::Velocities,
        GeometryField::Forces,
        GeometryField::AtomProperties,
        GeometryField::BondProperties,
        GeometryField::Properties,
    ]
    .map(|field| omitted(field, 2))
    .into_iter()
    .collect();
    assert_eq!(report, expected_report);

    // Omitting one kind of frame state never omits the other.
    for (options, field) in [
        (
            XtcWriteOptions::default().with_geometry_metadata(OMIT),
            GeometryField::AtomProperties,
        ),
        (
            XtcWriteOptions::default().with_properties(OMIT),
            GeometryField::Velocities,
        ),
    ] {
        let mut writer = XtcWriter::new(
            Vec::new(),
            topology(),
            TrajectoryWriteOptions::from(options).with_source_label("state.xtc"),
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(view(&rich[0])).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::UnsupportedField,
                TrajectoryIoOperation::WriteFrame,
                TrajectoryFormat::Xtc,
                "state.xtc",
                Some(0),
                &format!("XTC cannot store the {field}."),
            )
            .with_field(field))
        );
    }
}

#[test]
fn xtc_writes_a_placed_cell_from_the_coordinate_origin_and_reports_it() {
    let boxed = |index: usize| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(index as u64));
        frame.set_time(time(index as f64)).unwrap();
        frame.set_cell(Some(xtc_cell()));
        frame
    };
    let plain = trajectory((0..2).map(boxed));
    let placed = trajectory((0..2).map(|index| {
        let mut frame = boxed(index);
        let origin = Quantity::new(Point3::new(1.5, -0.5, 2.0), NANOMETER);
        frame.set_cell(Some(xtc_cell().with_origin(origin).unwrap()));
        frame
    }));
    let (expected, report) = xtc(XtcWriteOptions::default(), &plain);
    assert!(report.is_empty());
    let (bytes, report) = xtc(XtcWriteOptions::default(), &placed);
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), [omitted(GeometryField::CellOrigin, 2)]);
}

#[test]
fn trr_omits_properties_but_keeps_its_lambda() {
    let timed = |index: usize| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(index as u64));
        frame.set_time(time(index as f64)).unwrap();
        frame
    };
    let lambda = |frame: &mut Frame| {
        frame
            .properties_mut()
            .owner_mut()
            .insert(
                PropertyKey::new(TRR_LAMBDA_PROPERTY).unwrap(),
                PropertyValue::Real {
                    value: 0.25,
                    unit: DIMENSIONLESS,
                },
            )
            .unwrap();
    };
    let with_lambda = |index: usize| {
        let mut frame = timed(index);
        lambda(&mut frame);
        frame
    };
    let (plain, rich) = plain_and_rich(with_lambda, |_| {});

    let (expected, _) = trr(TrrWriteOptions::default(), &plain);
    let (bytes, report) = trr(TrrWriteOptions::default().with_properties(OMIT), &rich);
    assert_eq!(bytes, expected);
    let expected_report: WriteReport = [
        GeometryField::AtomProperties,
        GeometryField::BondProperties,
        GeometryField::Properties,
    ]
    .map(|field| omitted(field, 2))
    .into_iter()
    .collect();
    assert_eq!(report, expected_report);
    let read = read_all(
        &mut TrrReader::new(Cursor::new(bytes), topology(), TrrReadOptions::default()).unwrap(),
    );
    assert_eq!(read[1].properties(), plain[1].properties());

    // The lambda policy's own requirements are never omitted, and
    // RequireZero leaves out every frame property.
    let (_, without_lambda) = plain_and_rich(timed, |_| {});
    let mut writer = TrrWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::from(TrrWriteOptions::default().with_properties(OMIT))
            .with_source_label("state.trr"),
    )
    .unwrap();
    assert_eq!(
        writer.write_frame(view(&without_lambda[0])).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Trr,
            "state.trr",
            None,
            "The lambda policy names a property other than gromacs.trr.lambda.",
        ))
    );
    let zero = TrrWriteOptions::default().with_lambda_policy(TrrLambdaPolicy::RequireZero);
    let (expected, _) = trr(zero, &trajectory((0..2).map(timed)));
    let (bytes, report) = trr(zero.with_properties(OMIT), &rich);
    assert_eq!(bytes, expected);
    assert_eq!(report, expected_report);
}

#[test]
fn xtc_and_trr_number_frames_without_a_time_or_step() {
    let interval = Quantity::new(2.0, PICOSECOND);
    let numbered = FrameTimingPolicy::Number;
    // Frames as read from XYZ, and one with a step of its own as read from
    // DCD, which keeps it.
    let unnumbered = trajectory((0..3).map(|index| {
        let mut frame = bare_frame(index);
        if index == 2 {
            frame.set_step(Some(500));
        }
        frame
    }));
    let explicit = trajectory((0..3).map(|index| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(if index == 2 { 500 } else { index as u64 }));
        frame.set_time(time(2.0 * index as f64)).unwrap();
        frame
    }));

    let xtc_options = XtcWriteOptions::default().with_zero_box(ZeroBoxPolicy::NoCell);
    let (expected, _) = xtc(xtc_options, &explicit);
    let numbered_xtc = xtc_options
        .with_frame_timing(numbered)
        .with_frame_interval(interval)
        .unwrap();
    let (bytes, report) = xtc(numbered_xtc, &unnumbered);
    assert_eq!(bytes, expected);
    assert!(report.is_empty());
    let read = read_all(
        &mut XtcReader::new(
            Cursor::new(bytes),
            topology(),
            XtcReadOptions::default().with_zero_box(ZeroBoxPolicy::NoCell),
        )
        .unwrap(),
    );
    let timing = read
        .iter()
        .map(|frame| {
            (
                frame.step(),
                frame.time().unwrap().value_in(PICOSECOND).unwrap(),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(timing, [(Some(0), 0.0), (Some(1), 2.0), (Some(500), 4.0)]);

    let trr_options = TrrWriteOptions::default().with_lambda_policy(TrrLambdaPolicy::RequireZero);
    let (expected, _) = trr(trr_options, &explicit);
    let numbered_trr = trr_options
        .with_frame_timing(numbered)
        .with_frame_interval(interval)
        .unwrap();
    let (bytes, _) = trr(numbered_trr, &unnumbered);
    assert_eq!(bytes, expected);

    // By default such frames still fail.
    let mut writer = XtcWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::from(xtc_options).with_source_label("state.xtc"),
    )
    .unwrap();
    assert_eq!(
        writer.write_frame(view(&unnumbered[0])).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xtc,
            "state.xtc",
            None,
            "The frame has no step. XTC frames need one.",
        ))
    );
}

#[test]
fn dcd_numbers_frames_on_the_step_sequence() {
    let numbered = DcdWriteOptions::default()
        .with_step_sequence(100, 10)
        .unwrap()
        .with_frame_timing(FrameTimingPolicy::Number);
    let stepped = |steps: [u64; 3]| {
        trajectory((0..3).map(|index| {
            let mut frame = bare_frame(index);
            frame.set_step(Some(steps[index]));
            frame
        }))
    };
    let on_sequence = stepped([100, 110, 120]);
    let (expected, report) = dcd(
        numbered.with_frame_timing(FrameTimingPolicy::Require),
        &on_sequence,
    );
    assert!(report.is_empty());

    // Frames whose own steps are on the sequence write as read.
    let (bytes, report) = dcd(numbered, &on_sequence);
    assert_eq!(bytes, expected);
    assert!(report.is_empty());

    // Frames as read from XYZ, without steps, are given the sequence's.
    let unstepped = trajectory((0..3).map(bare_frame));
    let (bytes, report) = dcd(numbered, &unstepped);
    assert_eq!(bytes, expected);
    assert!(report.is_empty());

    // A stride of another trajectory, off the sequence but for its first
    // frame, has the other steps replaced and reported.
    let (bytes, report) = dcd(numbered, &stepped([100, 120, 140]));
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), [omitted(GeometryField::Step, 2)]);
    let read = read_all(
        &mut DcdReader::new(Cursor::new(bytes), topology(), DcdReadOptions::default()).unwrap(),
    );
    let steps = read.iter().map(Frame::step).collect::<Vec<_>>();
    assert_eq!(steps, [Some(100), Some(110), Some(120)]);

    // By default such frames still fail.
    let options = numbered.with_frame_timing(FrameTimingPolicy::Require);
    for frame in [unstepped[0].clone(), stepped([90, 110, 120])[0].clone()] {
        let mut writer = DcdWriter::new(
            Cursor::new(Vec::new()),
            topology(),
            TrajectoryWriteOptions::from(options).with_source_label("state.dcd"),
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(view(&frame)).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::InconsistentMetadata,
                TrajectoryIoOperation::WriteFrame,
                TrajectoryFormat::Dcd,
                "state.dcd",
                None,
                "The frame's step is not 100, the next step of the header's sequence.",
            ))
        );
    }
}

#[test]
fn dcd_numbering_times_frames_with_the_header_delta() {
    let time_policy = DcdTimePolicy::HeaderDelta { unit: PICOSECOND };
    let options = DcdWriteOptions::default()
        .with_step_sequence(0, 5)
        .unwrap()
        .with_header_delta(Quantity::new(0.5, PICOSECOND), time_policy)
        .unwrap();
    let numbered = options.with_frame_timing(FrameTimingPolicy::Number);
    let timed = |times: [Option<f64>; 3], steps: [Option<u64>; 3]| {
        trajectory((0..3).map(|index| {
            let mut frame = bare_frame(index);
            frame.set_step(steps[index]);
            frame.set_time(times[index].and_then(time)).unwrap();
            frame
        }))
    };
    let explicit = timed(
        [Some(0.0), Some(2.5), Some(5.0)],
        [Some(0), Some(5), Some(10)],
    );
    let (expected, report) = dcd(options, &explicit);
    assert!(report.is_empty());
    let (bytes, report) = dcd(numbered, &explicit);
    assert_eq!(bytes, expected);
    assert!(report.is_empty());

    // Frames without times or steps are given step × DELTA.
    let (bytes, report) = dcd(numbered, &timed([None; 3], [None; 3]));
    assert_eq!(bytes, expected);
    assert!(report.is_empty());

    // Frames with times of their own, as read from XTC with another
    // timestep, have their times and steps replaced.
    let (bytes, report) = dcd(
        numbered,
        &timed(
            [Some(0.0), Some(2.0), Some(4.0)],
            [Some(0), Some(1), Some(2)],
        ),
    );
    assert_eq!(bytes, expected);
    let expected_report: WriteReport = [
        omitted(GeometryField::Step, 2),
        omitted(GeometryField::Time, 2),
    ]
    .into_iter()
    .collect();
    assert_eq!(report, expected_report);
    let read = read_all(
        &mut DcdReader::new(
            Cursor::new(bytes),
            topology(),
            DcdReadOptions::default()
                .with_time_policy(time_policy)
                .unwrap(),
        )
        .unwrap(),
    );
    let timing = read
        .iter()
        .map(|frame| {
            (
                frame.step(),
                frame.time().unwrap().value_in(PICOSECOND).unwrap(),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(timing, [(Some(0), 0.0), (Some(5), 2.5), (Some(10), 5.0)]);

    // By default a frame on the sequence without a time still fails.
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        topology(),
        TrajectoryWriteOptions::from(options).with_source_label("state.dcd"),
    )
    .unwrap();
    assert_eq!(
        writer
            .write_frame(view(&timed([None; 3], [Some(0), Some(5), Some(10)])[0]))
            .map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "state.dcd",
            None,
            "The frame has no time. The header's time policy needs one.",
        ))
    );
}

#[test]
fn frame_numbering_needs_a_finite_nonnegative_time_interval() {
    for interval in [
        Quantity::new(1.0, NANOMETER),
        Quantity::new(-1.0, PICOSECOND),
        Quantity::new(f64::NAN, PICOSECOND),
        Quantity::new(f64::INFINITY, PICOSECOND),
    ] {
        let detail = |format| {
            codec_error(
                TrajectoryIoErrorKind::InconsistentMetadata,
                TrajectoryIoOperation::Open,
                format,
                &format!("{format} writer options"),
                None,
                &format!("The {format} frame interval is not a finite, nonnegative time."),
            )
        };
        assert_eq!(
            XtcWriteOptions::default()
                .with_frame_interval(interval)
                .map(|_| ())
                .map_err(seen),
            Err(detail(TrajectoryFormat::Xtc)),
            "{interval:?}"
        );
        assert_eq!(
            TrrWriteOptions::default()
                .with_frame_interval(interval)
                .map(|_| ())
                .map_err(seen),
            Err(detail(TrajectoryFormat::Trr)),
            "{interval:?}"
        );
    }
    let zero = Quantity::new(0.0, PICOSECOND);
    let xtc = XtcWriteOptions::default()
        .with_frame_timing(FrameTimingPolicy::Number)
        .with_frame_interval(zero)
        .unwrap();
    assert!(XtcWriter::new(
        Vec::new(),
        topology(),
        TrajectoryWriteOptions::from(xtc).with_source_label("state")
    )
    .is_ok());
}

fn set_occupancies(frame: &mut Frame) {
    frame
        .set_occupancies(Some(vec![Some(0.5), None, Some(1.0)]))
        .unwrap();
}

fn set_b_factors(frame: &mut Frame) {
    frame
        .set_b_factors(Some(Quantity::new(
            vec![Some(20.0), None, None],
            SQUARE_ANGSTROM,
        )))
        .unwrap();
}

/// The frames `base` makes, the same frames with occupancies and
/// B-factors, and the same frames with B-factors alone.
fn plain_and_sited(base: impl Fn(usize) -> Frame) -> [Vec<Frame>; 3] {
    let with = |extra: fn(&mut Frame)| {
        trajectory((0..2).map(|index| {
            let mut frame = base(index);
            extra(&mut frame);
            frame
        }))
    };
    [
        with(|_| {}),
        with(|frame| {
            set_occupancies(frame);
            set_b_factors(frame);
        }),
        with(set_b_factors),
    ]
}

/// The error of a writer refusing `field` in the first frame.
fn refused(format: TrajectoryFormat, label: &str, field: GeometryField) -> support::SeenError {
    codec_error(
        TrajectoryIoErrorKind::UnsupportedField,
        TrajectoryIoOperation::WriteFrame,
        format,
        label,
        Some(0),
        &format!("{format} cannot store the {field}."),
    )
    .with_field(field)
}

/// Occupancies and B-factors, which no trajectory format stores, follow
/// each codec's `geometry_metadata` policy: a frame with them fails to write
/// by default, and omitting them writes the plain frame's bytes and reports
/// them. No codec writes them silently.
#[test]
fn every_codec_refuses_occupancies_and_b_factors_or_reports_them() {
    let sites = [
        WriteOmission::Occupancies { structures: 2 },
        WriteOmission::BFactors { structures: 2 },
    ];
    let first = |frames: &[Frame]| -> Frame { frames[0].clone() };

    // XYZ
    let [plain, sited, b_only] = plain_and_sited(bare_frame);
    let (expected, plain_report) = xyz(XyzWriteOptions::default(), &plain);
    let (bytes, report) = xyz(
        XyzWriteOptions::default().with_geometry_metadata(OMIT),
        &sited,
    );
    assert_eq!(bytes, expected);
    let expected_report: WriteReport = plain_report
        .omissions()
        .iter()
        .copied()
        .chain(sites)
        .collect();
    assert_eq!(report, expected_report);
    for (frames, field) in [
        (&sited, GeometryField::Occupancies),
        (&b_only, GeometryField::BFactors),
    ] {
        let mut writer = XyzWriter::new(
            Vec::new(),
            topology(),
            TrajectoryWriteOptions::new(TrajectoryFormat::Xyz).with_source_label("state.xyz"),
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(view(&first(frames))).map_err(seen),
            Err(refused(TrajectoryFormat::Xyz, "state.xyz", field))
        );
    }

    // DCD
    let stepped = |index: usize| {
        let mut frame = bare_frame(index);
        frame.set_step(Some(index as u64));
        frame
    };
    let [plain, sited, b_only] = plain_and_sited(stepped);
    let (expected, _) = dcd(DcdWriteOptions::default(), &plain);
    let (bytes, report) = dcd(
        DcdWriteOptions::default().with_geometry_metadata(OMIT),
        &sited,
    );
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), sites);
    for (frames, field) in [
        (&sited, GeometryField::Occupancies),
        (&b_only, GeometryField::BFactors),
    ] {
        let mut writer = DcdWriter::new(
            Cursor::new(Vec::new()),
            topology(),
            TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("state.dcd"),
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(view(&first(frames))).map_err(seen),
            Err(refused(TrajectoryFormat::Dcd, "state.dcd", field))
        );
    }

    // TRR
    let timed = |index: usize| {
        let mut frame = stepped(index);
        frame.set_time(time(index as f64)).unwrap();
        frame
    };
    let zero = TrrWriteOptions::default().with_lambda_policy(TrrLambdaPolicy::RequireZero);
    let [plain, sited, b_only] = plain_and_sited(timed);
    let (expected, _) = trr(zero, &plain);
    let (bytes, report) = trr(zero.with_geometry_metadata(OMIT), &sited);
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), sites);
    for (frames, field) in [
        (&sited, GeometryField::Occupancies),
        (&b_only, GeometryField::BFactors),
    ] {
        let mut writer = TrrWriter::new(
            Vec::new(),
            topology(),
            TrajectoryWriteOptions::from(zero).with_source_label("state.trr"),
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(view(&first(frames))).map_err(seen),
            Err(refused(TrajectoryFormat::Trr, "state.trr", field))
        );
    }

    // XTC
    let boxed = |index: usize| {
        let mut frame = timed(index);
        frame.set_cell(Some(xtc_cell()));
        frame
    };
    let [plain, sited, b_only] = plain_and_sited(boxed);
    let (expected, _) = xtc(XtcWriteOptions::default(), &plain);
    let (bytes, report) = xtc(
        XtcWriteOptions::default().with_geometry_metadata(OMIT),
        &sited,
    );
    assert_eq!(bytes, expected);
    assert_eq!(report.omissions(), sites);
    for (frames, field) in [
        (&sited, GeometryField::Occupancies),
        (&b_only, GeometryField::BFactors),
    ] {
        let mut writer = XtcWriter::new(
            Vec::new(),
            topology(),
            TrajectoryWriteOptions::new(TrajectoryFormat::Xtc).with_source_label("state.xtc"),
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(view(&first(frames))).map_err(seen),
            Err(refused(TrajectoryFormat::Xtc, "state.xtc", field))
        );
    }
}

/// Saving a structure set reports the occupancies and B-factors its codec
/// left out once, as the codec counted them, and refuses them by default.
#[test]
fn saved_structure_sets_report_occupancies_and_b_factors_once() {
    let mut set = StructureSet::new(topology());
    set.set_order(Some(Order::Time(
        TimeAxis::new(None, Some(Vec::new())).unwrap(),
    )))
    .unwrap();
    for index in 0..2 {
        let mut frame = bare_frame(index);
        set_occupancies(&mut frame);
        set_b_factors(&mut frame);
        let place = OrderPlace::Time {
            time: None,
            step: Some(index as u64),
        };
        set.push(frame.geometry, Some(place)).unwrap();
    }
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Dcd);
    let error =
        write_structure_set_to(&mut Cursor::new(Vec::new()), &set, options.clone()).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::UnsupportedField);
    assert_eq!(error.field(), Some(GeometryField::Occupancies));
    assert_eq!(error.frame(), Some(0));
    let report = write_structure_set_to(
        &mut Cursor::new(Vec::new()),
        &set,
        options.with_geometry_metadata(OMIT),
    )
    .unwrap();
    assert_eq!(
        report.omissions(),
        [
            WriteOmission::Occupancies { structures: 2 },
            WriteOmission::BFactors { structures: 2 },
        ]
    );
}
