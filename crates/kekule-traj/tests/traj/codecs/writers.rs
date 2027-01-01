//! The failure contract every codec writer shares: a rejected frame writes
//! nothing, and a write cut off partway refuses every further frame and the
//! finish, so a corrupt stream is never extended or reported as complete.

use std::io::{Cursor, Seek, Write};
use std::sync::Arc;

use kekule::diagnostics::GeometryField;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::topology::Topology;
use kekule::units::{Length, Time};
use kekule_traj::io::dcd::{DcdWriteOptions, DcdWriter};
use kekule_traj::io::trr::{TrrLambdaPolicy, TrrWriteOptions, TrrWriter};
use kekule_traj::io::xtc::XtcWriter;
use kekule_traj::io::xyz::XyzWriter;
use kekule_traj::io::TrajectoryWriteOptions;
use kekule_traj::{
    TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation,
    TrajectoryWriter,
};

use crate::support;
use crate::support::FrameExt as _;
use kekule::structure::Geometry;
use kekule::structure::Positions;
use support::{codec_error, seen, ByteBudgetSink};

const CODECS: [TrajectoryFormat; 4] = [
    TrajectoryFormat::Xyz,
    TrajectoryFormat::Dcd,
    TrajectoryFormat::Trr,
    TrajectoryFormat::Xtc,
];

/// A codec writer behind one interface, so each test runs over every codec.
trait CodecWriter<W>: TrajectoryWriter {
    fn sink(&self) -> &W;
    fn finish_stream(self: Box<Self>) -> Result<W, TrajectoryIoError>;
}

macro_rules! codec_writer {
    ($writer:ident, $($bound:path),+) => {
        impl<W: $($bound +)+> CodecWriter<W> for $writer<W> {
            fn sink(&self) -> &W {
                self.writer()
            }

            fn finish_stream(self: Box<Self>) -> Result<W, TrajectoryIoError> {
                (*self).finish()
            }
        }
    };
}

codec_writer!(XyzWriter, Write);
codec_writer!(DcdWriter, Write, Seek);
codec_writer!(TrrWriter, Write);
codec_writer!(XtcWriter, Write);

fn label(format: TrajectoryFormat) -> String {
    format!("contract.{}", format.name().to_ascii_lowercase())
}

fn topology() -> Arc<Topology> {
    support::topology(&["C", "H", "O"], &[(0, 1), (0, 2)])
}

fn open<W: Write + Seek + 'static>(
    format: TrajectoryFormat,
    sink: W,
    topology: &Arc<Topology>,
) -> Box<dyn CodecWriter<W>> {
    let topology = Arc::clone(topology);
    let label = label(format);
    match format {
        TrajectoryFormat::Xyz => Box::new(
            XyzWriter::new_with(
                sink,
                topology,
                None,
                &TrajectoryWriteOptions {
                    source_label: Some(label),
                    ..TrajectoryWriteOptions::new(TrajectoryFormat::Xyz)
                },
            )
            .unwrap(),
        ),
        TrajectoryFormat::Dcd => Box::new(
            DcdWriter::new_with(
                sink,
                topology,
                &TrajectoryWriteOptions {
                    source_label: Some(label),
                    ..TrajectoryWriteOptions::from(DcdWriteOptions {
                        unit_cells: true,
                        ..Default::default()
                    })
                },
            )
            .unwrap(),
        ),
        TrajectoryFormat::Trr => Box::new(
            TrrWriter::new_with(
                sink,
                topology,
                &TrajectoryWriteOptions {
                    source_label: Some(label),
                    ..TrajectoryWriteOptions::from(TrrWriteOptions {
                        lambda_policy: TrrLambdaPolicy::RequireZero,
                        ..Default::default()
                    })
                },
            )
            .unwrap(),
        ),
        TrajectoryFormat::Xtc => Box::new(
            XtcWriter::new_with(
                sink,
                topology,
                &TrajectoryWriteOptions {
                    source_label: Some(label),
                    ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
                },
            )
            .unwrap(),
        ),
    }
}

/// Frame `index` carrying exactly the state each codec requires: DCD the
/// step sequence and a canonical cell, TRR step and time, XTC step, time
/// and a cell; XYZ positions only.
fn valid_frame(format: TrajectoryFormat, topology: &Arc<Topology>, index: u64) -> Geometry {
    let shift = index as f64;
    let mut frame = super::blank(topology);
    frame
        .set_positions(
            &Positions::from_angstrom([
                Point3::new(shift, 1.0, 2.0),
                Point3::new(3.0, 4.0 + shift, 5.0),
                Point3::new(6.0, 7.0, 8.0 + shift),
            ])
            .unwrap()
            .into_values(),
        )
        .unwrap();
    match format {
        TrajectoryFormat::Xyz => {}
        TrajectoryFormat::Dcd => {
            frame.set_step(Some(index));
            frame.set_cell(Some(cell(
                [[10.0, 0.0, 0.0], [2.0, 11.0, 0.0], [1.0, 3.0, 12.0]],
                Length::from_angstrom(1.0).as_nm(),
            )));
        }
        TrajectoryFormat::Trr | TrajectoryFormat::Xtc => {
            frame.set_step(Some(index));
            frame.set_time(Some(Time::from_ps(0.5 * shift))).unwrap();
            if format == TrajectoryFormat::Xtc {
                frame.set_cell(Some(cell(
                    [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]],
                    1.0,
                )));
            }
        }
    }
    frame
}

/// A cell from vectors that `nm_per_unit` converts to nm.
fn cell(vectors: [[f64; 3]; 3], nm_per_unit: f64) -> PeriodicCell {
    PeriodicCell::new(
        vectors.map(|[x, y, z]| Vector3::new(x, y, z) * nm_per_unit),
        [true; 3],
    )
    .unwrap()
}

/// A frame each codec rejects at its last check before writing, with the
/// exact rejection: XYZ cannot carry time, DCD cannot store a cell whose `a`
/// axis leaves x, TRR needs a time, and XTC a cell.
fn rejected_frame(
    format: TrajectoryFormat,
    topology: &Arc<Topology>,
) -> (Geometry, support::SeenError) {
    let mut frame = valid_frame(format, topology, 1);
    let (kind, detail, frame_index, field) = match format {
        TrajectoryFormat::Xyz => {
            frame.set_time(Some(Time::from_ps(1.0))).unwrap();
            (
                TrajectoryIoErrorKind::UnsupportedField,
                "XYZ cannot store the time.",
                Some(1),
                Some(GeometryField::Time),
            )
        }
        TrajectoryFormat::Dcd => {
            frame.set_cell(Some(cell(
                [[0.0, 10.0, 0.0], [-11.0, 2.0, 0.0], [3.0, 1.0, 12.0]],
                Length::from_angstrom(1.0).as_nm(),
            )));
            (
                TrajectoryIoErrorKind::UnsupportedVariant,
                "The cell is not in standard orientation. Cell vector a lies along +x, b in the xy plane with +y, c with +z.",
                None,
                None,
            )
        }
        TrajectoryFormat::Trr => {
            frame.set_time(None).unwrap();
            (
                TrajectoryIoErrorKind::InconsistentMetadata,
                "The frame has no time. TRR frames need one.",
                None,
                None,
            )
        }
        TrajectoryFormat::Xtc => {
            frame.set_cell(None);
            (
                TrajectoryIoErrorKind::InconsistentMetadata,
                "The frame has no periodic cell. XTC frames need one.",
                None,
                None,
            )
        }
    };
    let mut error = codec_error(
        kind,
        TrajectoryIoOperation::WriteFrame,
        format,
        &label(format),
        frame_index,
        detail,
    );
    if let Some(field) = field {
        error = error.with_field(field);
    }
    (frame, error)
}

fn partial_stream_error(
    format: TrajectoryFormat,
    operation: TrajectoryIoOperation,
) -> support::SeenError {
    codec_error(
        TrajectoryIoErrorKind::InvalidFrame,
        operation,
        format,
        &label(format),
        None,
        &format!("An earlier {format} write failed partway. The stream is incomplete."),
    )
}

#[test]
fn every_codec_writer_refuses_to_finish_without_frames() {
    let topology = topology();
    for format in CODECS {
        let writer = open(format, Cursor::new(Vec::new()), &topology);
        assert_eq!(
            writer.finish_stream().map(Cursor::into_inner).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::InvalidFrame,
                TrajectoryIoOperation::Finish,
                format,
                &label(format),
                None,
                &format!("The {format} trajectory has no frame. It needs at least one."),
            )),
            "{format}"
        );
    }
}

#[test]
fn every_codec_writer_rejects_a_frame_without_writing_any_of_it() {
    let topology = topology();
    for format in CODECS {
        let mut reference = open(format, Cursor::new(Vec::new()), &topology);
        let mut subject = open(format, Cursor::new(Vec::new()), &topology);
        let (rejected, expected) = rejected_frame(format, &topology);
        for index in [0, 1] {
            let frame = valid_frame(format, &topology, index);
            reference.write_frame(frame.view(&topology)).unwrap();
            subject.write_frame(frame.view(&topology)).unwrap();
            if index == 0 {
                assert_eq!(
                    subject.write_frame(rejected.view(&topology)).map_err(seen),
                    Err(expected.clone()),
                    "{format}"
                );
            }
        }
        let reference = reference.finish_stream().unwrap().into_inner();
        let subject = subject.finish_stream().unwrap().into_inner();
        assert_eq!(subject, reference, "{format}");
    }
}

#[test]
fn every_codec_writer_refuses_to_continue_after_a_write_cut_off_partway() {
    let topology = topology();
    for format in CODECS {
        let mut probe = open(format, Cursor::new(Vec::new()), &topology);
        probe
            .write_frame(valid_frame(format, &topology, 0).view(&topology))
            .unwrap();
        let first_frame_end = probe.sink().get_ref().len();
        // Three bytes into the second frame, the sink fails.
        let budget = first_frame_end + 3;
        let mut writer = open(format, ByteBudgetSink::new(budget), &topology);
        writer
            .write_frame(valid_frame(format, &topology, 0).view(&topology))
            .unwrap();
        let io_failure = TrajectoryIoError::io(
            TrajectoryIoOperation::WriteFrame,
            std::io::Error::other(ByteBudgetSink::INJECTED_FAILURE),
        )
        .with_format(format)
        .with_source_label(label(format));
        assert_eq!(
            writer.write_frame(valid_frame(format, &topology, 1).view(&topology)),
            Err(io_failure),
            "{format}"
        );
        assert_eq!(writer.sink().bytes().len(), budget, "{format}");
        assert_eq!(
            writer
                .write_frame(valid_frame(format, &topology, 1).view(&topology))
                .map_err(seen),
            Err(partial_stream_error(
                format,
                TrajectoryIoOperation::WriteFrame
            )),
            "{format}"
        );
        assert_eq!(writer.sink().bytes().len(), budget, "{format}");
        assert_eq!(
            writer
                .finish_stream()
                .map(|sink| sink.bytes().len())
                .map_err(seen),
            Err(partial_stream_error(format, TrajectoryIoOperation::Finish)),
            "{format}"
        );
    }
}

/// A set of `count` one-carbon geometries, the last with the own value
/// `bias`.
fn methane_set_with_last_bias(count: usize) -> kekule::structure::StructureSet {
    use kekule::properties::{PropertyKey, PropertyValue};
    let topology = Arc::new(kekule::smiles::read("C").unwrap());
    let geometries = (0..count).map(|index| {
        Geometry::new(Positions::from_angstrom([Point3::new(index as f64, 0.0, 0.0)]).unwrap())
    });
    let mut set = kekule::structure::StructureSet::from_geometries(topology, geometries).unwrap();
    let key = PropertyKey::new("bias").unwrap();
    set.get_mut(count - 1)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert(key, PropertyValue::Int(2))
        .unwrap();
    set
}

#[test]
fn the_xyz_writer_refuses_or_omits_the_own_values_of_a_frame() {
    use kekule::diagnostics::{UnrepresentablePolicy, WriteOmission};
    use kekule_traj::io::write_structure_set_to;

    let last = methane_set_with_last_bias(2);
    let mut sink = Cursor::new(Vec::new());
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xyz);
    let error = write_structure_set_to(&mut sink, &last, &options.clone()).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::UnsupportedField);
    assert_eq!(error.field(), Some(GeometryField::Properties));
    assert_eq!(error.frame(), Some(1));
    let mut sink = Cursor::new(Vec::new());
    let mut omit = options.clone();
    omit.xyz_options.properties = UnrepresentablePolicy::Omit;
    let report = write_structure_set_to(&mut sink, &last, &omit).unwrap();
    let omitted = WriteOmission::GeometryState {
        field: GeometryField::Properties,
        geometries: 1,
    };
    assert!(report.omissions.contains(&omitted), "{report:?}");
    let bare = kekule::structure::StructureSet::from_geometries(
        last.shared_topology(),
        last.iter()
            .map(|view| Geometry::new(view.positions().clone())),
    )
    .unwrap();
    let mut sink = Cursor::new(Vec::new());
    write_structure_set_to(&mut sink, &bare, &options).unwrap();
}

#[test]
fn every_writer_refuses_an_empty_topology_as_unsupported_before_writing() {
    // No format writes a frame of no atoms; kekule's structure writers give
    // the same refusal.
    let empty = Arc::new(kekule::topology::TopologyEditor::new().finish().unwrap().0);
    for format in CODECS {
        let mut sink = Cursor::new(Vec::new());
        let options = TrajectoryWriteOptions {
            source_label: Some(label(format)),
            ..TrajectoryWriteOptions::new(format)
        };
        let topology = Arc::clone(&empty);
        let error = match format {
            TrajectoryFormat::Xyz => {
                XyzWriter::new_with(&mut sink, topology, None, &options).err()
            }
            TrajectoryFormat::Dcd => DcdWriter::new_with(&mut sink, topology, &options).err(),
            TrajectoryFormat::Trr => TrrWriter::new_with(&mut sink, topology, &options).err(),
            TrajectoryFormat::Xtc => XtcWriter::new_with(&mut sink, topology, &options).err(),
        };
        let Some(error) = error else {
            panic!("{format} writes an empty topology");
        };
        assert_eq!(error.kind(), TrajectoryIoErrorKind::Unsupported, "{format}");
        assert_eq!(
            error.operation(),
            Some(TrajectoryIoOperation::Open),
            "{format}"
        );
        assert_eq!(error.format(), Some(format));
        assert!(
            error.to_string().contains("The topology has no atoms."),
            "{error}"
        );
        assert!(
            sink.get_ref().is_empty(),
            "{format} wrote {:?}",
            sink.get_ref()
        );
    }
}
