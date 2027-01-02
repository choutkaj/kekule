use super::*;
use crate::trajectory::reason::Reason;
use kekule_chem::perception::Perception;
use kekule_core::diagnostics::{Carries, StatePolicies, TopologyMismatch};
use kekule_core::units::Length;
use kekule_io::xyz::XyzFrameWriter;

/// Strict multi-frame XYZ writer over a caller-supplied stream.
pub struct XyzWriter<W> {
    pub(super) writer: W,
    pub(super) topology: Arc<Topology>,
    pub(super) options: XyzWriteOptions,
    pub(super) source_label: String,
    pub(super) frame_count: usize,
    /// Set while a frame's bytes are being written and left set if writing
    /// fails, so a stream that may end in a partial frame is never extended
    /// or reported as finished.
    pub(super) partial: bool,
    pub(super) report: WriteReport,
    /// The structure XYZ writer's frame writer, which checks each frame
    /// again and writes it.
    pub(super) frames: XyzFrameWriter,
}

impl<W> fmt::Debug for XyzWriter<W> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("XyzWriter")
            .field("atom_count", &self.topology.atom_count())
            .field("options", &self.options)
            .field("source_label", &self.source_label)
            .field("frame_count", &self.frame_count)
            .field("partial", &self.partial)
            .finish_non_exhaustive()
    }
}

impl<W: Write> XyzWriter<W> {
    /// A writer of `topology` frames to `writer`. Nothing is written until the
    /// first frame.
    ///
    /// Uses the default options and no perception; [`Self::new_with`] takes
    /// both.
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::Unsupported`] for a topology without
    /// atoms.
    pub fn new(writer: W, topology: impl Into<Arc<Topology>>) -> Result<Self, TrajectoryIoError> {
        Self::new_with(writer, topology, None, &Default::default())
    }

    /// [`Self::new`] under `options`, with a perception of `topology`.
    ///
    /// [`Self::report`] reads inferred hydrogen counts from `perception` when
    /// given, as
    /// [`XyzSource::with_perception`](kekule_io::xyz::XyzSource::with_perception)
    /// does: it counts in [`WriteOmission::ImplicitHydrogens`] only the atoms
    /// that have hydrogens. Without one, an inferred count is unknown and every
    /// atom with one is counted. The text written is the same either way.
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::Unsupported`] for a topology without
    /// atoms, and [`TrajectoryIoErrorKind::InvalidFrame`] for options the
    /// XYZ writer refuses, such as a comment with a line break, and for a
    /// `perception` computed for another topology layout, with
    /// [`TopologyMismatch::Perception`] as its source.
    pub fn new_with(
        writer: W,
        topology: impl Into<Arc<Topology>>,
        perception: Option<&Perception>,
        options: &TrajectoryWriteOptions,
    ) -> Result<Self, TrajectoryIoError> {
        let options = options.clone();
        let source_label = options.stream_label(FORMAT);
        Self::open(
            writer,
            topology.into(),
            perception,
            options.xyz_options,
            source_label,
        )
    }

    /// Opens the writer like [`Self::new`] with the format options and
    /// label taken apart.
    pub(crate) fn open(
        writer: W,
        topology: Arc<Topology>,
        perception: Option<&Perception>,
        options: XyzWriteOptions,
        source_label: String,
    ) -> Result<Self, TrajectoryIoError> {
        require_atoms(FORMAT, topology.atom_count(), &source_label)?;
        let frames =
            XyzFrameWriter::new(Arc::clone(&topology), &options, perception).map_err(|error| {
                // A perception of another topology is the cause the
                // structure writer's error keeps; it stays the cause.
                let mismatch = std::error::Error::source(&error)
                    .and_then(|source| source.downcast_ref::<TopologyMismatch>())
                    .copied();
                let error = codec_context(
                    TrajectoryIoErrorKind::InvalidFrame,
                    TrajectoryIoOperation::Open,
                    Some(FORMAT),
                    &source_label,
                    Reason::owned(error.to_string()),
                );
                match mismatch {
                    Some(mismatch) => error.with_source(mismatch),
                    None => error,
                }
            })?;
        Ok(Self {
            writer,
            options,
            source_label,
            frame_count: 0,
            partial: false,
            report: frames.topology_omissions().clone(),
            frames,
            topology,
        })
    }

    /// What the stream written so far leaves out: from construction, the
    /// topology content [`kekule::xyz::write`](kekule_io::xyz::write) reports,
    /// and then the frame state omitted under [`XyzWriteOptions::cell`],
    /// [`XyzWriteOptions::geometry_metadata`], and
    /// [`XyzWriteOptions::properties`], with the occupancies and B factors
    /// XYZ leaves out under every policy, counted over every frame written.
    /// The writer writes the same text whatever it reports.
    ///
    /// Inferred hydrogen counts are read from the perception given to
    /// [`Self::new_with`], which reports them as perceived. Without one, as for
    /// the writers of the format-agnostic entry points such as
    /// [`write_structure_set`](crate::io::write_structure_set), which take
    /// none, an inferred count is unknown and every atom with one is counted
    /// in [`WriteOmission::ImplicitHydrogens`].
    pub fn report(&self) -> &WriteReport {
        &self.report
    }

    /// The topology every written frame must share.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The underlying stream.
    pub fn writer(&self) -> &W {
        &self.writer
    }

    /// Takes the stream as holding `frame_count` frames already, which the
    /// next frame follows, as when appending to a file.
    pub(crate) const fn resumed(mut self, frame_count: usize) -> Self {
        self.frame_count = frame_count;
        self
    }

    pub(crate) fn validate_finish(&self) -> Result<(), TrajectoryIoError> {
        require_no_partial_frame(
            self.partial,
            TrajectoryIoOperation::Finish,
            TrajectoryFormat::Xyz,
            &self.source_label,
        )?;
        require_nonempty_writer(self.frame_count, TrajectoryFormat::Xyz, &self.source_label)
    }

    /// Flushes and returns the completed nonempty XYZ stream.
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InvalidFrame`] when no frame was
    /// written or an earlier write left a partial frame, and
    /// [`TrajectoryIoErrorKind::Io`] when flushing fails.
    pub fn finish(mut self) -> Result<W, TrajectoryIoError> {
        self.validate_finish()?;
        self.writer.flush().map_err(|error| {
            io_context(
                TrajectoryIoOperation::Finish,
                Some(FORMAT),
                &self.source_label,
                error,
            )
        })?;
        Ok(self.writer)
    }
}

impl<W: Write> TrajectoryWriter for XyzWriter<W> {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    fn write_frame(&mut self, frame: StructureView<'_>) -> Result<(), TrajectoryIoError> {
        require_no_partial_frame(
            self.partial,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xyz,
            &self.source_label,
        )?;
        if !self.topology().shares_layout(frame.topology()) {
            return Err(TrajectoryIoError::new(
                TrajectoryIoErrorKind::TopologyMismatch,
            ));
        }
        // XYZ has no column for occupancies and B factors, so, as
        // `kekule::xyz::write` does, it leaves them out under every policy
        // and reports them.
        let mut omitted = check_frame_state(
            TrajectoryFormat::Xyz,
            &self.source_label,
            self.frame_count,
            frame,
            StatePolicies {
                carries: Carries {
                    sites: true,
                    ..FIELDS.carries()
                },
                geometry_metadata: self.options.geometry_metadata,
                annotations: self.options.geometry_metadata,
                properties: self.options.properties,
                cell: self.options.cell,
            },
        )?;
        let factor = Length::from_nm(1.0).in_unit(self.options.length_unit);
        self.check_positions(frame.positions(), factor)?;
        self.write_positions(frame)?;
        omitted.extend(site_omissions(frame));
        self.record(omitted);
        Ok(())
    }

    /// Flushes the stream, which then ends after the last whole frame.
    fn flush(&mut self) -> Result<(), TrajectoryIoError> {
        require_no_partial_frame(
            self.partial,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xyz,
            &self.source_label,
        )?;
        self.writer.flush().map_err(|error| {
            io_context(
                TrajectoryIoOperation::WriteFrame,
                Some(FORMAT),
                &self.source_label,
                error,
            )
        })
    }
}

impl<W: Write> XyzWriter<W> {
    /// Adds `omissions` to [`Self::report`].
    pub(super) fn record(&mut self, omissions: impl IntoIterator<Item = WriteOmission>) {
        record(&mut self.report, omissions);
    }

    /// Fails unless every coordinate stays finite after conversion.
    pub(super) fn check_positions(
        &self,
        positions: &Positions,
        factor: f64,
    ) -> Result<(), TrajectoryIoError> {
        if positions
            .values()
            .iter()
            .all(|point| point.scaled(factor).is_finite())
        {
            return Ok(());
        }
        Err(codec_context(
            TrajectoryIoErrorKind::InvalidFrame,
            TrajectoryIoOperation::WriteFrame,
            Some(FORMAT),
            &self.source_label,
            Reason::new("A coordinate is not finite in the output unit."),
        ))
    }

    /// Writes one checked frame with the structure XYZ writer's frame writer,
    /// which applies the same options again. Its report repeats the frame
    /// state [`Self::record`] counted, so it is not added.
    pub(super) fn write_positions(
        &mut self,
        frame: StructureView<'_>,
    ) -> Result<(), TrajectoryIoError> {
        self.partial = true;
        let mut sink = KeptError {
            writer: &mut self.writer,
            error: None,
        };
        if let Err(error) = self.frames.write_frame(&mut sink, frame) {
            return Err(match sink.error.take() {
                Some(error) => io_context(
                    TrajectoryIoOperation::WriteFrame,
                    Some(FORMAT),
                    &self.source_label,
                    error,
                ),
                // The structure writer checks before it writes anything.
                None => {
                    self.partial = false;
                    codec_context(
                        TrajectoryIoErrorKind::InvalidFrame,
                        TrajectoryIoOperation::WriteFrame,
                        Some(FORMAT),
                        &self.source_label,
                        Reason::owned(error.to_string()),
                    )
                }
            });
        }
        self.partial = false;
        self.frame_count = self.frame_count.checked_add(1).ok_or_else(|| {
            codec_context(
                TrajectoryIoErrorKind::LimitExceeded,
                TrajectoryIoOperation::WriteFrame,
                Some(FORMAT),
                &self.source_label,
                Reason::new("The frame count exceeds this platform's address range."),
            )
        })?;
        Ok(())
    }
}

/// A writer that keeps the first error of the stream it writes to, which
/// the structure writer's error holds only as its source.
struct KeptError<'w, W> {
    writer: &'w mut W,
    error: Option<io::Error>,
}

impl<W: Write> Write for KeptError<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self.writer.write(bytes) {
            // `write_all` fails on a stream that takes nothing; keep the
            // error it would make.
            Ok(0) if !bytes.is_empty() => Err(self.keep(io::Error::new(
                io::ErrorKind::WriteZero,
                "failed to write whole buffer",
            ))),
            Ok(written) => Ok(written),
            Err(error) => Err(self.keep(error)),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush().map_err(|error| self.keep(error))
    }
}

impl<W> KeptError<'_, W> {
    /// Keeps `error`, unless it is an interruption `write_all` retries, and
    /// returns one of the same kind in its place.
    fn keep(&mut self, error: io::Error) -> io::Error {
        if error.kind() == io::ErrorKind::Interrupted {
            return error;
        }
        let kind = error.kind();
        let message = error.to_string();
        self.error.get_or_insert(error);
        io::Error::new(kind, message)
    }
}

/// The occupancies and B factors `frame` states, which XYZ leaves out.
fn site_omissions(frame: StructureView<'_>) -> [WriteOmission; 2] {
    let stated = |values: Option<&[Option<f64>]>| {
        usize::from(values.is_some_and(|values| values.iter().any(Option::is_some)))
    };
    [
        WriteOmission::Occupancies {
            structures: stated(frame.occupancies()),
        },
        WriteOmission::BFactors {
            structures: stated(frame.b_factors()),
        },
    ]
}
