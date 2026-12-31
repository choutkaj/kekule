use super::*;
use crate::trajectory::reason::Reason;

/// Fully verified indexed TRR reader.
pub struct IndexedTrrReader<R> {
    pub(crate) inner: IndexedReader<TrrReader<R>>,
}

indexed_reader_traits!(IndexedTrrReader, Read + Seek);

impl<R: Read + Seek> IndexedTrrReader<R> {
    /// Opens a stream as [`TrrReader::new`] does and indexes it for random
    /// access from its current position, frame 0, verifying every frame (see
    /// [`io`](crate::io)).
    ///
    /// Uses the default options; [`Self::new_with`] takes others.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`TrrReader::new`], the decoding error of the
    /// first invalid frame, [`TrajectoryIoErrorKind::LimitExceeded`] when the
    /// index outgrows the limits, and [`TrajectoryIoErrorKind::Io`] when
    /// reading or seeking fails.
    pub fn new(reader: R, topology: impl Into<Arc<Topology>>) -> Result<Self, TrajectoryIoError> {
        Self::new_with(reader, topology, &Default::default())
    }

    /// [`Self::new`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::new`].
    pub fn new_with(
        reader: R,
        topology: impl Into<Arc<Topology>>,
        options: &TrajectoryOpenOptions,
    ) -> Result<Self, TrajectoryIoError> {
        let options = options.clone();
        let source = options.read_source(FORMAT);
        Self::build(
            reader,
            topology.into(),
            options.trr_options,
            source,
            false,
            &IndexBuildControl::default(),
        )
    }

    /// Indexes the stream like [`Self::new`], reporting to `control`; a
    /// `growing` stream may end in a partial frame.
    pub(crate) fn build(
        reader: R,
        topology: Arc<Topology>,
        options: TrrReadOptions,
        source: ReadSource,
        growing: bool,
        control: &IndexBuildControl<'_>,
    ) -> Result<Self, TrajectoryIoError> {
        let reader = TrrReader::open(reader, topology, options, source)?;
        let stream_start = reader.stream_start;
        let inner = IndexedReader::build(reader, stream_start, growing, control)?;
        Ok(Self { inner })
    }

    /// Opens the stream with previously verified `offsets` and the `facts`
    /// of their scans instead of scanning it; random reads verify each frame
    /// against them, including that its scalar width is the first frame's
    /// unless the frames mix widths. Offsets whose frames follow frames
    /// without positions need options that skip those.
    pub(crate) fn from_offsets(
        reader: R,
        topology: Arc<Topology>,
        options: TrrReadOptions,
        source: ReadSource,
        offsets: Arc<FrameOffsets>,
        facts: IndexFacts,
    ) -> Result<Self, TrajectoryIoError> {
        let mut inner = TrrReader::open(reader, topology, options, source)?;
        offsets.verify_start(
            inner.stream_start,
            TrajectoryFormat::Trr,
            &inner.source.label,
        )?;
        if facts.skipped_frames > 0
            && inner.options.frames_without_positions != UnsupportedContent::Report
        {
            return Err(codec_context(
                TrajectoryIoErrorKind::UnsupportedVariant,
                TrajectoryIoOperation::Open,
                Some(FORMAT),
                &inner.source.label,
                Reason::owned(format!(
                    "The frame index covers {} frames without positions. The \
                    read options reject them.",
                    facts.skipped_frames
                )),
            ));
        }
        inner.precision_mixed = facts.precision_mixed;
        inner.set_index_facts(facts);
        Ok(Self {
            inner: IndexedReader::new(inner, offsets),
        })
    }

    /// Another reader of the same frames over `stream`, which must read the
    /// same file from its start; it shares the index and reads the first
    /// frame's header alone.
    pub(crate) fn fork(&self, stream: R) -> Result<Self, TrajectoryIoError> {
        let reader = &self.inner.codec;
        Self::from_offsets(
            stream,
            Arc::clone(&reader.topology),
            reader.options.clone(),
            reader.source.clone(),
            Arc::clone(self.inner.shared_offsets()),
            reader.index_facts(),
        )
    }

    /// The topology every frame belongs to.
    pub fn topology(&self) -> &Topology {
        self.inner.codec.topology()
    }

    pub(crate) fn first_header(&self) -> &TrrFrameHeader {
        self.inner.codec.first_header()
    }
}

/// The index facts record whether the indexed frames mix scalar widths,
/// apart from what sequential reads have seen, and how many frames without
/// positions the scans skipped. A frame's extent begins with the frames
/// without positions before it; those after the last frame stay outside the
/// index, and every scan reads them again. A random read checks the frame's stamp, and
/// its scalar width against the first frame's unless the index is mixed.
impl<R: Read + Seek> IndexedCodec for TrrReader<R> {
    type Stream = R;
    type Frame = TrrDecodedFrame;
    /// The header read ahead, where it starts, whether sequential reads have
    /// seen mixed widths, and the frames without positions they skipped.
    type State = (Option<TrrFrameHeader>, u64, bool, usize);
    const FORMAT: TrajectoryFormat = FORMAT;
    const SEEK_OPERATION: TrajectoryIoOperation = TrajectoryIoOperation::Index;

    fn source(&self) -> &ReadSource {
        &self.source
    }

    fn stream(&self) -> &R {
        &self.reader
    }

    fn stream_and_source(&mut self) -> (&mut R, &ReadSource) {
        (&mut self.reader, &self.source)
    }

    fn frame_cursor(&self) -> usize {
        self.frame_cursor
    }

    fn set_frame_cursor(&mut self, frame: usize) {
        self.frame_cursor = frame;
    }

    fn save_state(&self) -> Self::State {
        (
            self.pending_header.clone(),
            self.current_header_offset,
            self.precision_mixed,
            self.skipped_before,
        )
    }

    fn restore_state(
        &mut self,
        (pending, header_offset, precision_mixed, skipped_before): Self::State,
    ) {
        self.pending_header = pending;
        self.current_header_offset = header_offset;
        self.precision_mixed = precision_mixed;
        self.skipped_before = skipped_before;
    }

    fn index_facts(&self) -> IndexFacts {
        IndexFacts {
            precision_mixed: self.index_mixed,
            skipped_frames: self.index_skipped,
            trailing_frames: self.index_trailing,
            ..IndexFacts::default()
        }
    }

    fn set_index_facts(&mut self, facts: IndexFacts) {
        self.index_mixed = facts.precision_mixed;
        self.index_skipped = facts.skipped_frames;
        self.index_trailing = facts.trailing_frames;
    }

    fn frame_pending(&self) -> bool {
        self.pending_header.is_some()
    }

    fn start_scan(&mut self, end: u64, _growing: bool) -> Result<(), TrajectoryIoError> {
        // A freshly opened reader has already read frame 0's header there.
        if self.pending_header.is_none() || self.current_header_offset != end {
            self.pending_header = None;
            self.seek_to(SeekFrom::Start(end), TrajectoryIoOperation::Index)?;
        }
        self.current_header_offset = end;
        self.precision_mixed = self.index_mixed;
        // The scan reads the frames after the last indexed one again.
        self.index_trailing = 0;
        self.skipped_before = self.index_skipped;
        Ok(())
    }

    fn end_scan(&mut self) {
        self.index_mixed = self.precision_mixed;
    }

    fn frame_offset(&mut self) -> Result<u64, TrajectoryIoError> {
        if self.pending_header.is_some() {
            Ok(self.current_header_offset)
        } else {
            self.position(TrajectoryIoOperation::Index)
        }
    }

    fn index_full(
        &mut self,
        indexed: usize,
        _growing: bool,
        limit: LimitExceeded,
        control: &IndexBuildControl<'_>,
    ) -> Result<u64, TrajectoryIoError> {
        if self.options.frames_without_positions != UnsupportedContent::Report {
            return end_full_index(self, indexed, limit);
        }
        // Frames without positions take no index entry, so the scan reads on
        // past them. Only a frame with positions overfills the index.
        match self.next_positioned_header(Some(control))? {
            None => {
                self.index_trailing = self.skipped_run;
                Ok(0)
            }
            Some(_) => Err(full_index_error(FORMAT, &self.source.label, indexed, limit)),
        }
    }

    fn index_next(
        &mut self,
        _indexed: usize,
        offset: u64,
        _growing: bool,
        control: &IndexBuildControl<'_>,
    ) -> Result<Option<FrameStamp>, TrajectoryIoError> {
        match self.parse_next_with(Some(control)) {
            Ok(Some(decoded)) => {
                self.index_skipped = self.index_skipped.saturating_add(self.skipped_run);
                Ok(Some(decoded.header.stamp()))
            }
            Ok(None) => {
                self.index_trailing = self.skipped_run;
                Ok(None)
            }
            Err(error) => Err(frame_offset_context(error, self.frame_cursor, offset)),
        }
    }

    fn start_read(&mut self, offset: u64) {
        self.pending_header = None;
        self.current_header_offset = offset;
        // The frames without positions before this one are not counted, so
        // the limit bounds only the ones this read skips.
        self.skipped_before = 0;
    }

    fn read_frame(&mut self) -> Result<Option<TrrDecodedFrame>, TrajectoryIoError> {
        self.parse_next()
    }

    fn check_frame(
        &self,
        frame: &TrrDecodedFrame,
        index: usize,
        offsets: &FrameOffsets,
    ) -> Result<(), TrajectoryIoError> {
        offsets.verify_stamp(
            index,
            frame.header.stamp(),
            TrajectoryIoOperation::ReadFrame,
            TrajectoryFormat::Trr,
            &self.source.label,
        )?;
        if !self.index_mixed && frame.header.precision != self.first_header.precision {
            return Err(index_mismatch(
                TrajectoryIoOperation::ReadFrame,
                TrajectoryFormat::Trr,
                &self.source.label,
                Reason::new("The frame's scalar width differs from the first frame's."),
            )
            .with_frame(index));
        }
        Ok(())
    }

    fn publish_frame(
        &self,
        frame: TrrDecodedFrame,
        destination: &mut Geometry,
    ) -> Result<(), TrajectoryIoError> {
        self.publish(
            &self.positions,
            &self.velocities,
            &self.forces,
            &self.properties,
            &frame,
            destination,
        )
    }

    /// Velocities and forces are taken whether the frame holds them or not.
    fn take_decoded(
        &mut self,
        read: Result<TrrDecodedFrame, TrajectoryIoError>,
    ) -> Result<DecodedGeometry, TrajectoryIoError> {
        let positions = std::mem::take(&mut self.positions);
        let velocities = std::mem::take(&mut self.velocities);
        let forces = std::mem::take(&mut self.forces);
        let decoded = read?;
        Ok(DecodedGeometry {
            positions,
            length_unit: LengthUnit::Nanometer,
            cell: decoded.cell,
            velocities: decoded.header.has_velocities().then_some(velocities),
            forces: decoded.header.has_forces().then_some(forces),
            owner: Some(self.properties.clone()),
        })
    }
}
