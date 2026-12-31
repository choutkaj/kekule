use kekule_core::diagnostics::Carries;
use kekule_core::units::Length;

use crate::TrajectoryFormat;

use super::{dcd, trr, xtc, xyz, FormatDetectionEvidence, ZeroBoxPolicy};

/// Per-frame availability of one trajectory field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FieldAvailability {
    /// Every frame carries the field.
    Required,
    /// Each frame may or may not carry the field.
    Optional,
    /// No frame carries the field.
    Absent,
}

/// Field-presence contract reported by a selected codec.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TrajectoryFieldAvailability {
    /// Availability of atom positions.
    pub positions: FieldAvailability,
    /// Availability of the periodic cell.
    pub cell: FieldAvailability,
    /// Availability of atom velocities.
    pub velocities: FieldAvailability,
    /// Availability of atom forces.
    pub forces: FieldAvailability,
    /// Availability of the frame time.
    pub time: FieldAvailability,
    /// Availability of the integration step.
    pub step: FieldAvailability,
    /// Availability of frame-level properties, such as the TRR lambda.
    pub properties: FieldAvailability,
}

impl TrajectoryFieldAvailability {
    /// The frame state a writer of a format with these fields carries: every
    /// field some frame may carry.
    pub(crate) const fn carries(self) -> Carries {
        const fn carried(field: FieldAvailability) -> bool {
            !matches!(field, FieldAvailability::Absent)
        }
        Carries {
            cell: carried(self.cell),
            time: carried(self.time),
            step: carried(self.step),
            velocities: carried(self.velocities),
            forces: carried(self.forces),
            properties: carried(self.properties),
            ..Carries::POSITIONS
        }
    }
}

/// Scalar representation used by native coordinate payloads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScalarPrecision {
    /// Decimal text numbers.
    DecimalText,
    /// IEEE 754 single precision.
    Float32,
    /// IEEE 754 double precision.
    Float64,
    /// Frames of one file use different binary precisions.
    Mixed,
}

/// Scientific coordinate encoding reported by a codec.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CoordinateEncoding {
    /// Coordinates are stored as plain scalars.
    Lossless {
        /// The stored scalar representation.
        precision: ScalarPrecision,
    },
    /// Coordinates are quantised, as in compressed XTC frames.
    Lossy {
        /// The scalar representation of the decoded coordinates.
        precision: ScalarPrecision,
        /// The nominal coordinate resolution.
        resolution: Length,
    },
}

/// Random-access behavior available from an opened reader.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RandomAccessCapability {
    /// Frames are read in stream order only.
    SequentialOnly,
    /// A verified frame index supports random reads.
    Indexed,
}

/// Capabilities and structural facts verified for an opened trajectory.
///
/// Indexed metadata describes the fully verified file. Sequential TRR metadata
/// initially reports the first frame's precision and changes to
/// [`ScalarPrecision::Mixed`] after a frame with the other scalar width is
/// successfully read.
#[derive(Debug, Clone, PartialEq)]
pub struct FileTrajectoryMetadata {
    /// The opened file's format.
    pub format: TrajectoryFormat,
    /// The atom count of every frame, equal to the topology's.
    pub atom_count: usize,
    /// The frame count the header declares, for formats with one (DCD);
    /// `None` otherwise.
    pub declared_frame_count: Option<usize>,
    /// The verified frame count of an indexed reader; `None` for a
    /// sequential reader.
    pub indexed_frame_count: Option<usize>,
    /// Which frame fields the file carries.
    pub fields: TrajectoryFieldAvailability,
    /// How coordinates are stored.
    pub coordinate_encoding: CoordinateEncoding,
    /// Whether the reader supports random frame access.
    pub random_access: RandomAccessCapability,
    /// A human-readable description of the format variant, such as DCD byte
    /// order or XTC magic; diagnostic text, not a stable identifier.
    pub variant: Option<String>,
}

impl FileTrajectoryMetadata {
    pub(super) fn xyz(atom_count: usize, indexed_frame_count: Option<usize>) -> Self {
        Self {
            format: TrajectoryFormat::Xyz,
            atom_count,
            declared_frame_count: None,
            indexed_frame_count,
            fields: xyz::FIELDS,
            coordinate_encoding: CoordinateEncoding::Lossless {
                precision: ScalarPrecision::DecimalText,
            },
            random_access: if indexed_frame_count.is_some() {
                RandomAccessCapability::Indexed
            } else {
                RandomAccessCapability::SequentialOnly
            },
            variant: Some("strict multi-frame XYZ".into()),
        }
    }

    pub(super) fn dcd(header: &dcd::DcdHeader, indexed_frame_count: Option<usize>) -> Self {
        Self {
            format: TrajectoryFormat::Dcd,
            atom_count: header.atom_count(),
            declared_frame_count: Some(header.declared_frames()),
            indexed_frame_count,
            fields: TrajectoryFieldAvailability {
                cell: if header.has_cell() {
                    FieldAvailability::Required
                } else {
                    FieldAvailability::Absent
                },
                ..dcd::FIELDS
            },
            coordinate_encoding: CoordinateEncoding::Lossless {
                precision: ScalarPrecision::Float32,
            },
            random_access: if indexed_frame_count.is_some() {
                RandomAccessCapability::Indexed
            } else {
                RandomAccessCapability::SequentialOnly
            },
            variant: Some(header.variant()),
        }
    }

    pub(super) fn trr(
        header: &trr::TrrFrameHeader,
        indexed_frame_count: Option<usize>,
        precision_mixed: bool,
    ) -> Self {
        let precision = if precision_mixed {
            ScalarPrecision::Mixed
        } else {
            match header.precision() {
                trr::TrrScalarPrecision::Float32 => ScalarPrecision::Float32,
                trr::TrrScalarPrecision::Float64 => ScalarPrecision::Float64,
            }
        };
        Self {
            format: TrajectoryFormat::Trr,
            atom_count: header.atom_count(),
            declared_frame_count: None,
            indexed_frame_count,
            fields: trr::FIELDS,
            coordinate_encoding: CoordinateEncoding::Lossless { precision },
            random_access: if indexed_frame_count.is_some() {
                RandomAccessCapability::Indexed
            } else {
                RandomAccessCapability::SequentialOnly
            },
            variant: Some(format!(
                "GROMACS TRR/XDR first-frame {:?}{}{}{}",
                header.precision(),
                if header.has_cell() { " cell" } else { "" },
                if header.has_velocities() {
                    " velocities"
                } else {
                    ""
                },
                if header.has_forces() { " forces" } else { "" },
            )),
        }
    }

    /// Records the frame counts of a refreshed indexed reader.
    pub(super) fn update_frame_counts(
        &mut self,
        indexed_frame_count: usize,
        declared_frame_count: Option<usize>,
    ) {
        self.indexed_frame_count = Some(indexed_frame_count);
        if self.declared_frame_count.is_some() {
            self.declared_frame_count = declared_frame_count;
        }
    }

    pub(super) fn update_trr_precision(
        &mut self,
        header: &trr::TrrFrameHeader,
        precision_mixed: bool,
    ) {
        self.coordinate_encoding = CoordinateEncoding::Lossless {
            precision: if precision_mixed {
                ScalarPrecision::Mixed
            } else {
                match header.precision() {
                    trr::TrrScalarPrecision::Float32 => ScalarPrecision::Float32,
                    trr::TrrScalarPrecision::Float64 => ScalarPrecision::Float64,
                }
            },
        };
    }

    pub(super) fn xtc(
        info: &xtc::XtcFrameInfo,
        zero_box: ZeroBoxPolicy,
        indexed_frame_count: Option<usize>,
    ) -> Self {
        let coordinate_encoding = match info.precision() {
            Some(precision) => CoordinateEncoding::Lossy {
                precision: ScalarPrecision::Float32,
                resolution: Length::from_nm(1.0 / f64::from(precision)),
            },
            None => CoordinateEncoding::Lossless {
                precision: ScalarPrecision::Float32,
            },
        };
        Self {
            format: TrajectoryFormat::Xtc,
            atom_count: info.atom_count(),
            declared_frame_count: None,
            indexed_frame_count,
            fields: TrajectoryFieldAvailability {
                cell: match zero_box {
                    ZeroBoxPolicy::Reject => FieldAvailability::Required,
                    ZeroBoxPolicy::NoCell => FieldAvailability::Optional,
                },
                ..xtc::FIELDS
            },
            coordinate_encoding,
            random_access: if indexed_frame_count.is_some() {
                RandomAccessCapability::Indexed
            } else {
                RandomAccessCapability::SequentialOnly
            },
            variant: Some(format!(
                "{:?}; first payload {} bytes",
                info.magic(),
                info.compressed_bytes()
            )),
        }
    }
}

/// Non-fatal facts recorded while opening a trajectory.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TrajectoryOpenReport {
    /// The format the reader was opened with.
    pub selected_format: TrajectoryFormat,
    /// Why the format was selected; see
    /// [`TrajectoryFormatDetection::evidence`](super::TrajectoryFormatDetection::evidence).
    pub detection_evidence: Vec<FormatDetectionEvidence>,
    /// The format conventions applied and checks made while opening.
    pub notes: Vec<TrajectoryOpenNote>,
}

/// A format convention applied or a check made while opening a trajectory.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrajectoryOpenNote {
    /// XYZ coordinates are read in the configured length unit.
    XyzLengthUnit,
    /// DCD steps come from the header's ISTART and NSAVC; times follow the
    /// time policy.
    DcdHeaderSteps,
    /// TRR scalars are big-endian XDR; lambda follows the lambda policy.
    TrrXdrScalars,
    /// XTC frames are decoded by a bounded, checked reader.
    XtcCheckedDecoding,
    /// Indexing scanned and verified every frame of the file.
    IndexVerified(TrajectoryFormat),
    /// The frame index was imported, and `appended_frames` frames written
    /// after it were scanned and verified; every frame is verified as it is
    /// read.
    IndexImported {
        /// The format of the indexed file.
        format: TrajectoryFormat,
        /// The frames the file holds beyond the imported index.
        appended_frames: usize,
    },
    /// The DCD header's `NSET` declares another frame count than the file
    /// holds; the frames in the file are read.
    DcdFrameCount {
        /// The frame count the header declares.
        declared: usize,
        /// The complete frames the file holds.
        counted: usize,
    },
    /// This many TRR frames have no positions and were skipped
    /// ([`super::trr::TrrReadOptions::frames_without_positions`]).
    TrrFramesWithoutPositions(usize),
    /// This many XYZ frames have columns after the coordinates, which were
    /// omitted ([`super::xyz::XyzReadOptions::extra_columns`]).
    XyzExtraColumns(usize),
}

impl std::fmt::Display for TrajectoryOpenNote {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            Self::XyzLengthUnit => formatter
                .write_str("XYZ coordinates use the configured explicit/default length unit"),
            Self::DcdHeaderSteps => formatter.write_str(
                "DCD steps are preserved from ISTART/NSAVC; time follows the explicit policy",
            ),
            Self::TrrXdrScalars => formatter.write_str(
                "TRR uses XDR big-endian scalars and explicit lambda preservation policy",
            ),
            Self::XtcCheckedDecoding => {
                formatter.write_str("XTC decoding uses a bounded checked reader")
            }
            Self::IndexVerified(format) => formatter.write_str(match format {
                TrajectoryFormat::Xyz => "XYZ index verified every complete frame",
                TrajectoryFormat::Dcd => "DCD index verified the record markers of every frame",
                TrajectoryFormat::Trr => "TRR index verified every XDR frame and payload block",
                TrajectoryFormat::Xtc => {
                    "XTC index fully decoded and verified every compressed frame"
                }
            }),
            Self::IndexImported {
                format,
                appended_frames: 0,
            } => write!(
                formatter,
                "{format} index imported; every frame is verified as it is read"
            ),
            Self::IndexImported {
                format,
                appended_frames,
            } => write!(
                formatter,
                "{format} index imported and {appended_frames} appended frames verified; \
                 every frame is verified as it is read"
            ),
            Self::DcdFrameCount { declared, counted } => write!(
                formatter,
                "the DCD header declares {declared} frames; the file holds {counted}"
            ),
            Self::TrrFramesWithoutPositions(count) => {
                write!(
                    formatter,
                    "{count} TRR frames without positions were skipped"
                )
            }
            Self::XyzExtraColumns(count) => write!(
                formatter,
                "{count} XYZ frames have columns after the coordinates, which were omitted"
            ),
        }
    }
}
