use std::fmt;
use std::path::Path;
use std::sync::Arc;

use kekule_core::diagnostics::{Cancellation, ProgressCallback};

use crate::TrajectoryFormat;

use super::{dcd, trr, xtc, xyz, TrajectoryFormatHint, TrajectoryIoLimits};

/// Format-agnostic configuration for opening readers or loading entire trajectories.
///
/// The codec readers, such as [`xyz::XyzReader`], take these options too, or
/// their format's options alone through [`From`], and use their format's
/// options, the limits, and the source label; they ignore the format hint,
/// [`Self::growing`], and [`Self::frame_index`].
#[derive(Clone)]
pub struct TrajectoryOpenOptions {
    /// How the format is selected; [`TrajectoryFormatHint::Auto`] by default.
    pub format_hint: TrajectoryFormatHint,
    /// Limits applied before allocation, scanning, and seeking.
    pub limits: TrajectoryIoLimits,
    /// The name of the source in errors. Unset by default: path readers then
    /// name the path, and codec readers the format's stream, such as
    /// `xyz stream`.
    pub source_label: Option<String>,
    /// Options for the XYZ reader.
    pub xyz_options: xyz::XyzReadOptions,
    /// Options for the DCD reader.
    pub dcd_options: dcd::DcdReadOptions,
    /// Options for the TRR reader.
    pub trr_options: trr::TrrReadOptions,
    /// Options for the XTC reader.
    pub xtc_options: xtc::XtcReadOptions,
    /// Whether the file may still be growing: a writer, such as a running
    /// simulation in another process, is appending frames to it. False by
    /// default.
    ///
    /// Indexed readers of a growing file take a partially written final
    /// frame as not yet written rather than as corruption: they index the
    /// complete frames before it and report the bytes after them as
    /// [`pending`](super::IndexedFileTrajectoryReader::pending_byte_count),
    /// and [`refresh`](super::IndexedFileTrajectoryReader::refresh) indexes
    /// it once it is complete. Corrupt data is still an error wherever it
    /// lies. XYZ lines count only once their line break is written, so a
    /// growing XYZ file's last line must end in one.
    /// A file that holds no complete frame yet, or for DCD no complete
    /// header, fails to open with [`TrajectoryIoErrorKind::Incomplete`].
    ///
    /// Without it, a partial final frame is an error, as for a complete
    /// file. Sequential readers and [`read_structure_set`](super::read_structure_set)
    /// ignore it.
    ///
    /// [`TrajectoryIoErrorKind::Incomplete`]: crate::TrajectoryIoErrorKind::Incomplete
    pub growing: bool,
    /// The bytes of a frame index the host cached, as
    /// [`TrajectoryFrameIndex::to_bytes`](super::TrajectoryFrameIndex::to_bytes)
    /// gives them, from which
    /// [`open_indexed_trajectory`](super::open_indexed_trajectory) opens the
    /// file without scanning the frames it indexes. Unset by default: the
    /// file is scanned.
    ///
    /// A frame index is a cache: bytes of another version, damaged bytes,
    /// an index of another file or of bytes that changed since, and an
    /// index that disagrees with these options, such as a DCD index built
    /// under another time policy, are ignored, and the file is scanned.
    /// Sequential readers and
    /// [`read_structure_set`](super::read_structure_set) ignore it.
    pub frame_index: Option<Arc<[u8]>>,
}

/// Shows a cached frame index by its length.
impl fmt::Debug for TrajectoryOpenOptions {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("TrajectoryOpenOptions")
            .field("format_hint", &self.format_hint)
            .field("limits", &self.limits)
            .field("source_label", &self.source_label)
            .field("xyz_options", &self.xyz_options)
            .field("dcd_options", &self.dcd_options)
            .field("trr_options", &self.trr_options)
            .field("xtc_options", &self.xtc_options)
            .field("growing", &self.growing)
            .field(
                "frame_index",
                &self
                    .frame_index
                    .as_ref()
                    .map(|index| format!("{} bytes", index.len())),
            )
            .finish()
    }
}

impl Default for TrajectoryOpenOptions {
    fn default() -> Self {
        Self {
            format_hint: TrajectoryFormatHint::Auto,
            limits: TrajectoryIoLimits::default(),
            source_label: None,
            xyz_options: xyz::XyzReadOptions::default(),
            dcd_options: dcd::DcdReadOptions::default(),
            trr_options: trr::TrrReadOptions::default(),
            xtc_options: xtc::XtcReadOptions::default(),
            growing: false,
            frame_index: None,
        }
    }
}

impl From<xyz::XyzReadOptions> for TrajectoryOpenOptions {
    fn from(xyz_options: xyz::XyzReadOptions) -> Self {
        Self {
            xyz_options,
            ..Self::default()
        }
    }
}

impl From<dcd::DcdReadOptions> for TrajectoryOpenOptions {
    fn from(dcd_options: dcd::DcdReadOptions) -> Self {
        Self {
            dcd_options,
            ..Self::default()
        }
    }
}

impl From<trr::TrrReadOptions> for TrajectoryOpenOptions {
    fn from(trr_options: trr::TrrReadOptions) -> Self {
        Self {
            trr_options,
            ..Self::default()
        }
    }
}

impl From<xtc::XtcReadOptions> for TrajectoryOpenOptions {
    fn from(xtc_options: xtc::XtcReadOptions) -> Self {
        Self {
            xtc_options,
            ..Self::default()
        }
    }
}

/// Configuration of [`open_indexed_trajectory`](super::open_indexed_trajectory):
/// the open options, and the cancellation and progress of the scan.
///
/// [`Default`] opens with [`TrajectoryOpenOptions::default`], without
/// cancellation or progress.
#[derive(Debug, Clone, Default)]
pub struct IndexedOpenOptions {
    /// The format policies, limits, and cached index of the open.
    pub open: TrajectoryOpenOptions,
    /// The cancellation the scan polls, before the first frame and after
    /// every verified frame; once it is requested the open fails with
    /// [`TrajectoryIoErrorKind::Cancelled`](crate::TrajectoryIoErrorKind::Cancelled).
    /// Unset by default.
    pub cancellation: Option<Cancellation>,
    /// The callback that follows the scan. Its progress counts the bytes
    /// verified, headers included, of the file's size when it was opened,
    /// and its items the frames indexed so far. From a cached index the scan
    /// reads only the appended bytes: progress counts from the end of the
    /// indexed ones, and items count every frame indexed so far, the
    /// imported ones included. When the index does not fit, progress starts
    /// again for the scan of the whole file. Unset by default.
    pub progress: Option<ProgressCallback>,
}

impl From<TrajectoryOpenOptions> for IndexedOpenOptions {
    fn from(open: TrajectoryOpenOptions) -> Self {
        Self {
            open,
            ..Self::default()
        }
    }
}

impl TrajectoryOpenOptions {
    /// The label of a path reader's errors about `path`.
    pub(super) fn path_label(&self, path: &Path) -> String {
        self.source_label
            .clone()
            .unwrap_or_else(|| path.display().to_string())
    }

    /// The source a codec reader of `format` reads from.
    pub(super) fn read_source(&self, format: TrajectoryFormat) -> ReadSource {
        ReadSource {
            label: self
                .source_label
                .clone()
                .unwrap_or_else(|| stream_label(format)),
            limits: self.limits.clone(),
        }
    }
}

/// The label of a format's stream when the caller sets none.
pub(super) fn stream_label(format: TrajectoryFormat) -> String {
    format!("{} stream", format.name().to_ascii_lowercase())
}

/// What a codec reader names in errors and the limits it reads within.
#[derive(Debug, Clone)]
pub(crate) struct ReadSource {
    pub(crate) label: String,
    pub(crate) limits: TrajectoryIoLimits,
}
