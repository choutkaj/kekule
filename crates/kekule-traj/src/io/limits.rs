use crate::trajectory::reason::Reason;
use crate::{TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
use kekule_core::diagnostics::{LimitExceeded, Resource};

/// Limits applied before attacker-controlled allocation, scanning, or seeking.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TrajectoryIoLimits {
    /// Largest atom count a file header or frame may declare; default 10 000 000.
    pub max_atoms: usize,
    /// Largest number of frames read or indexed from one stream; default
    /// 100 000 000.
    pub max_frames: usize,
    /// Largest encoded size of one frame in bytes; default 4 GiB.
    pub max_frame_bytes: u64,
    /// Largest declared size of one header or data record in bytes; default
    /// 4 GiB.
    pub max_record_bytes: u64,
    /// Combined retained capacities of private decode and validation buffers.
    /// A frame's dense arrays count as one value per atom even when a read
    /// allocates them anew, so a frame passes or fails the same way whatever
    /// the reader read before. Sequential and indexed access share this
    /// budget; index offsets are bounded separately by `max_index_entries`
    /// and `max_index_bytes`.
    pub max_scratch_bytes: usize,
    /// Largest number of frame offsets an indexed reader stores; default
    /// 100 000 000.
    pub max_index_entries: usize,
    /// Largest memory in bytes an indexed reader's offset table may occupy;
    /// default 800 000 000. Frame times and steps, where the format records
    /// them, are tables of the same length and size.
    pub max_index_bytes: usize,
    /// Longest text line, such as an XYZ atom line or TRR version string, in
    /// bytes; default 1 MiB.
    pub max_text_line_bytes: usize,
    /// Longest XYZ comment line in bytes; default 1 MiB.
    pub max_comment_bytes: usize,
    /// Bytes inspected when detecting a format from content; default 4096.
    pub max_detection_bytes: usize,
}

/// Retained vector storage, including spare capacity.
pub(super) fn scratch_bytes<T>(values: &Vec<T>) -> Option<usize> {
    values.capacity().checked_mul(std::mem::size_of::<T>())
}

/// The storage of a dense array once a read fills it with `len` values: its
/// capacity, or `len` values when the array is smaller, as it is after the
/// reader gave its storage to a geometry. A limit counted this way does not
/// depend on what the reader read before.
pub(super) fn filled_bytes<T>(values: &Vec<T>, len: usize) -> Option<usize> {
    values
        .capacity()
        .max(len)
        .checked_mul(std::mem::size_of::<T>())
}

/// Reserves only after accounting for every other simultaneously live buffer.
/// The error factory keeps format-specific context out of the allocation logic.
pub(super) fn reserve_scratch<T>(
    values: &mut Vec<T>,
    required_capacity: usize,
    other_bytes: Option<usize>,
    limit: usize,
    error: impl Fn(Reason) -> TrajectoryIoError,
) -> Result<(), TrajectoryIoError> {
    let fits = |capacity: usize| {
        capacity
            .checked_mul(std::mem::size_of::<T>())
            .and_then(|bytes| other_bytes.and_then(|other| bytes.checked_add(other)))
            .is_some_and(|bytes| bytes <= limit)
    };
    if !fits(values.capacity().max(required_capacity)) {
        return Err(error(Reason::owned(format!(
            "The buffers would exceed their limit of {limit} bytes."
        ))));
    }
    if values.capacity() < required_capacity {
        values
            .try_reserve_exact(required_capacity - values.len())
            .map_err(|_| error(Reason::new("Cannot allocate the buffers.")))?;
        // Vec permits an allocator to provide more capacity than requested.
        if !fits(values.capacity()) {
            *values = Vec::new();
            return Err(error(Reason::owned(format!(
                "The allocated buffers exceed their limit of {limit} bytes."
            ))));
        }
    }
    Ok(())
}

impl Default for TrajectoryIoLimits {
    fn default() -> Self {
        Self {
            max_atoms: 10_000_000,
            max_frames: 100_000_000,
            max_frame_bytes: 4 * 1024 * 1024 * 1024,
            max_record_bytes: 4 * 1024 * 1024 * 1024,
            max_scratch_bytes: usize::try_from(4_u64 * 1024 * 1024 * 1024).unwrap_or(usize::MAX),
            max_index_entries: 100_000_000,
            max_index_bytes: 800_000_000,
            max_text_line_bytes: 1_048_576,
            max_comment_bytes: 1_048_576,
            max_detection_bytes: 4096,
        }
    }
}

/// The limit a frame index of `current_entries` frames exceeds by indexing
/// one more frame: the frame limit, the index entry limit, or the frames the
/// index byte limit holds.
pub(crate) fn projected_index_limit(
    current_entries: usize,
    limits: &TrajectoryIoLimits,
) -> Option<LimitExceeded> {
    let projected_entries = current_entries.saturating_add(1);
    if current_entries >= limits.max_frames {
        return Some(LimitExceeded::new(
            Resource::Frames,
            limits.max_frames,
            projected_entries,
        ));
    }
    if projected_entries > limits.max_index_entries || current_entries == usize::MAX {
        return Some(LimitExceeded::new(
            Resource::Frames,
            limits.max_index_entries,
            projected_entries,
        ));
    }
    let byte_capacity = limits.max_index_bytes / std::mem::size_of::<u64>();
    if projected_entries > byte_capacity {
        return Some(LimitExceeded::new(
            Resource::Frames,
            byte_capacity,
            projected_entries,
        ));
    }
    None
}

/// A byte limit of `limit` exceeded by `observed` bytes, saturating where
/// the platform's address range is smaller.
pub(crate) fn exceeded_bytes(limit: u64, observed: u64) -> LimitExceeded {
    let size = |bytes: u64| usize::try_from(bytes).unwrap_or(usize::MAX);
    LimitExceeded::new(Resource::RecordBytes, size(limit), size(observed))
}

pub(super) fn index_hard_capacity(limits: &TrajectoryIoLimits) -> usize {
    limits
        .max_frames
        .min(limits.max_index_entries)
        .min(limits.max_index_bytes / std::mem::size_of::<u64>())
}

pub(super) fn next_index_capacity(
    current_entries: usize,
    current_capacity: usize,
    hard_capacity: usize,
) -> Option<usize> {
    if current_entries < current_capacity {
        return None;
    }
    let minimum = current_entries.checked_add(1)?;
    if minimum > hard_capacity {
        return None;
    }
    let geometric = if current_capacity == 0 {
        8
    } else {
        current_capacity.saturating_mul(2)
    };
    Some(geometric.max(minimum).min(hard_capacity))
}

pub(crate) fn reserve_index_for_push(
    offsets: &mut Vec<u64>,
    limits: &TrajectoryIoLimits,
    format: TrajectoryFormat,
    source_label: &str,
    frame: usize,
) -> Result<(), TrajectoryIoError> {
    if offsets.len() < offsets.capacity() {
        return Ok(());
    }
    let hard_capacity = index_hard_capacity(limits);
    let Some(target_capacity) =
        next_index_capacity(offsets.len(), offsets.capacity(), hard_capacity)
    else {
        return Err(TrajectoryIoError::codec(
            TrajectoryIoErrorKind::LimitExceeded,
            TrajectoryIoOperation::Index,
            Some(format),
        )
        .with_source_label(source_label)
        .with_frame(frame)
        .with_reason(Reason::owned(format!(
            "The frame index is full at {hard_capacity} frames."
        ))));
    };
    offsets
        .try_reserve_exact(target_capacity.saturating_sub(offsets.len()))
        .map_err(|_| {
            TrajectoryIoError::codec(
                TrajectoryIoErrorKind::LimitExceeded,
                TrajectoryIoOperation::Index,
                Some(format),
            )
            .with_source_label(source_label)
            .with_frame(frame)
            .with_reason(Reason::new("Cannot allocate the frame index."))
        })
}

#[cfg(test)]
mod tests;
