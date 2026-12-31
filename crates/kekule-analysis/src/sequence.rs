//! The `sequence` items of this crate.
mod alignment;
pub(crate) use alignment::scores_alike;
pub use alignment::{align, SequenceAlignment, SequenceScoring};
