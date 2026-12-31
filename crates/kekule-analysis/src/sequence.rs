//! Alignment of chain sequences.

mod alignment;
pub(crate) use alignment::scores_alike;
pub use alignment::{align, SequenceAlignment, SequenceScoring};
