//! The failure vocabulary every layer shares: cancellation, resource limits,
//! payloads for facts that several areas report, and the wording of messages.
//! [`diagnostics`](crate::diagnostics) publishes the public items.

mod cancellation;
mod chain;
mod limits;
mod payloads;
mod wording;

pub use cancellation::{Cancellation, Cancelled};
pub use chain::ErrorChain;
pub use limits::{LimitExceeded, Resource};
pub use payloads::{
    CapacityExceeded, Countable, IndexOutOfRange, LengthMismatch, TopologyMismatch, UnknownName,
};
pub(crate) use wording::{counted, listed, Capitalized, Count};
