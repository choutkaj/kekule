//! The native kekule format, and reading or writing a structure file by its
//! name.
//!
//! Most users depend on [`kekule`](https://docs.rs/kekule), which re-exports
//! this crate and the ones below it under one path per module.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

pub mod files;
pub mod native;

#[cfg(test)]
mod test_fixtures;
