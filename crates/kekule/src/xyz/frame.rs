//! The frame grammar of XYZ text, for readers that supply their own lines.
//!
//! A frame is an atom-count line holding a positive whole number, a comment
//! line, and that many atom lines, each an element token, three coordinates,
//! and optionally further columns ([`AtomLine`]). Blank lines may follow the
//! last frame, and nothing else may follow them. [`read_frame`] reads one
//! frame from a reader's [`FrameLines`] into its [`FrameSink`], so each
//! reader applies its own limits and errors while every reader of XYZ, the
//! document parser of [`crate::xyz`] and the trajectory readers of
//! `kekule-traj`, accepts and rejects the same text. [`XyzFault`] words each
//! fault once for all of them.
//!
//! ```
//! use kekule::math::Point3;
//! use kekule::xyz::frame::{self, AtomLine, FrameLine, FrameLines, FrameSink, LineRole, XyzFault};
//!
//! struct Lines<'a>(std::str::Lines<'a>);
//!
//! impl FrameLines for Lines<'_> {
//!     type Error = String;
//!     fn next_line(&mut self, _role: LineRole) -> Result<Option<&str>, String> {
//!         Ok(self.0.next())
//!     }
//! }
//!
//! #[derive(Default)]
//! struct Positions(Vec<Point3>);
//!
//! impl FrameSink for Positions {
//!     type Error = String;
//!     fn reject(&mut self, fault: XyzFault, line: Option<FrameLine>) -> String {
//!         fault.in_frame(line).to_string()
//!     }
//!     fn count(&mut self, count: usize) -> Result<(), String> {
//!         // The count is file input: limit it before reserving for it.
//!         if count > 1_000 {
//!             return Err(format!("The frame declares {count} atoms, more than 1000."));
//!         }
//!         self.0.reserve(count);
//!         Ok(())
//!     }
//!     fn comment(&mut self, _comment: &str) -> Result<(), String> {
//!         Ok(())
//!     }
//!     fn atom(&mut self, _line: FrameLine, _atom: usize, parsed: AtomLine<'_>) -> Result<(), String> {
//!         self.0.push(parsed.position());
//!         Ok(())
//!     }
//! }
//!
//! let mut lines = Lines("1\nhelium\nHe 1.0 2.0 3.0\n".lines());
//! let mut positions = Positions::default();
//! assert!(frame::read_frame(&mut lines, &mut positions)?);
//! assert_eq!(positions.0, [Point3::new(1.0, 2.0, 3.0)]);
//! assert!(!frame::read_frame(&mut lines, &mut positions)?);
//! # Ok::<(), String>(())
//! ```

pub use crate::io::xyz::atom_line::{looks_like_xyz, AtomLine};
pub use crate::io::xyz::frame::{
    read_frame, read_tail, AtomLineFault, FrameLine, FrameLines, FrameSink, LineRole, XyzFault,
    XyzFaultAt,
};
