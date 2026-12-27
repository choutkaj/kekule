//! Which structure format a file holds.
//!
//! [`detect_structure_format`] names the [`StructureFormat`] of a file or
//! of pasted text from its name and its first bytes, so a host picks the
//! format module that reads it. Trajectory files are told apart by
//! [`detect_trajectory_format`](crate::traj::io::detect_trajectory_format).
//!
//! ```
//! use kekule::formats::{detect_structure_format, StructureFormat};
//!
//! let text = "HEADER    HYDROLASE\nATOM      1  N   GLY A   1      0.000   0.000   0.000  1.00  0.00           N\n";
//! assert_eq!(detect_structure_format("", text.as_bytes()), Some(StructureFormat::Pdb));
//! assert_eq!(StructureFormat::Pdb.name(), "PDB");
//! ```

pub use crate::io::{detect_structure_format, StructureFormat};
