//! Detecting a structure file's format, and reading or writing one in a single
//! call.
//!
//! [`detect_structure_format`] names the [`StructureFormat`] of a file or of
//! pasted text from its name and its first bytes, so a host picks the format
//! module that reads it. The `kekule-traj` crate tells trajectory
//! files apart. [`read_structure`] and [`write_structure`] read or write a
//! structure file in one call, in the format its name or content shows.
//!
//! ```
//! use kekule::formats::{detect_structure_format, StructureFormat};
//!
//! let text = "HEADER    HYDROLASE\nATOM      1  N   GLY A   1      0.000   0.000   0.000  1.00  0.00           N\n";
//! assert_eq!(detect_structure_format("", text.as_bytes()), Some(StructureFormat::Pdb));
//! assert_eq!(StructureFormat::Pdb.name(), "PDB");
//! ```

mod detect;
mod files;
pub use detect::{detect_structure_format, StructureFormat};
pub use files::{read_structure, write_structure, StructureFileError, StructureFileErrorKind};
