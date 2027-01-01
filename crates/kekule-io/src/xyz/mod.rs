//! XYZ reading and writing of one structure, and the XYZ frame grammar.
//!
//! An XYZ file is a sequence of frames, each an atom count, a comment line,
//! and one element and three coordinates per atom. It states no bonds, so
//! reading infers connectivity from interatomic distances and
//! covalent radii (Cordero et al. 2008), with the tolerances and fallback
//! radius [`XyzRead`] states.
//!
//! Reading never guesses chemistry the file does not state. Every
//! inferred bond is single, except that a bond between a metal and a
//! non-metal is dative, as for PDB `CONECT` records; bond orders, formal
//! charges, radicals, and stereo are not assigned unless
//! [`XyzReadOptions::bond_orders`] asks to perceive them. XYZ
//! lists every atom, so every atom has a fixed implicit hydrogen count of
//! zero and perception never adds hydrogens. Each connected component is one molecule, under a synthetic
//! hierarchy of one `UNL` residue per molecule in chain `A`. The read
//! lists every inferred bond with its distance and cutoff, atoms that used
//! the fallback radius, atoms too close to bond, and omitted content. The
//! comment line is kept verbatim and not interpreted, and columns after the
//! coordinates, such as extended XYZ properties, are rejected unless
//! [`XyzReadOptions::lenient`] reports them as omitted.
//!
//! [`read`] reads one frame as a [`Structure`](kekule_core::structure::Structure):
//! the only frame of the text. [`read_record_with`] takes options, among
//! them [`XyzReadOptions::frame`], which selects one of several frames. Atom lines keep their source order as dense atom
//! order. Multi-frame XYZ is read only by `kekule-traj`, against a caller's
//! topology: read one frame with [`read_record_with`] and
//! [`XyzFrameSelection::First`] for the topology, then stream the file's
//! frames against it with the XYZ trajectory readers of `kekule-traj`
//! (`kekule_traj::io::read_structure_set`, `XyzReader`, or
//! `IndexedXyzReader`). Both read frames with one grammar, [`frame`], so the
//! same text fails in both for the same reason. A trajectory reader checks
//! that each frame lists the topology's elements; it does not infer bonds
//! again for every frame.
//!
//! [`write()`] writes a structure as one frame, in dense atom order, so the
//! file interprets back to the same atoms. A writer that streams frames,
//! such as the XYZ trajectory writer of `kekule-traj`, which writes the
//! geometries of a structure set as frames, uses an [`XyzFrameWriter`],
//! which checks each frame as [`write()`] checks a structure.
//!
//! ```
//! use kekule::molecule::BondOrder;
//! use kekule::xyz;
//!
//! let text = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";
//! let read = xyz::read_record(text)?;
//! assert_eq!(read.structure.topology().molecule_count(), 1);
//! assert_eq!(read.comment, "water");
//! assert_eq!(read.inferred_bonds.len(), 2);
//! assert!(read
//!     .inferred_bonds
//!     .iter()
//!     .all(|bond| bond.order == BondOrder::Single));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// XYZ: reading one frame with inferred bonds, writing one structure, and the
// frame grammar that the trajectory codecs of `kekule-traj` share.
mod document;
pub(crate) mod entry_points;
#[doc(hidden)]
pub mod frame;
pub(crate) mod interpret;
pub(crate) mod write;

pub use interpret::{
    XyzFrameSelection, XyzInferredBond, XyzRead, XyzReadOptions, DEFAULT_XYZ_MAX_ATOM_CONTACTS,
};
pub use write::{XyzFrameWriter, XyzSource, XyzWriteOptions};

pub use entry_points::{read, read_record, read_record_with};
pub use entry_points::{write, write_with};
pub use entry_points::{write_to, write_to_with};
