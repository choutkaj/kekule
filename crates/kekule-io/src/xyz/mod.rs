//! XYZ reading, structure sets of frames, and writing.
//!
//! An XYZ file is a sequence of frames, each an atom count, a comment line,
//! and one element and three coordinates per atom. It states no bonds, so
//! reading infers connectivity from interatomic distances and
//! covalent radii (Cordero et al. 2008), with the tolerances and fallback
//! radius [`XyzInterpretationReport`] states.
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
//! [`read`] reads one frame as a [`Structure`](kekule_core::structure::Structure);
//! [`parse`] and [`XyzDocument::interpret_structure_set`] read several
//! frames of the same atoms as a
//! [`StructureSet`](kekule_core::structure::StructureSet) without an order, and
//! every frame must infer the same bonds. Atom lines keep their source
//! order as dense atom order, so the XYZ trajectory reader of `kekule-traj`
//! can stream the frames of the same file against the interpreted
//! topology. Both read frames with one grammar, [`frame`], so the same text
//! fails in both for the same reason.
//!
//! [`write()`] writes a structure as one frame or a structure set as one
//! frame per geometry, in dense atom order, so the file interprets back to
//! the same atoms. A writer that streams frames, such as the XYZ trajectory
//! writer, uses an [`XyzFrameWriter`], which checks each frame as
//! [`write()`] checks a structure.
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
// XYZ: reading one frame with inferred bonds, multi-frame structure sets,
// and writing.
mod document;
pub(crate) mod entry_points;
pub mod frame;
pub(crate) mod interpret;
pub(crate) mod write;

pub(crate) use document::{parse_xyz_reader, parse_xyz_str};
pub use document::{XyzAtom, XyzDocument, XyzFrame, XyzFrames, XyzParseOptions};
pub use interpret::{
    XyzFrameSelection, XyzInferredBond, XyzInterpretationReport, XyzRead, XyzReadOptions,
    XyzStructureSetInterpretOptions, XyzStructureSetInterpretation, DEFAULT_XYZ_MAX_ATOM_CONTACTS,
};
pub use write::{XyzFrameWriter, XyzSource, XyzWriteOptions};

pub use entry_points::{frames, frames_with};
pub use entry_points::{parse, parse_with};
pub use entry_points::{parse_reader, parse_reader_with};
pub use entry_points::{read, read_record, read_record_with};
pub use entry_points::{write, write_with};
pub use entry_points::{write_to, write_to_with};
