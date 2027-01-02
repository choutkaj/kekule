//! Which format a structure file holds, and what the writers and readers of
//! several formats share.
//!
//! [`detect_structure_format`] names the [`StructureFormat`] of a file or of
//! pasted text from its name and its first bytes, so a host picks the format
//! module that reads it. The `kekule-traj` crate tells trajectory files
//! apart. Reading or writing a structure file by its name, which needs every
//! format's codec, native included, is `kekule::formats::read_structure` and
//! `write_structure`.
//!
//! ```
//! use kekule::formats::{detect_structure_format, StructureFormat};
//!
//! let text = "HEADER    HYDROLASE\nATOM      1  N   GLY A   1      0.000   0.000   0.000  1.00  0.00           N\n";
//! assert_eq!(detect_structure_format("", text.as_bytes()), Some(StructureFormat::Pdb));
//! assert_eq!(StructureFormat::Pdb.name(), "PDB");
//! ```
//!
//! The options and reports the mmCIF and PDB readers share are
//! [`interpretation`](crate::interpretation)'s.
use std::path::Path;

use crate::xyz::frame::looks_like_xyz;
use kekule_chem::smiles::parses_as_smiles_record;

pub(crate) mod residue_bonds;
pub(crate) mod staged_coordinates;
pub(crate) mod write_policy;

/// The file name extension of a file in the native format, without its dot.
/// Readers identify the format by its first bytes, not by the name.
pub const NATIVE_FILE_EXTENSION: &str = "kekule";

/// The eight bytes every file in the native format starts with, by which
/// [`detect_structure_format`] knows it.
///
/// The non-ASCII first byte and the CR LF, EOF, and LF bytes detect
/// text-mode transfer damage, as in PNG.
pub const NATIVE_MAGIC: [u8; 8] = [0x8B, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A];

/// A file format that holds structures, as
/// [`detect_structure_format`] names it.
///
/// Trajectory formats that carry coordinates without chemistry are
/// trajectory formats of the `kekule-traj` crate; XYZ is both.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StructureFormat {
    /// SMILES and CXSMILES records, one per line ([`kekule_chem::smiles`]).
    Smiles,
    /// One V2000 or V3000 Molfile ([`molfile`](crate::molfile)).
    Molfile,
    /// SD files, one or more Molfile records ([`sdf`](crate::sdf)).
    Sdf,
    /// mmCIF data blocks with atom sites ([`mmcif`](crate::mmcif)).
    Mmcif,
    /// PDB entries ([`pdb`](crate::pdb)).
    Pdb,
    /// XYZ frames ([`xyz`](crate::xyz)).
    Xyz,
    /// A Chemical Component Dictionary entry, CIF with `_chem_comp_atom`
    /// and no atom sites ([`components`](crate::components)).
    Component,
    /// Kekule's native binary format (`kekule::native`).
    Native,
}

kekule_core::named_enum! {
    /// The format's usual name, such as `mmCIF`.
    StructureFormat, "structure format", {
        Smiles => "SMILES",
        Molfile => "Molfile",
        Sdf => "SDF",
        Mmcif => "mmCIF",
        Pdb => "PDB",
        Xyz => "XYZ",
        Component => "chemical component",
        Native => "native",
    }
}

/// The structure format of a file or of pasted text: from the extension of
/// `name` when it names one, else from the content `bytes` start with.
///
/// `name` is a file name or path, or empty for text without one. `bytes`
/// is the start of the content, or all of it; a few kilobytes decide every
/// format the content names. A `.cif` file is a [`StructureFormat::Component`]
/// when its content has `_chem_comp_atom` items and no `_atom_site` ones,
/// and mmCIF otherwise.
///
/// Without an extension that names a format, the content decides, in this
/// order: the native format's magic bytes; a CIF data block or atom-site
/// items, as above; PDB `ATOM`, `HETATM` or `HEADER` records; a Molfile's
/// `M  END` line or `V2000`/`V3000` counts line, SDF when a `$$$$` line
/// follows; an XYZ atom count, comment and atom line; and last a first line
/// whose first word reads as SMILES. `None` when nothing matches, or for
/// content that is neither native nor UTF-8 text.
///
/// Nothing is parsed beyond what tells the formats apart, so a detected
/// format can still fail to read.
///
/// ```
/// use kekule::formats::{detect_structure_format, StructureFormat};
///
/// assert_eq!(detect_structure_format("1abc.cif", b""), Some(StructureFormat::Mmcif));
/// let pasted = b"3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n";
/// assert_eq!(detect_structure_format("", pasted), Some(StructureFormat::Xyz));
/// assert_eq!(detect_structure_format("", b"CCO ethanol"), Some(StructureFormat::Smiles));
/// assert_eq!(detect_structure_format("notes.txt", b"Hello, world."), None);
/// ```
pub fn detect_structure_format(name: &str, bytes: &[u8]) -> Option<StructureFormat> {
    let text = utf8_prefix(bytes);
    if let Some(format) = extension_format(name) {
        return Some(match format {
            StructureFormat::Mmcif if text.is_some_and(is_component) => StructureFormat::Component,
            format => format,
        });
    }
    if bytes.starts_with(&NATIVE_MAGIC) {
        return Some(StructureFormat::Native);
    }
    content_format(text?)
}

/// The format a file extension names.
fn extension_format(name: &str) -> Option<StructureFormat> {
    let extension = Path::new(name).extension()?.to_str()?.to_ascii_lowercase();
    Some(match extension.as_str() {
        "smi" | "smiles" | "cxsmi" | "cxsmiles" => StructureFormat::Smiles,
        "mol" => StructureFormat::Molfile,
        "sdf" | "sd" => StructureFormat::Sdf,
        "cif" | "mmcif" => StructureFormat::Mmcif,
        "pdb" | "ent" => StructureFormat::Pdb,
        "xyz" => StructureFormat::Xyz,
        extension if extension == NATIVE_FILE_EXTENSION => StructureFormat::Native,
        _ => return None,
    })
}

/// The longest prefix of `bytes` that is UTF-8 text, or `None` for content
/// that is not text: a prefix may end within a character.
fn utf8_prefix(bytes: &[u8]) -> Option<&str> {
    match std::str::from_utf8(bytes) {
        Ok(text) => Some(text),
        // A character the prefix cuts is at most 3 bytes from its end.
        Err(error) if error.error_len().is_none() && bytes.len() - error.valid_up_to() < 4 => {
            std::str::from_utf8(&bytes[..error.valid_up_to()]).ok()
        }
        Err(_) => None,
    }
}

/// Whether a CIF text is a component entry: component atoms and no atom
/// sites.
fn is_component(text: &str) -> bool {
    let mut component = false;
    for line in text.lines() {
        if starts_with_ignoring_case(line, "_atom_site.") {
            return false;
        }
        component |= starts_with_ignoring_case(line, "_chem_comp_atom.");
    }
    component
}

/// The format the content of a text without a known extension shows.
fn content_format(text: &str) -> Option<StructureFormat> {
    let first = text.lines().map(str::trim).find(|line| !line.is_empty())?;
    // CIF keywords and data names are case-insensitive.
    if starts_with_ignoring_case(first, "data_")
        || text.lines().any(|line| {
            starts_with_ignoring_case(line, "_atom_site.")
                || starts_with_ignoring_case(line, "_chem_comp_atom.")
        })
    {
        return Some(match is_component(text) {
            true => StructureFormat::Component,
            false => StructureFormat::Mmcif,
        });
    }
    if text.lines().any(|line| {
        line.starts_with("ATOM  ") || line.starts_with("HETATM") || line.starts_with("HEADER ")
    }) {
        return Some(StructureFormat::Pdb);
    }
    if text
        .lines()
        .any(|line| line.starts_with("M  END") || line.contains("V2000") || line.contains("V3000"))
    {
        return Some(match text.lines().any(|line| line.trim() == "$$$$") {
            true => StructureFormat::Sdf,
            false => StructureFormat::Molfile,
        });
    }
    if looks_like_xyz(text.as_bytes()) {
        return Some(StructureFormat::Xyz);
    }
    let word = first.split_whitespace().next()?;
    parses_as_smiles_record(word).then_some(StructureFormat::Smiles)
}

fn starts_with_ignoring_case(line: &str, prefix: &str) -> bool {
    line.get(..prefix.len())
        .is_some_and(|start| start.eq_ignore_ascii_case(prefix))
}
