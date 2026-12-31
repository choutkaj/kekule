//! The public mmCIF entry points that `crate::mmcif` re-exports.

use super::write::write_mmcif_to;
use crate::mmcif::cif::{MmcifDocument, MmcifParseOptions};
use crate::mmcif::{MmcifBlockSource, MmcifWriteOptions};
use kekule_core::diagnostics::FormatError;

/// Parses a structural mmCIF data document without assigning molecular
/// meaning. `options` sets the syntax and resource limits.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds `options`,
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for malformed CIF, and
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// for contradictory structure, such as a repeated block or item.
pub fn parse_str(input: &str, options: MmcifParseOptions) -> Result<MmcifDocument, FormatError> {
    crate::mmcif::cif::parse_mmcif_str(input, options)
}

/// Reads and parses CIF/mmCIF text from `reader`.
///
/// # Errors
///
/// As [`parse_str`]. The configured byte limit is enforced while reading,
/// before the input is held in memory; a read failure or non-UTF-8 input
/// fails with [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn parse_reader(
    reader: impl std::io::Read,
    options: MmcifParseOptions,
) -> Result<MmcifDocument, FormatError> {
    crate::mmcif::cif::parse_mmcif_reader(reader, options)
}

/// Writes one data block per source and returns the text with a
/// [`WriteReport`](kekule_core::diagnostics::WriteReport) of what the options
/// chose to omit, summed over the blocks.
///
/// Sources convert from structures (one block), structure sets (one
/// multi-model block), and interpretations (keeping their provenance).
/// Entity kinds derive from canonical topology classification unless a
/// source carries explicit classifications or provenance
/// ([`MmcifBlockSource`]). Blocks are named by
/// [`MmcifWriteOptions::block_name`], numbered when there are several,
/// unless [`MmcifBlockSource::block_name`] names them.
///
/// As the PDB's own files do, a block states only the bonds its reader
/// cannot derive. A residue whose bundled component template, or the
/// protonation variant its hydrogens select, gives it exactly its bonds is
/// left to the template, and the peptide or phosphodiester link between
/// residues adjacent in sequence is left to polymer linkage when it lies
/// within bonding distance in the written coordinates. The bonds of a
/// component without such a template, such as a ligand or a structure read
/// from XYZ, are `_chem_comp_bond` rows, with aromatic and
/// metal-coordination flags, when all its residues bond alike. Every other
/// bond is a `_struct_conn` row: links between residues, dative bonds
/// between residues or without a metal, and the bonds of components whose
/// residues differ. Reading the block back
/// gives every bond with its order, though bonds may come back in another
/// order within a molecule, and residues in the order of their first atoms,
/// so a residue whose atoms an edit appends reads back after its chain's other
/// residues;
/// [`Topology::in_hierarchy_order`](kekule_core::topology::Topology::in_hierarchy_order)
/// puts the atoms in chain order first. Each partner is selected by label and author
/// sequence numbers, so that waters of one asym are told apart.
///
/// Metal coordination between residues is no bond of the structure: the
/// source's provenance keeps it
/// ([`StructureProvenance::coordination`](crate::provenance::StructureProvenance::coordination)).
/// A block written with its provenance states it as `metalc` rows; a block
/// written from a structure alone has none. A record whose partners the
/// structure no longer has as the provenance recorded them is left out and
/// counted as
/// [`WriteOmission::Coordination`](kekule_core::diagnostics::WriteOmission::Coordination).
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// when mmCIF cannot hold the content, and `Inconsistent`,
/// `InvalidReference` or `InvalidValue` when a source's classifications or
/// provenance do not fit its topology, and `InvalidValue` when two blocks
/// would share a name, or when [`MmcifWriteOptions::block_name`] or
/// [`MmcifBlockSource::block_name`] is not a valid block name
/// ([`MmcifWriteErrorKind::InvalidBlockName`](crate::mmcif::MmcifWriteErrorKind::InvalidBlockName))
/// or [`MmcifWriteOptions::coordinate_precision`] exceeds 15
/// ([`MmcifWriteErrorKind::CoordinatePrecisionTooLarge`](crate::mmcif::MmcifWriteErrorKind::CoordinatePrecisionTooLarge)).
/// A source whose [`MmcifBlockSource::perception`] was computed for another
/// topology layout fails with kind `Inconsistent` and a
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// source. These checks run before anything is written.
///
/// ```no_run
/// use kekule::mmcif::{self, MmcifBlockSource, MmcifWriteOptions};
/// # fn example(structure: &kekule::structure::Structure, other: &kekule::structure::Structure,
/// #     interpretation: &kekule::formats::StructureInterpretation)
/// #     -> Result<(), kekule::diagnostics::FormatError> {
/// let (one, _) = mmcif::write([structure], MmcifWriteOptions::default())?;
/// let (two, _) = mmcif::write([structure, other], MmcifWriteOptions::default())?;
/// let (faithful, _) = mmcif::write([interpretation], MmcifWriteOptions::default())?;
/// # let _ = (one, two, faithful);
/// # Ok(())
/// # }
/// ```
pub fn write<'a, B: Into<MmcifBlockSource<'a>>>(
    blocks: impl IntoIterator<Item = B>,
    options: MmcifWriteOptions,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    let mut output = Vec::new();
    let report = write_mmcif_to(&mut output, blocks, options)?;
    let text = String::from_utf8(output).expect("mmCIF writer emits UTF-8");
    Ok((text, report))
}

/// Streams the blocks [`write()`] would return and returns its report.
/// Values reach `writer` as
/// they are formatted, so memory stays bounded however large the
/// structure; wrap an unbuffered sink such as a `File` in a
/// [`BufWriter`](std::io::BufWriter).
///
/// # Errors
///
/// The errors of [`write()`]; output before the failure has already
/// reached `writer`. A failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a, B: Into<MmcifBlockSource<'a>>>(
    writer: &mut impl std::io::Write,
    blocks: impl IntoIterator<Item = B>,
    options: MmcifWriteOptions,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    write_mmcif_to(writer, blocks, options)
}
