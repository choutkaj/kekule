//! The public mmCIF entry points that `crate::mmcif` re-exports.

use super::write::write_mmcif_to;
use crate::mmcif::cif::{MmcifDocument, MmcifParseOptions};
#[cfg(doc)]
use crate::mmcif::MmcifBlockSource;
use crate::mmcif::{MmcifWriteInput, MmcifWriteOptions};
use kekule_core::diagnostics::FormatError;

/// Reads one mmCIF file of one data block as a structure: parses it and
/// interprets the result with the default options.
///
/// Use [`parse()`] and [`MmcifDocument::interpret`] in turn to choose a model or
/// alternate locations, to keep the document, or to read the report of what
/// interpretation decided.
///
/// # Errors
///
/// The errors of [`parse()`] and [`MmcifDocument::interpret`].
pub fn read(text: &str) -> Result<kekule_core::structure::Structure, FormatError> {
    Ok(parse(text)?.interpret()?.into_structure())
}

/// Parses a structural mmCIF data document without assigning molecular
/// meaning. The options set the syntax and resource limits.
///
/// Uses the default options; [`parse_with()`] takes others.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds the options,
/// [`DiagnosticKind::Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax)
/// for malformed CIF, and
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// for contradictory structure, such as a repeated block or item.
pub fn parse(input: &str) -> Result<MmcifDocument, FormatError> {
    parse_with(input, &Default::default())
}

/// [`parse()`] under `options`.
///
/// # Errors
///
/// As [`parse()`].
pub fn parse_with(input: &str, options: &MmcifParseOptions) -> Result<MmcifDocument, FormatError> {
    let options = *options;
    crate::mmcif::cif::parse_mmcif_str(input, options)
}

/// Reads and parses CIF/mmCIF text from `reader`.
///
/// Uses the default options; [`parse_reader_with()`] takes others.
///
/// # Errors
///
/// As [`parse`]. The configured byte limit is enforced while reading,
/// before the input is held in memory; a read failure or non-UTF-8 input
/// fails with [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn parse_reader(reader: impl std::io::Read) -> Result<MmcifDocument, FormatError> {
    parse_reader_with(reader, &Default::default())
}

/// [`parse_reader()`] under `options`.
///
/// # Errors
///
/// As [`parse_reader()`].
pub fn parse_reader_with(
    reader: impl std::io::Read,
    options: &MmcifParseOptions,
) -> Result<MmcifDocument, FormatError> {
    let options = *options;
    crate::mmcif::cif::parse_mmcif_reader(reader, options)
}

/// Writes one data block per source and returns the text with a
/// [`WriteReport`](kekule_core::diagnostics::WriteReport) of what the options
/// chose to omit, summed over the blocks.
///
/// Uses the default options; [`write_with()`] takes others.
///
/// Sources convert from structures (one block), structure sets (one multi-model
/// block), and interpretations (keeping their provenance). The [module
/// documentation](crate::mmcif#written-bonds) states which bonds a block lists,
/// and how residues become entities and chains. Blocks are named by
/// [`MmcifWriteOptions::block_name`], numbered when there are several, unless
/// [`MmcifBlockSource::with_block_name`] names them.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// when mmCIF cannot hold the content, and `Inconsistent`,
/// `InvalidReference` or `InvalidValue` when a source's classifications or
/// provenance do not fit its topology, and `InvalidValue` when two blocks
/// would share a name, or when [`MmcifWriteOptions::block_name`] or
/// [`MmcifBlockSource::with_block_name`] is not a valid block name
/// ([`MmcifWriteErrorKind::InvalidBlockName`](crate::mmcif::MmcifWriteErrorKind::InvalidBlockName))
/// or [`MmcifWriteOptions::coordinate_precision`] exceeds 15
/// ([`MmcifWriteErrorKind::CoordinatePrecisionTooLarge`](crate::mmcif::MmcifWriteErrorKind::CoordinatePrecisionTooLarge)).
/// A source whose [`MmcifBlockSource::with_perception`] was computed for another
/// topology layout fails with kind `Inconsistent` and a
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// source. These checks run before anything is written.
///
/// ```no_run
/// use kekule::mmcif::{self, MmcifBlockSource, MmcifWriteOptions};
/// # fn example(structure: &kekule::structure::Structure, other: &kekule::structure::Structure,
/// #     interpretation: &kekule::formats::StructureInterpretation)
/// #     -> Result<(), kekule::diagnostics::FormatError> {
/// let (one, _) = mmcif::write(structure)?;
/// let (two, _) = mmcif::write([structure, other])?;
/// let (faithful, _) = mmcif::write([interpretation])?;
/// # let _ = (one, two, faithful);
/// # Ok(())
/// # }
/// ```
pub fn write<'a>(
    blocks: impl MmcifWriteInput<'a>,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    write_with(blocks, &Default::default())
}

/// [`write()`] under `options`.
///
/// # Errors
///
/// As [`write()`].
pub fn write_with<'a>(
    blocks: impl MmcifWriteInput<'a>,
    options: &MmcifWriteOptions,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    let options = options.clone();
    let mut output = Vec::new();
    let report = write_mmcif_to(&mut output, blocks, options)?;
    let text = String::from_utf8(output).expect("mmCIF writer emits UTF-8");
    Ok((text, report))
}

/// Streams the blocks [`write()`] would return and returns its report. Values
/// reach `writer` as they are formatted, so memory stays bounded however large
/// the structure; wrap an unbuffered sink such as a `File` in a
/// [`BufWriter`](std::io::BufWriter).
///
/// Uses the default options; [`write_to_with()`] takes others.
///
/// # Errors
///
/// The errors of [`write()`]; output before the failure has already
/// reached `writer`. A failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a>(
    writer: impl std::io::Write,
    blocks: impl MmcifWriteInput<'a>,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    write_to_with(writer, blocks, &Default::default())
}

/// [`write_to()`] under `options`.
///
/// # Errors
///
/// As [`write_to()`].
pub fn write_to_with<'a>(
    mut writer: impl std::io::Write,
    blocks: impl MmcifWriteInput<'a>,
    options: &MmcifWriteOptions,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    let options = options.clone();
    write_mmcif_to(&mut writer, blocks, options)
}
