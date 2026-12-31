//! The public PDB entry points that `crate::pdb` re-exports.

use kekule_core::diagnostics::FormatError;
use crate::pdb::{PdbDocument, PdbParseOptions, PdbSource, PdbWriteOptions};

/// Parses a PDB entry into typed records without assigning molecular
/// meaning. `options` sets the resource limits.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind
/// [`DiagnosticKind::Limit`](kekule_core::diagnostics::DiagnosticKind::Limit)
/// when the input exceeds `options`, and `Syntax`, `InvalidValue`,
/// `Inconsistent` or `Unsupported` when a typed record is malformed,
/// contradicts another, or uses content Kekule does not read.
pub fn parse_str(input: &str, options: PdbParseOptions) -> Result<PdbDocument, FormatError> {
    crate::pdb::parse_pdb_str(input, options)
}

/// Reads and parses a PDB entry from `reader`.
///
/// # Errors
///
/// As [`parse_str`]. The configured byte limit is enforced while reading,
/// before the input is held in memory; a read failure or non-UTF-8 input
/// fails with [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn parse_reader(
    reader: impl std::io::Read,
    options: PdbParseOptions,
) -> Result<PdbDocument, FormatError> {
    crate::pdb::parse_pdb_reader(reader, options)
}

/// Writes one entry: a structure or geometry without `MODEL` records, or a
/// structure set with one `MODEL` per geometry. Returns the text with a
/// [`WriteReport`](kekule_core::diagnostics::WriteReport) of what the options
/// chose to omit.
///
/// Records follow atom order, which interpretation keeps, so
/// interpreting the output gives the same atoms in the same order, and
/// residues in the order of their first atoms;
/// [`Topology::in_hierarchy_order`](kekule_core::topology::Topology::in_hierarchy_order)
/// puts the atoms in chain order first.
/// Identity comes from the hierarchy:
/// - author chain, residue, and atom identifiers, falling back to label
///   identifiers;
/// - residues of protein and nucleic-acid molecules with an amino-acid or
///   nucleotide class are `ATOM` records, everything else `HETATM`;
/// - a `TER` record, which takes the next serial number, follows each
///   hierarchy chain's last polymer atom, so chains that share an
///   identifier stay apart;
/// - a molecule outside the hierarchy becomes one `MOL` (or `HOH`) residue
///   without a chain identifier; its unnamed atoms take the `HOH`
///   template's names in a water, else their element and 1-based
///   molecule-local number.
///
/// Serial numbers beyond 99,999 and residue numbers beyond 9,999 use
/// hybrid-36. Coordinates are written to 0.001 Å, occupancies and B
/// factors to 0.01, and absent occupancies and B factors are blank.
/// Neutral atoms leave the charge columns blank, as wwPDB files do, except
/// in residues where a reader would derive another charge without a stated
/// `0`, such as a lysine `NZ` its template charges. A representable
/// periodic cell is a `CRYST1` record in space group P 1.
///
/// `CONECT` lists every bond a reader could not derive, each from both
/// atoms and once per step of bond order:
/// - bonds within `HETATM` residues other than water, and within residues
///   the bundled
///   [`ComponentLibrary`](crate::components::ComponentLibrary) does not
///   cover;
/// - bonds between residues other than the linkage of standard residues
///   adjacent in one chain, such as disulfides and ligand attachments, and
///   linkage stretched beyond bonding distance in some geometry.
///
/// Readers take a listing between a metal and a non-metal of different
/// residues for coordination, and any other listing for a covalent bond,
/// except that a metal bond within one residue reads as covalent or dative
/// by its non-metal's other bonds; such a bond is listed only when that
/// reading gives its order back.
///
/// Metal coordination between residues is no bond of the structure but a
/// record of its provenance
/// ([`StructureProvenance::coordination`](crate::provenance::StructureProvenance::coordination)),
/// written as `LINK` records when the source has provenance
/// ([`PdbSource::provenance`]). Records the entry cannot state are
/// counted as
/// [`WriteOmission::Coordination`](kekule_core::diagnostics::WriteOmission::Coordination).
///
/// # Errors
///
/// A write-stage [`FormatError`] of kind
/// [`DiagnosticKind::Unsupported`](kekule_core::diagnostics::DiagnosticKind::Unsupported)
/// with a [`PdbWriteErrorKind`](crate::pdb::PdbWriteErrorKind) when PDB
/// cannot hold the content, and `Inconsistent` for an empty structure set
/// or a provenance count that does not match the structures. Columns hold
/// printable ASCII only, and identifiers that do not fit fail: chain
/// identifiers longer than one character (unless
/// [`PdbChainIdPolicy::SegmentId`](crate::pdb::PdbChainIdPolicy::SegmentId)
/// writes one of up to four as a segment identifier), residue names longer
/// than three, atom names longer than four or repeated in a residue,
/// insertion codes longer than one, residue numbers outside
/// -999..=2,436,111, more than 87,440,031 atom and `TER` records, and
/// residues whose atoms are not consecutive, which
/// [`Topology::in_hierarchy_order`](kekule_core::topology::Topology::in_hierarchy_order)
/// makes consecutive. So do
/// values outside their columns and formal charges outside -9..=9. Fixed
/// implicit-hydrogen counts, other represented chemistry, geometry state,
/// properties, and cells PDB cannot carry fail unless [`PdbWriteOptions`]
/// omits them, and every omission is in the report. Nothing is written
/// when validation fails.
///
/// ```
/// use kekule::pdb;
///
/// let text = "\
/// HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O
/// HETATM    2  H1  HOH A   1       0.960   0.000   0.000  1.00  0.00           H
/// HETATM    3  H2  HOH A   1      -0.240   0.930   0.000  1.00  0.00           H
/// END
/// ";
/// let structure = pdb::parse_str(text, Default::default())?
///     .interpret(Default::default())?
///     .into_structure();
/// let (written, report) = pdb::write(&structure, Default::default())?;
/// assert_eq!(written, text);
/// assert!(report.omissions.is_empty());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// An interpretation keeps its provenance, and so its coordination; a
/// structure or a structure set takes provenance from [`PdbSource::provenance`]:
///
/// ```no_run
/// use kekule::pdb::{self, PdbSource};
/// # fn example(interpretation: &kekule::formats::StructureInterpretation,
/// #     set: &kekule::formats::StructureSetInterpretation)
/// #     -> Result<(), kekule::diagnostics::FormatError> {
/// let (entry, _) = pdb::write(interpretation, Default::default())?;
/// let mut source = PdbSource::structure_set(set.structure_set());
/// source.provenance = Some(set.provenance());
/// let (set_entry, _) = pdb::write(source, Default::default())?;
/// # let _ = (entry, set_entry);
/// # Ok(())
/// # }
/// ```
pub fn write<'a>(
    source: impl Into<PdbSource<'a>>,
    options: PdbWriteOptions,
) -> Result<(String, kekule_core::diagnostics::WriteReport), FormatError> {
    crate::pdb::write_pdb(source, options)
}

/// Streams the entry [`write()`] would return and returns its report.
/// The entry is validated before the first record reaches `writer`; wrap
/// an unbuffered sink such as a `File` in a [`BufWriter`](std::io::BufWriter).
///
/// # Errors
///
/// The errors of [`write()`]; a failing `writer` gives
/// [`DiagnosticKind::Io`](kekule_core::diagnostics::DiagnosticKind::Io).
pub fn write_to<'a>(
    writer: &mut impl std::io::Write,
    source: impl Into<PdbSource<'a>>,
    options: PdbWriteOptions,
) -> Result<kekule_core::diagnostics::WriteReport, FormatError> {
    crate::pdb::write_pdb_to(writer, source, options)
}
