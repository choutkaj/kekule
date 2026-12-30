//! The public SMILES entry points that `crate::smiles` re-exports: record
//! parsing, the parse-and-interpret shortcuts, and record writing with its
//! options and sources.

use std::collections::BTreeMap;
use std::sync::Arc;

use super::canonical::write_canonical_emission;
use super::emit::Emission;
use super::parse::{parse_smiles_document, parse_smiles_reader};
use super::write::{
    molecule_for_writing, write_source_order_emission, CanonicalAtomStyle, StereoWriteMode,
};
use super::{SmilesDocument, SmilesInterpretOptions, SmilesParseOptions, SmilesRecords};
use crate::diagnostics::{DiagnosticKind, Format, FormatError, WriteReport};
use crate::io::write_policy::SMILES_WRITE;
use crate::molecule::{StereoElementId, StereoElementKind};
use crate::topology::{AtomIndex, Molecule, Topology};

/// SMILES output policy of [`write()`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SmilesWriteMode {
    /// Ordinary non-canonical SMILES without stereo. Declared and inferred
    /// hydrogen counts may be combined in a bracket atom; the original
    /// inference policy is not serialized.
    #[default]
    Ordinary,
    /// Non-canonical SMILES preserving represented stereo.
    ///
    /// SMILES has no notation for an explicitly unknown configuration, so
    /// this and canonical mode write such centers, bonds and axes
    /// unmarked, as RDKit does; they read back as unspecified.
    ///
    /// Tetrahedral absolute, AND, OR and relative groups are emitted as
    /// CXSMILES (`a`, `&`, `o`, `r`). Unsupported member geometries,
    /// quantitative racemic groups and multiple independent relative groups
    /// return an error rather than losing relationships. The global `r`
    /// flag shields other specified centers with explicit absolute
    /// membership. Directional encoding is bounded by 4,096 carrier
    /// combinations and 50,000,000 graph visits; exceeding either returns a
    /// resource-limit error.
    Isomeric,
    /// Deterministic canonical isomeric SMILES.
    ///
    /// Atom priorities, stereo refinement, branch traversal, ring closures
    /// and AND/OR representative selection follow RDKit-style conventions;
    /// byte-for-byte RDKit compatibility is not guaranteed, and canonical
    /// spelling can change when these ordering rules are improved. Output is
    /// invariant under atom numbering and preserves supported stereo,
    /// isotopes, formal charges, and atom maps. Neutral unmapped
    /// nonisotopic terminal hydrogen vertices may collapse into hydrogen
    /// counts. Supplied local stereo assertions are retained even when CIP
    /// perception finds no stereogenic unit. Group numbering and member
    /// order are canonical, and inverting every member of a non-absolute
    /// group produces the same output.
    ///
    /// Canonical output of a molecule with a ring requires installed
    /// aromaticity perception, such as [`Topology::perceive`] installs, and
    /// fails with
    /// [`DiagnosticKind::MissingPerception`]
    /// without it.
    /// Perceived
    /// aromatic atoms and bonds are written aromatic, so every Kekule form
    /// of a molecule gives one string under the installed aromaticity
    /// model. The exception is a molecule with a stereo center or E/Z
    /// endpoint on an aromatic atom: SMILES cannot mark that configuration
    /// on aromatic syntax, so the whole molecule is written in its stored
    /// Kekule form.
    ///
    /// Complete canonical labeling is bounded by 100,000 search states,
    /// 50,000,000 atom/edge/twin visits, and 2,000,000 pending atom labels.
    /// Serialization additionally bounds the input to 2,000,000 combined
    /// atom/bond slots and a complexity score `2*n*(n+2*m)` of at most
    /// 50,000,000 for `n` live atoms and `m` live bonds. Exceeding a bound
    /// returns
    /// [`DiagnosticKind::Limit`]
    /// without a partial result.
    Canonical,
}

/// Options of [`write()`] and [`write_to()`]; the default writes
/// [`SmilesWriteMode::Ordinary`] SMILES.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SmilesWriteOptions {
    mode: SmilesWriteMode,
}

impl SmilesWriteOptions {
    /// The output policy.
    pub const fn mode(&self) -> SmilesWriteMode {
        self.mode
    }

    /// Sets [`Self::mode`].
    #[must_use]
    pub const fn with_mode(mut self, mode: SmilesWriteMode) -> Self {
        self.mode = mode;
        self
    }
}

impl SmilesWriteOptions {
    /// Options for [`SmilesWriteMode::Ordinary`] output.
    pub const fn ordinary() -> Self {
        Self {
            mode: SmilesWriteMode::Ordinary,
        }
    }

    /// Options for [`SmilesWriteMode::Isomeric`] output.
    pub const fn isomeric() -> Self {
        Self {
            mode: SmilesWriteMode::Isomeric,
        }
    }

    /// Options for [`SmilesWriteMode::Canonical`] output.
    pub const fn canonical() -> Self {
        Self {
            mode: SmilesWriteMode::Canonical,
        }
    }
}

/// Parses one record: base SMILES, an optional CX extension with its fields
/// typed, and an optional name. `options` bounds the input and the parsed
/// graph.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind [`DiagnosticKind::Limit`] when the
/// input exceeds `options`, and [`DiagnosticKind::Syntax`],
/// [`DiagnosticKind::InvalidValue`] or [`DiagnosticKind::Unsupported`]
/// when the record is malformed or uses syntax Kekule does not read.
pub fn parse_str(input: &str, options: SmilesParseOptions) -> Result<SmilesDocument, FormatError> {
    parse_smiles_document(input, options)
}

/// Reads and parses one record from `reader`, as [`parse_str`] parses the
/// same text. Use [`records`] for line-delimited multi-record input.
///
/// # Errors
///
/// As [`parse_str`]. The configured byte limit is enforced while reading;
/// a read failure or non-UTF-8 input fails with [`DiagnosticKind::Io`].
pub fn parse_reader(
    reader: impl std::io::Read,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    parse_smiles_reader(reader, options)
}

/// Streams the records of a multi-record SMILES input such as a `.smi`
/// file, one record per line, each bounded by `options`.
///
/// Blank lines are skipped. Each item is one record or the failure of one
/// line, located at its input line; reading continues after a malformed
/// line. Memory is bounded by one line.
pub fn records<R: std::io::Read>(reader: R, options: SmilesParseOptions) -> SmilesRecords<R> {
    SmilesRecords::new(reader, options)
}

/// Parses and interprets one SMILES record as one topology.
///
/// This is the concise form of [`parse_str`] followed by
/// [`SmilesDocument::interpret`], both with default options. Atoms keep their
/// source order, each dot-separated component is one molecule of the
/// topology, and no hierarchy or perception is fabricated.
///
/// ```
/// let topology = kekule::smiles::to_topology("CCO.[Na+].[Cl-]")?;
/// assert_eq!(topology.atom_count(), 5);
/// assert_eq!(topology.molecule_count(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`parse_str`], and of interpretation: chemistry that
/// cannot be published fails with [`DiagnosticKind::Chemistry`].
pub fn to_topology(input: &str) -> Result<Topology, FormatError> {
    let document = parse_str(input, SmilesParseOptions::default())?;
    Ok(document
        .interpret(SmilesInterpretOptions::default())?
        .into_topology())
}

/// What one SMILES record describes: every molecule of a topology joined
/// with `.`, or one molecule of it, with an optional record name written
/// after the SMILES as `.smi` files carry it.
///
/// Convert from `&Topology`, `&Arc<Topology>`, or a [`Molecule`], or build
/// one with [`Self::topology`] or [`Self::molecule`] to add a name.
///
/// ```
/// use kekule::smiles::{self, SmilesSource};
/// let ethanol = smiles::to_topology("CCO")?;
/// let (line, _) = smiles::write(SmilesSource::topology(&ethanol).with_name("ethanol"), Default::default())?;
/// assert_eq!(line, "CCO ethanol");
/// let document = smiles::parse_str(&line, Default::default())?;
/// assert_eq!(document.name(), Some("ethanol"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct SmilesSource<'a> {
    content: SmilesContent<'a>,
    name: Option<&'a str>,
}

#[derive(Debug, Clone, Copy)]
enum SmilesContent<'a> {
    /// Every molecule of a topology.
    Topology(&'a Topology),
    Molecule(Molecule<'a>),
}

impl<'a> SmilesSource<'a> {
    /// Every molecule of a topology, joined with `.`.
    pub const fn topology(topology: &'a Topology) -> Self {
        Self {
            content: SmilesContent::Topology(topology),
            name: None,
        }
    }

    /// One molecule of a topology.
    pub const fn molecule(molecule: Molecule<'a>) -> Self {
        Self {
            content: SmilesContent::Molecule(molecule),
            name: None,
        }
    }

    /// Writes `name` after the SMILES, separated by one space. Writing
    /// fails for an empty name, one with surrounding whitespace, or one
    /// spanning lines, which would not read back as the same name.
    #[must_use]
    pub const fn with_name(mut self, name: &'a str) -> Self {
        self.name = Some(name);
        self
    }
}

impl<'a> From<&'a Topology> for SmilesSource<'a> {
    fn from(topology: &'a Topology) -> Self {
        Self::topology(topology)
    }
}

impl<'a> From<&'a Arc<Topology>> for SmilesSource<'a> {
    fn from(topology: &'a Arc<Topology>) -> Self {
        Self::topology(topology)
    }
}

impl<'a> From<Molecule<'a>> for SmilesSource<'a> {
    fn from(molecule: Molecule<'a>) -> Self {
        Self::molecule(molecule)
    }
}

/// Writes one SMILES record, with the [`WriteReport`] that every writer
/// returns.
///
/// SMILES writing fails rather than leave content out, so the report is
/// always empty.
///
/// [`SmilesWriteMode`] selects ordinary, isomeric, or canonical output.
/// Canonical output of a molecule with a ring requires installed
/// aromaticity perception.
/// Every mode preserves isotope labels and total hydrogen counts. An atom
/// that permits inferred hydrogens and requires bracket syntax must have
/// hydrogen perception installed; otherwise writing returns an error. Call
/// [`Topology::perceive`] explicitly before exporting such atoms. Radical
/// electrons are encoded by bracket valence, with redundant CX annotations
/// for one, two or three electrons (`^1`, `^2`, `^5`); explicit spin
/// multiplicities remain unsupported.
///
/// A topology writes each molecule as one component, joined with `.`;
/// canonical mode sorts the components, other modes keep molecule order.
/// Enhanced groups share one CX extension with record-global atom indices,
/// and a group that spans molecules is written as one group.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind [`DiagnosticKind::MissingPerception`]
/// when required perception is not installed,
/// [`DiagnosticKind::Unsupported`] when the mode cannot represent the
/// chemistry without loss, and [`DiagnosticKind::Limit`] when a
/// canonicalization or stereo-encoding bound of [`SmilesWriteMode`] is
/// exceeded.
///
/// ```
/// use kekule::smiles::{self, SmilesWriteOptions};
/// let canonical = |source: &str| -> Result<String, Box<dyn std::error::Error>> {
///     let topology = smiles::to_topology(source)?.perceived()?;
///     let (text, report) = smiles::write(&topology, SmilesWriteOptions::canonical())?;
///     assert!(report.is_empty());
///     Ok(text)
/// };
/// assert_eq!(canonical("OCC")?, "CCO");
/// assert_eq!(canonical("CC1=C(C)C=CC=C1")?, canonical("CC1=CC=CC=C1C")?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn write<'a>(
    source: impl Into<SmilesSource<'a>>,
    options: SmilesWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let source = source.into();
    if let Some(name) = source.name {
        if name.is_empty() || name.trim() != name || name.contains(['\r', '\n']) {
            return Err(FormatError::write(
                Format::Smiles,
                DiagnosticKind::Unsupported,
                "The record name is empty, has surrounding spaces or spans lines.",
            )
            .with_detail(crate::diagnostics::FormatErrorDetail::Title));
        }
    }
    let mut record = match source.content {
        SmilesContent::Topology(topology) => write_molecules(topology.molecules(), options.mode)?,
        SmilesContent::Molecule(molecule) => {
            write_molecules(std::iter::once(molecule), options.mode)?
        }
    };
    if let Some(name) = source.name {
        record.push(' ');
        record.push_str(name);
    }
    Ok((record, WriteReport::empty()))
}

/// Writes one SMILES record as a line terminated by `\n`, so repeated
/// calls produce a line-delimited SMILES file, and returns its report. See
/// [`write()`].
///
/// # Errors
///
/// The errors of [`write()`], before anything reaches `writer`; a failing
/// `writer` gives [`DiagnosticKind::Io`].
pub fn write_to<'a>(
    writer: &mut impl std::io::Write,
    source: impl Into<SmilesSource<'a>>,
    options: SmilesWriteOptions,
) -> Result<WriteReport, FormatError> {
    let (mut line, report) = write(source, options)?;
    line.push('\n');
    writer
        .write_all(line.as_bytes())
        .map_err(|error| FormatError::sink(Format::Smiles, error))?;
    Ok(report)
}

/// Writes each molecule as one component, joined with `.`; canonical mode
/// sorts the components, other modes keep molecule order.
fn write_molecules<'a>(
    molecules: impl Iterator<Item = Molecule<'a>>,
    mode: SmilesWriteMode,
) -> Result<String, FormatError> {
    let mut centers = None;
    let mut parts = molecules
        .map(|molecule| {
            let source = molecule.topology();
            let centers = centers.get_or_insert_with(|| stereo_centers(source));
            let copy = molecule_for_writing(molecule);
            let copy = copy.as_ref();
            let mut part = match mode {
                SmilesWriteMode::Canonical => write_canonical_emission(copy),
                SmilesWriteMode::Isomeric => write_source_order_emission(
                    copy,
                    StereoWriteMode::Encode,
                    CanonicalAtomStyle::StoredKekule,
                ),
                SmilesWriteMode::Ordinary => write_source_order_emission(
                    copy,
                    StereoWriteMode::Reject,
                    CanonicalAtomStyle::Aromatic,
                ),
            }?;
            part.rename_atoms(|atom| molecule.atoms()[atom.index()]);
            part.regroup(source, centers);
            Ok(part)
        })
        .collect::<Result<Vec<_>, FormatError>>()?;
    if mode == SmilesWriteMode::Canonical {
        // Each component normalizes the inversion of its own share of a
        // group, losing the configuration of one molecule relative to
        // another, and equal components may sit in either order, numbering
        // an AND or OR group by input order.
        let mut owners = BTreeMap::new();
        if parts.iter().enumerate().any(|(i, part)| {
            part.invertible_groups()
                .any(|group| *owners.entry(group).or_insert(i) != i)
        }) {
            return Err(SMILES_WRITE.unsupported(
                "Canonical SMILES cannot state an AND, OR, or relative stereo group that spans molecules.",
            ));
        }
        let mut keyed = parts
            .into_iter()
            .map(|part| Ok((part.render()?, part)))
            .collect::<Result<Vec<_>, FormatError>>()?;
        keyed.sort_by(|a, b| a.0.cmp(&b.0));
        parts = keyed.into_iter().map(|(_, part)| part).collect();
    }
    Emission::join(parts).render()
}

/// The stereo element at each tetrahedral or allene center of `topology`.
fn stereo_centers(topology: &Topology) -> BTreeMap<AtomIndex, StereoElementId> {
    topology
        .stereo_elements()
        .filter_map(|(id, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => Some((stereo.center, id)),
            StereoElementKind::Allene(stereo) => Some((stereo.center, id)),
            _ => None,
        })
        .collect()
}
