//! The public SMILES entry points: reading one record or a stream of
//! records, and record writing.

use crate::diagnostics::ChemistryError;
use crate::perception::aromaticity::perceive_aromaticity_in_place;
use crate::perception::rings::{perceive_rings_unchecked, RingPerceptionOptions};
use crate::perception::valence::{perceive_valence, ValenceOptions};
use crate::perception::{AromaticityModel, Perceived, Perception, ValenceValidation};
use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::Arc;

use super::canonical::write_canonical_emission;
use super::cx::group_center;
use super::emit::Emission;
use super::parse::parse_smiles_record;
use super::write::{
    molecule_for_writing, write_source_order_emission, CanonicalAtomStyle, StereoWriteMode,
};
use super::SMILES_WRITE;
use super::{SmilesReadOptions, SmilesRecords};
use crate::perception::check_perception;
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError, FormatErrorDetail, Issue};
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::stereo::StereoElementId;
use kekule_core::topology::{AtomIndex, Molecule, Topology};

/// SMILES output policy of [`write()`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum SmilesWriteMode {
    /// Non-canonical SMILES without stereo. A bracket atom may combine
    /// declared and inferred hydrogens; whether they were inferred is not
    /// written. A topology with stated stereo fails.
    Ordinary,
    /// Non-canonical SMILES with the represented stereo.
    ///
    /// SMILES cannot mark an explicitly unknown configuration, so this mode
    /// and canonical mode leave such centers, bonds and axes unmarked, as
    /// RDKit does; they read back as unspecified.
    ///
    /// Absolute, AND, OR and relative groups of tetrahedral and allene
    /// stereo are written as CXSMILES `a`, `&`, `o` and `r`. Other member
    /// geometries, racemic groups and more than one relative group fail
    /// rather than lose relationships. Under `r`, other specified centers
    /// are listed as absolute so the flag cannot weaken them. Bond directions
    /// are bounded by 4,096 carrier combinations and 50,000,000 graph
    /// visits; exceeding either fails with [`DiagnosticKind::Limit`].
    Isomeric,
    /// Deterministic canonical isomeric SMILES.
    ///
    /// Atom priorities, stereo refinement, branch order, ring closures and
    /// the representative of an AND or OR group follow RDKit's conventions
    /// without byte-for-byte compatibility, and the spelling may change when
    /// these rules improve. Output does not depend on atom numbering and
    /// keeps the supported stereo, isotopes, formal charges and atom maps.
    /// Neutral, unmapped, nonisotopic terminal hydrogen atoms may become
    /// hydrogen counts. Stereo that
    /// [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo) removes from
    /// a molecule is not written, so the molecule and its cleaned copy give
    /// one string; other stated stereo is kept even where CIP perception
    /// finds no stereogenic unit. Groups are numbered and listed canonically, and
    /// inverting every member of a non-absolute group gives the same output.
    ///
    /// Hydrogen counts and aromaticity come from the source's perception, or
    /// from the default one when the source has none. Perceived aromatic
    /// atoms and bonds are written aromatic, so every Kekule form gives one
    /// string under the installed model; a molecule with a stereo center or
    /// E/Z endpoint on an aromatic atom is written in its stored Kekule
    /// form, since SMILES cannot mark that configuration on aromatic atoms.
    ///
    /// Labeling is bounded by 100,000 search states, 50,000,000
    /// atom/edge/twin visits and 2,000,000 pending atom labels; the input by
    /// 2,000,000 atom and bond slots and a score `2*n*(n+2*m)` of at most
    /// 50,000,000 for `n` atoms and `m` bonds. Exceeding a bound fails with
    /// [`DiagnosticKind::Limit`].
    #[default]
    Canonical,
}

/// Options of [`write()`] and [`write_to()`]; the default writes
/// [`SmilesWriteMode::Canonical`] SMILES.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SmilesWriteOptions {
    /// The output policy.
    pub mode: SmilesWriteMode,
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

/// Reads one SMILES or CXSMILES record as its topology, with the default options.
///
/// [`read_record()`] also returns what the source states beside the
/// topology and the issues reading found, and [`read_record_with()`] takes
/// options.
///
/// ```
/// use kekule::smiles;
///
/// let aspirin = smiles::read("CC(=O)Oc1ccccc1C(=O)O")?;
/// assert_eq!(aspirin.atom_count(), 13);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// As [`read_record()`].
pub fn read(text: &str) -> Result<Topology, FormatError> {
    Ok(read_record(text)?.topology)
}

/// Reads one SMILES or CXSMILES record as one topology: base SMILES, an
/// optional CX extension, and an optional name, separated by spaces or tabs.
///
/// Uses the default options; [`read_record_with()`] takes others.
///
/// Atoms keep their source order, as CXSMILES atom references count them,
/// each connected component is one molecule, and no hierarchy or
/// perception is added. CX radicals, tetrahedral and allene enhanced stereo
/// groups, and the record-level relative configuration flag are read; other
/// CX fields fail unless [`SmilesReadOptions::lenient`] omits them.
///
/// ```
/// use kekule::smiles;
///
/// let read = smiles::read_record("CCO.[Na+].[Cl-] salt")?;
/// assert_eq!(read.topology.atom_count(), 5);
/// assert_eq!(read.topology.molecule_count(), 3);
/// assert_eq!(read.name.as_deref(), Some("salt"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// A [`FormatError`] located in the record: [`DiagnosticKind::Limit`] when
/// the input exceeds the options or when [`SmilesReadOptions::max_atoms`] or
/// [`SmilesReadOptions::max_bonds`] exceeds the identifier range
/// (`u32::MAX`); [`DiagnosticKind::Syntax`],
/// [`DiagnosticKind::InvalidValue`] or [`DiagnosticKind::Unsupported`] when
/// the record is malformed or uses syntax Kekule does not read, including
/// rejected CX fields; `InvalidReference` or `Inconsistent` for CX fields or
/// stereo that contradict the base SMILES; and `Chemistry` when a component
/// cannot be published, such as aromatic syntax that cannot be localized.
pub fn read_record(text: &str) -> Result<SmilesRead, FormatError> {
    read_record_with(text, &Default::default())
}

/// [`read_record()`] under `options`.
///
/// # Errors
///
/// As [`read_record()`].
pub fn read_record_with(
    text: &str,
    options: &SmilesReadOptions,
) -> Result<SmilesRead, FormatError> {
    parse_smiles_record(text, 1, *options)?.read(options.lenient)
}

/// Streams the records of a multi-record SMILES input such as a `.smi`
/// file, one record per line, each read as [`read`] reads it.
///
/// Uses the default options; [`records_with()`] takes others.
///
/// Blank lines are skipped. Each item is one record or the failure of one
/// line, located at its input line; reading continues after a malformed
/// line. Memory is bounded by one line.
///
/// Atom or bond bounds beyond the identifier range (`u32::MAX`) fail as
/// the only item, before anything is read.
pub fn records<R: std::io::Read>(reader: R) -> SmilesRecords<R> {
    records_with(reader, &Default::default())
}

/// [`records()`] under `options`.
pub fn records_with<R: std::io::Read>(reader: R, options: &SmilesReadOptions) -> SmilesRecords<R> {
    SmilesRecords::new(reader, *options)
}

/// One SMILES record read as one topology, with its source correspondence
/// and issues.
///
/// Dot-separated components are molecules of the one topology
/// ([`Topology::molecules`]); atom `i` is atom `i` of the record.
#[derive(Debug, Clone, PartialEq)]
pub struct SmilesRead {
    /// The topology, without perception or hierarchy.
    pub topology: Topology,
    /// The record's 1-based line in the input: 1 for [`read`], the input
    /// line for [`records`].
    pub line: usize,
    /// The record name; `None` when the record has none.
    pub name: Option<String>,
    /// The CXSMILES extension as written, including its vertical bars;
    /// `None` when the record has none.
    pub cx_extension: Option<String>,
    /// The byte range of each atom's token in the record, in atom order.
    pub atom_spans: Vec<Range<usize>>,
    /// The byte offset of each bond's source syntax in the record, in bond
    /// order; for a directional bond, the offset of its `/` or `\`.
    pub bond_offsets: Vec<usize>,
    /// Canonical stereo elements decoded from directional source bond syntax.
    pub created_stereo_elements: Vec<StereoElementId>,
    /// The byte range in the record of every CXSMILES field omitted under
    /// [`SmilesReadOptions::lenient`], in source order.
    pub omitted_cx_fields: Vec<Range<usize>>,
    /// The stereo marks the topology omits, each an issue naming its atoms
    /// by their index in the topology, with the byte column of the mark's
    /// atom or bond in the record.
    ///
    /// The topology omits a mark that asserts what nothing there can hold:
    /// - an `@` or `@@` at an atom that is no stereocenter: a nitrogen that
    ///   inverts, as in an open-chain amine (`C[N@](CC)CCC`), or exchanges
    ///   its hydrogen, as a protonated amine (`C[N@H+](CC)CCC`) does; a
    ///   phosphate phosphorus (`CO[P@](=O)(O)OC`); a bridgehead of an
    ///   achiral cage, as of norbornane (`C1C[C@@H]2CC[C@H]1C2`); an atom
    ///   with two equivalent ligands; or an atom that a multiple bond leaves
    ///   with fewer than four neighbors, as the ring atom of
    ///   `CC=[C@@]1CCC[C@H](O)C1`. Except for the last, the rules are those
    ///   of
    ///   [`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates);
    /// - directional marks that assert an E/Z configuration a double bond
    ///   cannot have: the bond is aromatic, or an endpoint bears two
    ///   equivalent substituents, as the methyls of `C/C(C)=C/C` or the ring
    ///   branches of ethylidenecyclohexane (`C/C=C1/CCCCC1`) do. An odd
    ///   cumulene, such as a butatriene, is named by its middle bond;
    /// - an `@` or `@@` at the middle atom of an allene that cannot have a
    ///   configuration: an end bears two equivalent substituents, as the
    ///   methyls of 3-methylbuta-1,2-diene (`C[CH]=[C@]=C(C)C`) do, or the
    ///   chain lies in a ring of fewer than eight atoms;
    /// - a `/` or `\` without a partner mark across a double bond that can
    ///   have E/Z: the bond is next to no double bond, the double bond's
    ///   other end has no mark, or the double bond is in a ring of fewer than
    ///   eight atoms, as RDKit ignores it.
    pub issues: Vec<Issue>,
}

/// What one SMILES record describes: every molecule of a topology joined
/// with `.`, or one molecule of it, with an optional record name written
/// after the SMILES as `.smi` files carry it.
///
/// Convert from `&Topology`, `&Arc<Topology>`, `(&Topology, &Perception)`, or
/// a [`Molecule`], or build
/// one with [`Self::topology`] or [`Self::molecule`] to add a name.
///
/// ```
/// use kekule::smiles::{self, SmilesSource};
/// let ethanol = smiles::read("CCO")?;
/// let source = SmilesSource::topology(&ethanol).with_name("ethanol");
/// let line = smiles::write(source)?;
/// assert_eq!(line, "CCO ethanol");
/// let read = smiles::read_record(&line)?;
/// assert_eq!(read.name.as_deref(), Some("ethanol"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct SmilesSource<'a> {
    content: SmilesContent<'a>,
    pub(crate) perception: Option<&'a Perception>,
    pub(crate) name: Option<&'a str>,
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
            perception: None,
            name: None,
        }
    }

    /// One molecule of a topology.
    pub const fn molecule(molecule: Molecule<'a>) -> Self {
        Self {
            content: SmilesContent::Molecule(molecule),
            perception: None,
            name: None,
        }
    }

    /// This source read with `perception`.
    ///
    /// A perception of the source's topology that aromaticity and inferred
    /// hydrogens are read from. Without one, [`write()`] perceives
    /// what the output needs. Writing fails when it describes another
    /// topology.
    #[must_use]
    pub const fn with_perception(mut self, perception: &'a Perception) -> Self {
        self.perception = Some(perception);
        self
    }

    /// This source with a name.
    ///
    /// The name written after the SMILES, separated by one space. Writing fails for an empty name, one with surrounding
    /// whitespace, or one spanning lines, which would not read back as the
    /// same name.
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

impl<'a> From<(&'a Topology, &'a Perception)> for SmilesSource<'a> {
    fn from((topology, perception): (&'a Topology, &'a Perception)) -> Self {
        Self {
            content: SmilesContent::Topology(topology),
            perception: Some(perception),
            name: None,
        }
    }
}

impl<'a> From<Molecule<'a>> for SmilesSource<'a> {
    fn from(molecule: Molecule<'a>) -> Self {
        Self::molecule(molecule)
    }
}

/// Writes one SMILES record. SMILES writing fails rather than leave content
/// out, so there is no report.
///
/// Uses the default options; [`write_with()`] takes others.
///
/// [`SmilesWriteMode`] selects ordinary, isomeric, or canonical output.
/// Every mode keeps isotopes and total hydrogen counts. Inferred hydrogens and
/// aromaticity come from the source's perception
/// ([`SmilesSource::with_perception`]); without one, the default perception is
/// computed when the output needs it, so pass one to write a topology more
/// than once or under another aromaticity model. Radical electrons are stated by bracket valence,
/// with redundant CX `^1`, `^2` or `^5` for one, two or three electrons;
/// explicit spin multiplicities are not supported.
///
/// A topology writes each molecule as one component, joined with `.`;
/// canonical mode sorts the components, other modes keep molecule order.
/// Enhanced groups share one CX extension with record-global atom indices,
/// and a group that spans molecules is written as one group.
///
/// # Errors
///
/// Returns a [`FormatError`] of kind [`DiagnosticKind::Inconsistent`], with
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// as its source, when
/// [`SmilesSource::with_perception`] describes another topology,
/// [`DiagnosticKind::MissingPerception`]
/// when the source's perception lacks a section the output needs,
/// [`DiagnosticKind::Chemistry`] when the source has no perception and none
/// can be computed,
/// [`DiagnosticKind::Unsupported`] when the mode cannot represent the
/// chemistry without loss, and [`DiagnosticKind::Limit`] when a
/// canonicalization or stereo-encoding bound of [`SmilesWriteMode`] is
/// exceeded.
///
/// ```
/// use kekule::smiles;
/// assert_eq!(smiles::write(&smiles::read("OCC")?)?, "CCO");
/// let (one, other) = (smiles::read("CC1=C(C)C=CC=C1")?, smiles::read("CC1=CC=CC=C1C")?);
/// assert_eq!(smiles::write(&one)?, smiles::write(&other)?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn write<'a>(source: impl Into<SmilesSource<'a>>) -> Result<String, FormatError> {
    write_with(source, &Default::default())
}

/// [`write()`] under `options`.
///
/// # Errors
///
/// As [`write()`].
pub fn write_with<'a>(
    source: impl Into<SmilesSource<'a>>,
    options: &SmilesWriteOptions,
) -> Result<String, FormatError> {
    let source = source.into();
    let (topology, infers) = match source.content {
        SmilesContent::Topology(topology) => (topology, infers_hydrogens(topology)),
        SmilesContent::Molecule(molecule) => {
            let topology = molecule.topology();
            let infers = (molecule.atoms().iter()).any(|&id| {
                (topology.atom(id))
                    .is_some_and(|atom| atom.hydrogens() == ImplicitHydrogens::Inferred)
            });
            (topology, infers)
        }
    };
    check_perception(Format::Smiles, topology, source.perception)?;
    if let Some(name) = source.name {
        if name.is_empty() || name.trim() != name || name.contains(['\r', '\n']) {
            return Err(FormatError::write(
                Format::Smiles,
                DiagnosticKind::Unsupported,
                "The record name is empty, has surrounding spaces or spans lines.",
            )
            .with_detail(FormatErrorDetail::Title));
        }
    }
    let computed;
    let perception = match source.perception {
        Some(perception) => {
            if options.mode == SmilesWriteMode::Canonical
                && perception.valence().is_none()
                && infers
            {
                return Err(SMILES_WRITE.missing_perception(
                    "The molecule has no valence perception. Perceive it first.",
                ));
            }
            perception
        }
        None => {
            computed = perceive_for_writing(topology, options.mode)?;
            &computed
        }
    };
    let mut record = match source.content {
        SmilesContent::Topology(topology) => {
            write_molecules(topology.molecules(), perception, options.mode)?
        }
        SmilesContent::Molecule(molecule) => {
            write_molecules(std::iter::once(molecule), perception, options.mode)?
        }
    };
    if let Some(name) = source.name {
        record.push(' ');
        record.push_str(name);
    }
    Ok(record)
}

/// What writing `topology` in `mode` reads from a perception. Canonical
/// output ranks atoms by hydrogen counts and aromaticity; the other modes
/// write only inferred hydrogen counts.
///
/// A topology the default profile rejects, such as one with a pentavalent
/// carbon, is written with the counts permissive valence gives it.
fn perceive_for_writing(
    topology: &Topology,
    mode: SmilesWriteMode,
) -> Result<Perception, FormatError> {
    if mode != SmilesWriteMode::Canonical {
        let mut perception = Perception::empty(topology);
        if infers_hydrogens(topology) {
            perceive_valence(topology, &mut perception, &permissive_valence())
                .map_err(perception_failure)?;
        }
        return Ok(perception);
    }
    if let Ok(perception) = Perception::of(topology) {
        return Ok(perception);
    }
    let mut perception = Perception::empty(topology);
    perceive_valence(topology, &mut perception, &permissive_valence())
        .and_then(|()| {
            let options = RingPerceptionOptions::for_molecule(topology);
            perceive_rings_unchecked(topology, &mut perception, options)
        })
        .and_then(|()| {
            perceive_aromaticity_in_place(topology, &mut perception, AromaticityModel::default())
        })
        .map_err(perception_failure)?;
    Ok(perception)
}

fn infers_hydrogens(topology: &Topology) -> bool {
    topology
        .atoms()
        .any(|(_, atom)| atom.hydrogens() == ImplicitHydrogens::Inferred)
}

fn permissive_valence() -> ValenceOptions {
    ValenceOptions {
        validation: ValenceValidation::Permissive,
        ..ValenceOptions::default()
    }
}

fn perception_failure(source: ChemistryError) -> FormatError {
    FormatError::write(
        Format::Smiles,
        DiagnosticKind::Chemistry,
        "The molecule cannot be perceived.",
    )
    .with_source(source)
}

/// Writes one SMILES record as a line terminated by `\n`, so repeated
/// calls produce a line-delimited SMILES file. See
/// [`write()`].
///
/// Uses the default options; [`write_to_with()`] takes others.
///
/// # Errors
///
/// The errors of [`write()`], before anything reaches `writer`; a failing
/// `writer` gives [`DiagnosticKind::Io`].
pub fn write_to<'a>(
    writer: impl std::io::Write,
    source: impl Into<SmilesSource<'a>>,
) -> Result<(), FormatError> {
    write_to_with(writer, source, &Default::default())
}

/// [`write_to()`] under `options`.
///
/// # Errors
///
/// As [`write_to()`].
pub fn write_to_with<'a>(
    mut writer: impl std::io::Write,
    source: impl Into<SmilesSource<'a>>,
    options: &SmilesWriteOptions,
) -> Result<(), FormatError> {
    let mut line = write_with(source, options)?;
    line.push('\n');
    writer
        .write_all(line.as_bytes())
        .map_err(|error| FormatError::sink(Format::Smiles, error))
}

/// Writes each molecule as one component, joined with `.`; canonical mode
/// sorts the components, other modes keep molecule order.
fn write_molecules<'a>(
    molecules: impl Iterator<Item = Molecule<'a>>,
    perception: &'a Perception,
    mode: SmilesWriteMode,
) -> Result<String, FormatError> {
    let mut centers = None;
    let mut parts = molecules
        .map(|molecule| {
            let source = molecule.topology();
            let centers = centers.get_or_insert_with(|| stereo_centers(source));
            let (copy, copy_perception) = molecule_for_writing(molecule, perception);
            let copy = Perceived::unchecked(copy.as_ref(), copy_perception.as_ref());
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
        .filter_map(|(id, element)| Some((group_center(&element.kind)?, id)))
        .collect()
}
