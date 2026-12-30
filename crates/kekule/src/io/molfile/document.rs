//! Typed Molfile documents: what a V2000 or V3000 connection table states,
//! decoded from its fixed-width fields, codes, and options, before chemistry.

use std::fmt;

use crate::diagnostics::{
    normalize_line_endings, read_bounded, DiagnosticKind, Format, FormatError, LimitExceeded,
    Resource, SourceLocation,
};
use crate::io::sdf::{parse_data_items, SdfDataField};
use crate::math::Point3;

use super::interpret::{
    interpret_molfile_document, MolfileInterpretOptions, MolfileInterpretation,
};
use super::v2000::parse_v2000_ctab;
use super::v3000::parse_v3000_ctab;

/// Resource limits shared by version-autodetected Molfile parsing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MolfileParseOptions {
    max_input_bytes: usize,
    max_v3000_atoms: usize,
    max_v3000_bonds: usize,
    max_v3000_logical_line_bytes: usize,
}

impl MolfileParseOptions {
    /// Maximum UTF-8 byte length of the complete Molfile document.
    pub const fn max_input_bytes(&self) -> usize {
        self.max_input_bytes
    }

    /// Sets [`Self::max_input_bytes`].
    #[must_use]
    pub const fn with_max_input_bytes(mut self, max_input_bytes: usize) -> Self {
        self.max_input_bytes = max_input_bytes;
        self
    }

    /// Maximum declared V3000 atom count.
    pub const fn max_v3000_atoms(&self) -> usize {
        self.max_v3000_atoms
    }

    /// Sets [`Self::max_v3000_atoms`].
    #[must_use]
    pub const fn with_max_v3000_atoms(mut self, max_v3000_atoms: usize) -> Self {
        self.max_v3000_atoms = max_v3000_atoms;
        self
    }

    /// Maximum declared V3000 bond count.
    pub const fn max_v3000_bonds(&self) -> usize {
        self.max_v3000_bonds
    }

    /// Sets [`Self::max_v3000_bonds`].
    #[must_use]
    pub const fn with_max_v3000_bonds(mut self, max_v3000_bonds: usize) -> Self {
        self.max_v3000_bonds = max_v3000_bonds;
        self
    }

    /// Maximum byte length after joining one continued `M  V30` logical line.
    pub const fn max_v3000_logical_line_bytes(&self) -> usize {
        self.max_v3000_logical_line_bytes
    }

    /// Sets [`Self::max_v3000_logical_line_bytes`].
    #[must_use]
    pub const fn with_max_v3000_logical_line_bytes(
        mut self,
        max_v3000_logical_line_bytes: usize,
    ) -> Self {
        self.max_v3000_logical_line_bytes = max_v3000_logical_line_bytes;
        self
    }
}

impl MolfileParseOptions {
    /// The [`Default`] bound of [`Self::max_input_bytes`].
    pub const DEFAULT_MAX_INPUT_BYTES: usize = 64 * 1024 * 1024;
    /// The [`Default`] bound of [`Self::max_v3000_atoms`].
    pub const DEFAULT_MAX_V3000_ATOMS: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_v3000_bonds`].
    pub const DEFAULT_MAX_V3000_BONDS: usize = 2_000_000;
    /// The [`Default`] bound of [`Self::max_v3000_logical_line_bytes`].
    pub const DEFAULT_MAX_V3000_LOGICAL_LINE_BYTES: usize = 1024 * 1024;
}

impl Default for MolfileParseOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: Self::DEFAULT_MAX_INPUT_BYTES,
            max_v3000_atoms: Self::DEFAULT_MAX_V3000_ATOMS,
            max_v3000_bonds: Self::DEFAULT_MAX_V3000_BONDS,
            max_v3000_logical_line_bytes: Self::DEFAULT_MAX_V3000_LOGICAL_LINE_BYTES,
        }
    }
}

/// Connection-table version declared on the counts line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MolfileVersion {
    /// Fixed-width V2000 connection table.
    V2000,
    /// Extended `M  V30` connection table.
    V3000,
}

impl MolfileVersion {
    pub(super) const fn name(self) -> &'static str {
        match self {
            Self::V2000 => "V2000",
            Self::V3000 => "V3000",
        }
    }
}

/// The three header lines of a Molfile, kept verbatim.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MolfileHeader {
    pub(super) title: String,
    pub(super) program: String,
    pub(super) comment: String,
}

/// Radical state declared by a V2000 `M  RAD` record or charge code 4, or a
/// V3000 `RAD` option.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum MolfileRadical {
    /// Radical code 1: a singlet divalent radical (carbene).
    Singlet,
    /// Radical code 2, or V2000 charge code 4: a monovalent doublet radical.
    Doublet,
    /// Radical code 3: a triplet divalent radical.
    Triplet,
}

/// Atom parity declared by a V3000 atom `CFG` option.
///
/// V2000 atom-block parity is ignored when read, as CTfile specifies, so V2000
/// atoms never carry one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum MolfileAtomParity {
    /// `CFG=1`.
    Odd,
    /// `CFG=2`.
    Even,
    /// `CFG=3`: the configuration is explicitly unknown.
    Either,
}

/// One atom of the connection table with its decoded fields and properties.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct MolfileAtom {
    pub(super) symbol: String,
    pub(super) position: Point3,
    pub(super) formal_charge: i32,
    pub(super) isotope: Option<u16>,
    pub(super) mass_difference: Option<i8>,
    pub(super) radical: Option<MolfileRadical>,
    pub(super) valence: Option<u8>,
    pub(super) atom_map: Option<u32>,
    pub(super) parity: Option<MolfileAtomParity>,
    pub(super) location: SourceLocation,
}

impl MolfileAtom {
    pub(super) fn new(symbol: &str, position: Point3, location: SourceLocation) -> Self {
        Self {
            symbol: symbol.to_owned(),
            position,
            formal_charge: 0,
            isotope: None,
            mass_difference: None,
            radical: None,
            valence: None,
            atom_map: None,
            parity: None,
            location,
        }
    }

    /// The atom line; for a continued V3000 line, its first physical line.
    pub(crate) const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// Decoded bond type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum MolfileBondOrder {
    /// Zero-order bond (type 0).
    Zero,
    /// Single bond (type 1).
    Single,
    /// Double bond (type 2).
    Double,
    /// Triple bond (type 3).
    Triple,
    /// Aromatic bond (type 4).
    Aromatic,
    /// Coordination bond (type 9).
    Dative,
}

impl MolfileBondOrder {
    /// Decodes the bond type `code` of bond number `bond`. The query types 5
    /// to 8 and 10 are unsupported; any other code is invalid.
    pub(super) fn from_code(code: u8, bond: usize) -> Result<Self, (DiagnosticKind, String)> {
        Ok(match code {
            0 => Self::Zero,
            1 => Self::Single,
            2 => Self::Double,
            3 => Self::Triple,
            4 => Self::Aromatic,
            9 => Self::Dative,
            5..=8 | 10 => {
                return Err((
                    DiagnosticKind::Unsupported,
                    format!("The bond order code {code} of bond {bond} is not supported."),
                ))
            }
            _ => {
                return Err((
                    DiagnosticKind::InvalidValue,
                    format!("The bond order code {code} of bond {bond} is not valid."),
                ))
            }
        })
    }
}

/// Decoded bond stereo mark, drawn from the bond's first atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum MolfileBondStereo {
    /// Wedge toward the viewer on a single or aromatic bond.
    Up,
    /// Hashed wedge away from the viewer on a single or aromatic bond.
    Down,
    /// Wavy single or aromatic bond, or crossed double bond: the configuration
    /// is unknown.
    Either,
}

impl MolfileBondStereo {
    /// The mark's V2000 bond stereo code (up 1, down 6, either 4, or 3 on a
    /// double bond) or V3000 bond `CFG` value (up 1, down 3, either 2).
    pub(super) const fn code(self, version: MolfileVersion, double: bool) -> u8 {
        match (version, self, double) {
            (_, Self::Up, _) => 1,
            (MolfileVersion::V2000, Self::Down, _) => 6,
            (MolfileVersion::V2000, Self::Either, false) => 4,
            (MolfileVersion::V2000, Self::Either, true) => 3,
            (MolfileVersion::V3000, Self::Down, _) => 3,
            (MolfileVersion::V3000, Self::Either, _) => 2,
        }
    }

    /// Decodes the stereo `code` of bond number `bond`; 0 is no mark. A mark
    /// other than a wedge on an aromatic bond is unsupported, and a code that
    /// does not apply to the bond order is invalid.
    pub(super) fn from_code(
        version: MolfileVersion,
        order: MolfileBondOrder,
        code: u8,
        bond: usize,
    ) -> Result<Option<Self>, (DiagnosticKind, String)> {
        if code == 0 {
            return Ok(None);
        }
        let wedge = [Self::Up, Self::Down, Self::Either]
            .into_iter()
            .find(|mark| mark.code(version, false) == code);
        let field = match version {
            MolfileVersion::V2000 => "stereo code",
            MolfileVersion::V3000 => "CFG value",
        };
        match order {
            MolfileBondOrder::Single | MolfileBondOrder::Aromatic if wedge.is_some() => Ok(wedge),
            MolfileBondOrder::Aromatic => Err((
                DiagnosticKind::Unsupported,
                format!("The {field} {code} of aromatic bond {bond} is not supported."),
            )),
            MolfileBondOrder::Double if code == Self::Either.code(version, true) => {
                Ok(Some(Self::Either))
            }
            _ => Err((
                DiagnosticKind::InvalidValue,
                format!("The {field} {code} of bond {bond} does not apply to its bond order."),
            )),
        }
    }
}

/// One bond of the connection table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MolfileBond {
    pub(super) atoms: [usize; 2],
    pub(super) order: MolfileBondOrder,
    pub(super) stereo: Option<MolfileBondStereo>,
    pub(super) location: SourceLocation,
}

impl MolfileBond {
    /// The bond line; for a continued V3000 line, its first physical line.
    pub(crate) const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// Kind and number of a V3000 enhanced stereo group.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum MolfileStereoGroupKind {
    /// `MDLV30/STEABS`.
    Absolute,
    /// `MDLV30/STERELn`, carrying the positive group number `n`.
    Or(usize),
    /// `MDLV30/STERACn`, carrying the positive group number `n`.
    And(usize),
}

impl MolfileStereoGroupKind {
    /// The collection name, such as `MDLV30/STERAC2`.
    pub(super) fn name(self) -> String {
        match self {
            Self::Absolute => "MDLV30/STEABS".to_owned(),
            Self::Or(number) => format!("MDLV30/STEREL{number}"),
            Self::And(number) => format!("MDLV30/STERAC{number}"),
        }
    }
}

/// One V3000 enhanced stereo group. Collection lines naming the same group
/// are merged.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MolfileStereoGroup {
    pub(super) kind: MolfileStereoGroupKind,
    pub(super) atoms: Vec<usize>,
    pub(super) location: SourceLocation,
}

/// Valid source content that Molfile interpretation does not support.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum MolfileUnsupportedContent {
    /// A V2000 property record other than `M  CHG`, `M  ISO`, and `M  RAD`,
    /// identified by its code, such as `STY`.
    PropertyRecord(String),
    /// Any other record identified by its leading keyword: a V2000 atom alias
    /// (`A`), atom value (`V`), or group abbreviation (`G`), or a V3000 CTAB
    /// record such as `LINKNODE`.
    Record(String),
    /// A V3000 atom option other than `CFG`, `CHG`, `MASS`, `RAD`, and `VAL`,
    /// including a nonzero `HCOUNT`, which is a query constraint. `atom`
    /// counts the atom block's atoms from 0.
    AtomOption {
        /// Position in the atom block, from 0.
        atom: usize,
        /// The option keyword as written, such as `HCOUNT`.
        key: String,
    },
    /// A V3000 bond option other than `CFG`. `bond` counts
    /// the bond block's bonds from 0.
    BondOption {
        /// Position in the bond block, from 0.
        bond: usize,
        /// The option keyword as written, such as `TOPO`.
        key: String,
    },
    /// A nonzero V2000 atom-block query or reaction field: hydrogen count,
    /// stereo care, H0 designator, inversion/retention or exact change. `atom` counts
    /// the atom block's atoms from 0.
    AtomField {
        /// Position in the atom block, from 0.
        atom: usize,
        /// Human-readable name of the field.
        field: String,
    },
    /// A nonzero V2000 bond-block ring/chain topology or reacting-center
    /// field. `bond` counts the bond block's bonds from 0.
    BondField {
        /// Position in the bond block, from 0.
        bond: usize,
        /// Human-readable name of the field.
        field: String,
    },
    /// A V3000 collection other than enhanced stereo groups, such as
    /// `MDLV30/HILITE`.
    Collection(String),
    /// A V3000 block such as `SGROUP` or `OBJ3D`.
    Block(String),
    /// Nonblank text after `M  END` of a standalone Molfile, from the first
    /// line that does not belong to an SDF data item, such as a `$$$$` line.
    TrailingContent,
}

/// Writes a noun phrase without an article, such as `V3000 option "HCOUNT"
/// of atom 3`, numbering atoms and bonds from 1 as the Molfile does.
impl fmt::Display for MolfileUnsupportedContent {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PropertyRecord(code) => write!(formatter, "property record \"M  {code}\""),
            Self::Record(keyword) => write!(formatter, "record {keyword:?}"),
            Self::AtomOption { atom, key } => {
                write!(formatter, "V3000 option {key:?} of atom {}", atom + 1)
            }
            Self::BondOption { bond, key } => {
                write!(formatter, "V3000 option {key:?} of bond {}", bond + 1)
            }
            Self::AtomField { atom, field } => {
                write!(formatter, "V2000 {field} field of atom {}", atom + 1)
            }
            Self::BondField { bond, field } => {
                write!(formatter, "V2000 {field} field of bond {}", bond + 1)
            }
            Self::Collection(name) => write!(formatter, "V3000 collection {name:?}"),
            Self::Block(name) => write!(formatter, "V3000 block {name:?}"),
            Self::TrailingContent => formatter.write_str("content after \"M  END\""),
        }
    }
}

/// Unsupported content and where it occurs.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct MolfileUnsupported {
    pub(super) content: MolfileUnsupportedContent,
    pub(super) location: SourceLocation,
}

impl MolfileUnsupported {
    /// Pairs unsupported content with the source location it occurs at.
    pub const fn new(content: MolfileUnsupportedContent, location: SourceLocation) -> Self {
        Self { content, location }
    }

    /// What is unsupported.
    pub fn content(&self) -> &MolfileUnsupportedContent {
        &self.content
    }

    /// The line where the content occurs.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// Writes a sentence, such as `The V3000 option "HCOUNT" of atom 3 at line
/// 12 is not read.`
impl fmt::Display for MolfileUnsupported {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "The {} at {} is not read.",
            self.content, self.location
        )
    }
}

/// The decoded connection table of one Molfile.
#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct MolfileCtab {
    pub(super) chiral_flag: bool,
    pub(super) atoms: Vec<MolfileAtom>,
    pub(super) bonds: Vec<MolfileBond>,
    pub(super) stereo_groups: Vec<MolfileStereoGroup>,
    pub(super) unsupported: Vec<MolfileUnsupported>,
}

/// One parsed V2000 or V3000 Molfile: what the source states, before chemistry.
///
/// Locations refer to the original input, so a Molfile inside an SDF record
/// reports lines of the SDF file.
#[derive(Debug, Clone, PartialEq)]
pub struct MolfileDocument {
    pub(super) version: MolfileVersion,
    pub(super) header: MolfileHeader,
    pub(super) ctab: MolfileCtab,
    pub(super) data_fields: Vec<SdfDataField>,
}

impl MolfileDocument {
    /// Version declared on the counts line.
    pub const fn version(&self) -> MolfileVersion {
        self.version
    }

    /// The title, the first line of the header; may be empty.
    pub fn title(&self) -> &str {
        &self.header.title
    }

    /// The program, user, and date line, the second of the header; may be
    /// empty. Its columns 21 and 22 state the dimensions, `2D` or `3D`.
    pub fn program(&self) -> &str {
        &self.header.program
    }

    /// The comment, the third line of the header; may be empty.
    pub fn comment(&self) -> &str {
        &self.header.comment
    }

    /// The counts-line chiral flag. It is retained as source metadata;
    /// interpretation does not translate it into stereo groups, and reports
    /// an issue when it is unset on a flat drawing with configurations.
    pub const fn chiral_flag(&self) -> bool {
        self.ctab.chiral_flag
    }

    /// Atoms in atom-block order.
    pub(crate) fn atoms(&self) -> &[MolfileAtom] {
        &self.ctab.atoms
    }

    /// Bonds in bond-block order.
    pub(crate) fn bonds(&self) -> &[MolfileBond] {
        &self.ctab.bonds
    }

    /// V3000 enhanced stereo groups in order of first appearance; always
    /// empty for V2000.
    pub(crate) fn stereo_groups(&self) -> &[MolfileStereoGroup] {
        &self.ctab.stereo_groups
    }

    /// SDF data items after `M  END` of a standalone Molfile, in source order,
    /// as sources such as ChEMBL append them. Like the header, they are
    /// retained as source metadata and interpretation does not read them.
    /// The end of the input closes the last item. Always empty for the
    /// Molfile of an SDF record, whose items are
    /// [`SdfRecord::data_fields`](crate::sdf::SdfRecord::data_fields).
    pub fn data_fields(&self) -> &[SdfDataField] {
        &self.data_fields
    }

    /// Content that interpretation rejects by default, in source order.
    pub fn unsupported(&self) -> &[MolfileUnsupported] {
        &self.ctab.unsupported
    }

    /// Interprets this document once into connected chemistry with matching
    /// component geometry and source reports. Unsupported content fails or is
    /// omitted and reported, as `options` selects.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] located at the offending atom or record, with kind
    /// [`DiagnosticKind::Unsupported`] for content in
    /// [`Self::unsupported`] under the default rejecting policy or valences
    /// Kekule cannot resolve, [`DiagnosticKind::InvalidValue`] for an unknown
    /// element symbol or an out-of-range charge or mass,
    /// [`DiagnosticKind::Inconsistent`] for a declared valence below the
    /// bonded valence, and [`DiagnosticKind::Chemistry`] when the represented
    /// chemistry cannot be published.
    pub fn interpret(
        &self,
        options: MolfileInterpretOptions,
    ) -> Result<MolfileInterpretation, FormatError> {
        interpret_molfile_document(self, options)
    }
}

/// A Molfile parse failure on `line` of the input.
pub(super) fn molfile_parse_error(
    kind: DiagnosticKind,
    line: usize,
    message: impl Into<String>,
) -> FormatError {
    FormatError::parse(Format::Molfile, kind, message).at(SourceLocation::at_line(line))
}

/// The lines of one Molfile, numbered as in the original input.
#[derive(Debug, Clone, Copy)]
pub(in crate::io) struct MolfileLines<'a> {
    lines: &'a [&'a str],
    first_line: usize,
}

impl<'a> MolfileLines<'a> {
    pub(in crate::io) const fn new(lines: &'a [&'a str], first_line: usize) -> Self {
        Self { lines, first_line }
    }

    pub(in crate::io) const fn len(&self) -> usize {
        self.lines.len()
    }

    pub(in crate::io) fn text(&self, index: usize) -> Option<&'a str> {
        self.lines.get(index).copied()
    }

    /// The original line number of `index`, which may be one past the end.
    pub(in crate::io) const fn number(&self, index: usize) -> usize {
        self.first_line.saturating_add(index)
    }

    pub(in crate::io) const fn location(&self, index: usize) -> SourceLocation {
        SourceLocation::at_line(self.number(index))
    }

    pub(super) fn error(
        &self,
        index: usize,
        kind: DiagnosticKind,
        message: impl Into<String>,
    ) -> FormatError {
        molfile_parse_error(kind, self.number(index), message)
    }
}

pub(crate) fn parse_molfile_document(
    input: &str,
    options: MolfileParseOptions,
) -> Result<MolfileDocument, FormatError> {
    if input.len() > options.max_input_bytes {
        let limit = LimitExceeded::new(Resource::InputBytes, options.max_input_bytes, input.len());
        return Err(molfile_parse_error(
            DiagnosticKind::Limit,
            1,
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    let source = normalize_line_endings(input);
    let lines = source.lines().collect::<Vec<_>>();
    let lines = MolfileLines::new(&lines, 1);
    let (mut document, end) = parse_molfile_lines(lines, options)?;
    let (data_fields, stop) = parse_data_items(lines, end + 1, true);
    document.data_fields = data_fields;
    let trailing = stop.map_or(lines.len(), |(index, _)| index);
    document.ctab.unsupported.extend(
        (trailing..lines.len())
            .filter(|&index| {
                lines
                    .text(index)
                    .is_some_and(|line| !line.trim().is_empty())
            })
            .map(|index| MolfileUnsupported {
                content: MolfileUnsupportedContent::TrailingContent,
                location: lines.location(index),
            }),
    );
    Ok(document)
}

/// Reads and parses one Molfile, enforcing the byte limit while reading.
pub(crate) fn parse_molfile_reader(
    reader: impl std::io::Read,
    options: MolfileParseOptions,
) -> Result<MolfileDocument, FormatError> {
    let input = read_bounded(reader, options.max_input_bytes, Format::Molfile)
        .map_err(|error| error.at(SourceLocation::at_line(1)))?;
    parse_molfile_document(&input, options)
}

/// Parses the Molfile at the start of `lines` and returns the index of its
/// `M  END` line. Content after `M  END` is the caller's.
pub(in crate::io) fn parse_molfile_lines(
    lines: MolfileLines<'_>,
    options: MolfileParseOptions,
) -> Result<(MolfileDocument, usize), FormatError> {
    let (Some(title), Some(program), Some(comment), Some(counts)) =
        (lines.text(0), lines.text(1), lines.text(2), lines.text(3))
    else {
        return Err(lines.error(
            0,
            DiagnosticKind::Syntax,
            "The Molfile has fewer than three header lines and a counts line.",
        ));
    };
    let version = if counts.contains("V3000") {
        MolfileVersion::V3000
    } else if counts.contains("V2000") {
        MolfileVersion::V2000
    } else {
        return Err(lines.error(
            3,
            DiagnosticKind::Syntax,
            "The counts line declares neither V2000 nor V3000.",
        ));
    };
    let (ctab, end) = match version {
        MolfileVersion::V2000 => parse_v2000_ctab(lines)?,
        MolfileVersion::V3000 => parse_v3000_ctab(lines, options)?,
    };
    let header = MolfileHeader {
        title: title.to_owned(),
        program: program.to_owned(),
        comment: comment.to_owned(),
    };
    Ok((
        MolfileDocument {
            version,
            header,
            ctab,
            data_fields: Vec::new(),
        },
        end,
    ))
}

#[cfg(test)]
mod tests;
