//! SMILES record parsing into a typed [`SmilesDocument`] and streaming
//! line readers.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufReader, Read};
use std::ops::Range;

use crate::diagnostics::{
    read_bounded, DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};

use super::super::lines::read_line;
use super::cx::{parse_cx_fields, SmilesCxField};

/// One source record: base SMILES, an optional CX extension, and an optional name.
///
/// Spaces or tabs separate these fields. The document retains the record text
/// and original byte spans; its tokens describe only the base SMILES, and its
/// CX fields are typed while parsing. Newlines belong to the enclosing record
/// reader.
#[derive(Debug, Clone, PartialEq)]
pub struct SmilesDocument {
    source: String,
    line: usize,
    smiles_span: Range<usize>,
    cx_extension_span: Option<Range<usize>>,
    cx_fields: Vec<SmilesCxField>,
    name_span: Option<Range<usize>>,
    tokens: Vec<SmilesDocumentToken>,
    fragments: Vec<Range<usize>>,
    pub(super) program: SmilesProgram,
}

impl SmilesDocument {
    /// The record text. Spans are byte offsets into it.
    pub fn source(&self) -> &str {
        &self.source
    }

    /// The record's line in the input.
    pub const fn location(&self) -> SourceLocation {
        SourceLocation::at_line(self.line)
    }

    pub(super) const fn line(&self) -> usize {
        self.line
    }

    /// Tokens of the base SMILES. Record metadata has separate source spans.
    #[cfg(test)]
    pub(crate) fn tokens(&self) -> &[SmilesDocumentToken] {
        &self.tokens
    }

    /// The base SMILES text, without CX extension or name.
    pub fn base_smiles(&self) -> &str {
        &self.source[self.smiles_span.clone()]
    }

    /// Byte range of [`Self::base_smiles`] in [`Self::source`].
    pub fn base_smiles_span(&self) -> Range<usize> {
        self.smiles_span.clone()
    }

    /// Original CXSMILES extension, including its enclosing vertical bars.
    pub fn cx_extension(&self) -> Option<&str> {
        self.cx_extension_span
            .clone()
            .map(|span| &self.source[span])
    }

    /// Byte range of [`Self::cx_extension`] in [`Self::source`]; `None` when
    /// the record has no extension.
    pub fn cx_extension_span(&self) -> Option<Range<usize>> {
        self.cx_extension_span.clone()
    }

    /// The fields of the CXSMILES extension in source order. Fields that
    /// Kekule does not interpret are [`SmilesCxFieldKind::Unsupported`].
    ///
    /// [`SmilesCxFieldKind::Unsupported`]: super::cx::SmilesCxFieldKind::Unsupported
    pub(crate) fn cx_fields(&self) -> &[SmilesCxField] {
        &self.cx_fields
    }

    /// Optional record name, excluding surrounding horizontal whitespace.
    pub fn name(&self) -> Option<&str> {
        self.name_span.clone().map(|span| &self.source[span])
    }

    /// Byte range of [`Self::name`] in [`Self::source`]; `None` when the
    /// record has no name.
    pub fn name_span(&self) -> Option<Range<usize>> {
        self.name_span.clone()
    }

    /// Dot-delimited source fragments as index ranges into [`Self::tokens`],
    /// excluding the separators; ring closures may connect fragments.
    #[cfg(test)]
    pub(crate) fn fragment_token_ranges(&self) -> &[Range<usize>] {
        &self.fragments
    }

    /// Interprets this document into source-ordered connected components.
    ///
    /// This is the authoritative method-form entry point; namespace helpers
    /// delegate to the same implementation.
    /// Supports CX radical declarations, tetrahedral enhanced stereo groups,
    /// and the record-level relative configuration flag. Other fields fail
    /// with [`DiagnosticKind::Unsupported`] unless `options` omits and reports
    /// them; no extension is silently discarded.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] located in this record: [`DiagnosticKind::Unsupported`]
    /// for rejected CX fields, `InvalidValue`, `InvalidReference` or
    /// `Inconsistent` for CX fields or stereo that contradict the base
    /// SMILES, and `Chemistry` when a component cannot be published, such as
    /// aromatic syntax that cannot be localized.
    pub fn interpret(
        &self,
        options: super::interpret::SmilesInterpretOptions,
    ) -> Result<super::interpret::SmilesInterpretation, FormatError> {
        super::interpret::interpret_smiles_document(self, options)
    }

    /// Explicitly projects the base SMILES, omitting all extension semantics.
    ///
    /// CXSMILES can change represented chemistry. This is a lossy projection,
    /// not a fallback for full interpretation. The returned interpretation
    /// retains the extension text and reports the omitted source span.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::interpret`] that concern the base SMILES.
    pub fn interpret_base(&self) -> Result<super::interpret::SmilesInterpretation, FormatError> {
        super::interpret::interpret_base_smiles_document(self)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub(super) struct SmilesProgram {
    pub(super) atoms: Vec<SmilesProgramAtom>,
    pub(super) bonds: Vec<SmilesProgramBond>,
    pub(super) imported_aromatic_atoms: BTreeSet<usize>,
    pub(super) chirality: Vec<PendingChirality>,
    /// The neighbors of each chiral atom in written order, and of every atom
    /// when the record has chirality: an allene's `@` reads the neighbor
    /// orders of its chain's ends.
    pub(super) neighbor_orders: BTreeMap<usize, Vec<PendingStereoCarrier>>,
}

#[derive(Debug, Clone, PartialEq)]
pub(super) struct SmilesProgramAtom {
    pub(super) syntax: SmilesAtomSyntax,
    pub(super) span: Range<usize>,
    pub(super) component: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct SmilesAtomSyntax {
    pub(super) symbol: String,
    pub(super) isotope: Option<u16>,
    pub(super) specified_hydrogens: u8,
    pub(super) formal_charge: i8,
    pub(super) atom_map: Option<u32>,
    pub(super) aromatic: bool,
    pub(super) bracketed: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct SmilesProgramBond {
    pub(super) left: usize,
    pub(super) right: usize,
    pub(super) token: SmilesBondToken,
    pub(super) direction: Option<SmilesDirectionToken>,
    pub(super) direction_from: Option<usize>,
    pub(super) direction_offset: Option<usize>,
    pub(super) offset: usize,
    pub(super) component: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesBondToken {
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesDirectionToken {
    Up,
    Down,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesChiralityToken {
    At,
    AtAt,
}

/// The chirality class a bracket atom names: none (`@`, `@@`), tetrahedral
/// (`@TH1`, `@TH2`) or allene-like (`@AL1`, `@AL2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesChiralityClass {
    Unstated,
    Tetrahedral,
    Allene,
}

/// One lexical token of the base SMILES and its byte span in the record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SmilesDocumentToken {
    pub(super) kind: SmilesDocumentTokenKind,
    span: Range<usize>,
}

impl SmilesDocumentToken {
    /// Byte range of the token in [`SmilesDocument::source`].
    #[cfg(test)]
    pub(crate) fn span(&self) -> Range<usize> {
        self.span.clone()
    }
}

/// Lexical class of a [`SmilesDocumentToken`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SmilesDocumentTokenKind {
    /// An organic-subset or bracket atom, brackets included.
    Atom,
    /// An explicit bond symbol: `-`, `=`, `#`, `$`, `:`, `/`, or `\`.
    Bond,
    /// `(`.
    BranchOpen,
    /// `)`.
    BranchClose,
    /// A ring-closure label: a digit or `%nn`.
    Ring,
    /// `.`.
    ComponentSeparator,
}

/// Resource limits for parsing one SMILES record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SmilesParseOptions {
    max_input_bytes: usize,
    max_atoms: usize,
    max_bonds: usize,
}

impl SmilesParseOptions {
    /// Maximum UTF-8 byte length of the complete SMILES record.
    pub const fn max_input_bytes(&self) -> usize {
        self.max_input_bytes
    }

    /// Sets [`Self::max_input_bytes`].
    #[must_use]
    pub const fn with_max_input_bytes(mut self, max_input_bytes: usize) -> Self {
        self.max_input_bytes = max_input_bytes;
        self
    }

    /// Maximum parsed atom count.
    pub const fn max_atoms(&self) -> usize {
        self.max_atoms
    }

    /// Sets [`Self::max_atoms`].
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::Limit`] when the bound exceeds the identifier range (`u32::MAX`).
    pub fn with_max_atoms(mut self, max_atoms: usize) -> Result<Self, FormatError> {
        if max_atoms > u32::MAX as usize {
            return Err(parse_error(
                DiagnosticKind::Limit,
                0,
                "Atom and bond limits cannot exceed 4,294,967,295.",
            ));
        }
        self.max_atoms = max_atoms;
        Ok(self)
    }

    /// Maximum parsed bond count.
    pub const fn max_bonds(&self) -> usize {
        self.max_bonds
    }

    /// Sets [`Self::max_bonds`].
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::Limit`] when the bound exceeds the identifier range (`u32::MAX`).
    pub fn with_max_bonds(mut self, max_bonds: usize) -> Result<Self, FormatError> {
        if max_bonds > u32::MAX as usize {
            return Err(parse_error(
                DiagnosticKind::Limit,
                0,
                "Atom and bond limits cannot exceed 4,294,967,295.",
            ));
        }
        self.max_bonds = max_bonds;
        Ok(self)
    }
}

impl SmilesParseOptions {
    /// The [`Default`] bound of [`Self::max_input_bytes`].
    pub const DEFAULT_MAX_INPUT_BYTES: usize = 16 * 1024 * 1024;
    /// The [`Default`] bound of [`Self::max_atoms`].
    pub const DEFAULT_MAX_ATOMS: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_bonds`].
    pub const DEFAULT_MAX_BONDS: usize = 2_000_000;
}

impl Default for SmilesParseOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: Self::DEFAULT_MAX_INPUT_BYTES,
            max_atoms: Self::DEFAULT_MAX_ATOMS,
            max_bonds: Self::DEFAULT_MAX_BONDS,
        }
    }
}

/// A SMILES parse failure at byte `offset` of a record; `on_line` places the
/// record in its input.
pub(super) fn parse_error(
    kind: DiagnosticKind,
    offset: usize,
    message: impl Into<String>,
) -> FormatError {
    FormatError::parse(Format::Smiles, kind, message).at(SourceLocation::at_column(1, offset + 1))
}

pub(crate) fn parse_smiles_document(
    input: &str,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    parse_smiles_record(input, 1, options)
}

pub(crate) fn parse_smiles_reader(
    reader: impl Read,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    let input = read_bounded(reader, options.max_input_bytes, Format::Smiles)
        .map_err(|error| error.at(SourceLocation::at_column(1, 1)))?;
    parse_smiles_document(&input, options)
}

/// Parses one record located on `line` of its input.
fn parse_smiles_record(
    input: &str,
    line: usize,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    parse_smiles_record_text(input, line, options).map_err(|error| error.on_line(line))
}

fn parse_smiles_record_text(
    input: &str,
    line: usize,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    if input.len() > options.max_input_bytes {
        let limit = LimitExceeded::new(Resource::InputBytes, options.max_input_bytes, input.len());
        return Err(parse_error(
            DiagnosticKind::Limit,
            0,
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    let source = input;
    let record = split_smiles_record(source)?;
    // Keep original byte offsets while excluding metadata from the grammar.
    let input = &source[..record.smiles.end];
    let chars = input
        .char_indices()
        .filter(|(offset, _)| *offset >= record.smiles.start)
        .collect::<Vec<_>>();
    let (program, tokens, fragments) = parse_smiles_program(input, &chars, options)?;
    let cx_fields = match record.extension.clone() {
        Some(span) => parse_cx_fields(source, span)?,
        None => Vec::new(),
    };
    Ok(SmilesDocument {
        source: source.to_owned(),
        line,
        smiles_span: record.smiles,
        cx_extension_span: record.extension,
        cx_fields,
        name_span: record.name,
        tokens,
        fragments,
        program,
    })
}

struct SmilesRecordSpans {
    smiles: Range<usize>,
    extension: Option<Range<usize>>,
    name: Option<Range<usize>>,
}

fn split_smiles_record(input: &str) -> Result<SmilesRecordSpans, FormatError> {
    if let Some(offset) = input.find(['\r', '\n']) {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            offset,
            "The input has more than one line.",
        ));
    }
    let skip_space =
        |offset: usize| input.len() - input[offset..].trim_start_matches([' ', '\t']).len();
    let start = skip_space(0);
    let end = input[start..]
        .find([' ', '\t'])
        .map_or(input.len(), |offset| start + offset);
    if start == end {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            start,
            "The input is empty.",
        ));
    }
    let mut suffix = skip_space(end);
    let extension = if input[suffix..].starts_with('|') {
        let close = input[suffix + 1..]
            .find('|')
            .map(|offset| suffix + 1 + offset)
            .ok_or_else(|| {
                parse_error(
                    DiagnosticKind::Syntax,
                    suffix,
                    "The CXSMILES extension has no closing \"|\".",
                )
            })?;
        let span = suffix..close + 1;
        suffix = skip_space(close + 1);
        if suffix < input.len() && suffix == close + 1 {
            return Err(parse_error(
                DiagnosticKind::Syntax,
                suffix,
                "No space separates the record name from the CXSMILES extension.",
            ));
        }
        Some(span)
    } else {
        None
    };
    let name_end = input.trim_end_matches([' ', '\t']).len();
    Ok(SmilesRecordSpans {
        smiles: start..end,
        extension,
        name: (suffix < name_end).then_some(suffix..name_end),
    })
}

/// The bond symbol at one end of a ring bond: its order, its direction, its
/// offset, and the atom it follows.
type PendingRingBond = (SmilesBondToken, Option<SmilesDirectionToken>, usize, usize);

type ParsedSmiles = (SmilesProgram, Vec<SmilesDocumentToken>, Vec<Range<usize>>);

/// Parses the base SMILES once into its token list, dot-delimited fragments,
/// and the program that interpretation consumes.
fn parse_smiles_program(
    input: &str,
    chars: &[(usize, char)],
    options: SmilesParseOptions,
) -> Result<ParsedSmiles, FormatError> {
    let token_end = |cursor: usize| {
        chars
            .get(cursor)
            .map(|(offset, _)| *offset)
            .unwrap_or(input.len())
    };
    let mut tokens = Vec::<SmilesDocumentToken>::new();
    let mut fragments = Vec::<Range<usize>>::new();
    let mut fragment_start = 0usize;
    let mut atoms = Vec::<SmilesProgramAtom>::new();
    let mut bonds = Vec::<SmilesProgramBond>::new();
    let mut imported_aromatic_atoms = BTreeSet::new();
    let mut current: Option<usize> = None;
    let mut stack = Vec::<usize>::new();
    let mut pending_bond = None::<(SmilesBondToken, Option<SmilesDirectionToken>, usize)>;
    let mut rings = BTreeMap::<usize, (usize, Option<PendingRingBond>, usize)>::new();
    let mut pending_chirality = Vec::<PendingChirality>::new();
    let mut tetrahedral_carriers = BTreeMap::<usize, Vec<PendingStereoCarrier>>::new();
    let every_neighbor_order = chars.iter().any(|(_, ch)| *ch == '@');
    let mut component = 0usize;
    let mut previous = SmilesTokenKind::Start;
    let mut cursor = 0;
    while cursor < chars.len() {
        let (offset, ch) = chars[cursor];
        match ch {
            '(' => {
                if !matches!(
                    previous,
                    SmilesTokenKind::Atom | SmilesTokenKind::Ring | SmilesTokenKind::BranchClose
                ) || pending_bond.is_some()
                {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The branch does not follow an atom.",
                    ));
                }
                let atom = current.ok_or_else(|| {
                    parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The branch does not follow an atom.",
                    )
                })?;
                stack.push(atom);
                previous = SmilesTokenKind::BranchOpen;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::BranchOpen,
                    span: offset..token_end(cursor + 1),
                });
                cursor += 1;
            }
            ')' => {
                if matches!(
                    previous,
                    SmilesTokenKind::Start
                        | SmilesTokenKind::BranchOpen
                        | SmilesTokenKind::Bond
                        | SmilesTokenKind::Dot
                ) {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The branch is empty or ends with a bond.",
                    ));
                }
                current = Some(stack.pop().ok_or_else(|| {
                    parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The closing parenthesis closes no branch.",
                    )
                })?);
                previous = SmilesTokenKind::BranchClose;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::BranchClose,
                    span: offset..token_end(cursor + 1),
                });
                cursor += 1;
            }
            '.' => {
                if current.is_none()
                    || pending_bond.is_some()
                    || matches!(
                        previous,
                        SmilesTokenKind::Start | SmilesTokenKind::Bond | SmilesTokenKind::Dot
                    )
                {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The dot does not follow an atom.",
                    ));
                }
                current = None;
                component = component.checked_add(1).ok_or_else(|| {
                    parse_error(
                        DiagnosticKind::Limit,
                        offset,
                        "The SMILES has too many components.",
                    )
                })?;
                previous = SmilesTokenKind::Dot;
                fragments.push(fragment_start..tokens.len());
                fragment_start = tokens.len() + 1;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::ComponentSeparator,
                    span: offset..token_end(cursor + 1),
                });
                cursor += 1;
            }
            '-' | '=' | '#' | '$' | ':' | '/' | '\\' => {
                if current.is_none()
                    || pending_bond.is_some()
                    || !matches!(
                        previous,
                        SmilesTokenKind::Atom
                            | SmilesTokenKind::Ring
                            | SmilesTokenKind::BranchClose
                            | SmilesTokenKind::BranchOpen
                    )
                {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The bond does not follow an atom.",
                    ));
                }
                let token = match ch {
                    '-' => SmilesBondToken::Single,
                    '=' => SmilesBondToken::Double,
                    '#' => SmilesBondToken::Triple,
                    '$' => SmilesBondToken::Quadruple,
                    ':' => SmilesBondToken::Aromatic,
                    '/' | '\\' => SmilesBondToken::Single,
                    _ => unreachable!(),
                };
                let direction = match ch {
                    '/' => Some(SmilesDirectionToken::Up),
                    '\\' => Some(SmilesDirectionToken::Down),
                    _ => None,
                };
                pending_bond = Some((token, direction, offset));
                previous = SmilesTokenKind::Bond;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::Bond,
                    span: offset..token_end(cursor + 1),
                });
                cursor += 1;
            }
            '0'..='9' | '%' => {
                let atom = current.ok_or_else(|| {
                    parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The ring bond number does not follow an atom.",
                    )
                })?;
                let (label, next_cursor) = parse_smiles_ring_label(chars, cursor)?;
                let close_bond = pending_bond
                    .take()
                    .map(|(token, direction, source_offset)| {
                        (token, direction, source_offset, atom)
                    });
                if let Some((other, open_bond, open_component)) = rings.remove(&label) {
                    if let (Some((open_order, ..)), Some((close_order, ..))) =
                        (open_bond, close_bond)
                    {
                        if open_order != close_order {
                            return Err(parse_error(
                                DiagnosticKind::Inconsistent,
                                offset,
                                format!(
                                    "The ends of ring bond {label} have different bond symbols."
                                ),
                            ));
                        }
                    }
                    // OpenSMILES 3.4 has the two ends of a ring bond repeat
                    // one symbol, so `/1` twice is `/` from the opening atom
                    // to the closing one. Its section 6.3 instead relates
                    // each mark to its own atom and writes `/1` and `\1` for
                    // the same bond. Either way the opening mark, read from
                    // the opening atom, is the bond's direction.
                    let directed = |bond: &Option<PendingRingBond>| {
                        bond.filter(|(_, direction, _, _)| direction.is_some())
                    };
                    let (token, direction, direction_from, direction_offset) =
                        match directed(&open_bond)
                            .or(directed(&close_bond))
                            .or(open_bond)
                            .or(close_bond)
                        {
                            Some((token, direction, source_offset, source_from)) => (
                                token,
                                direction,
                                direction.map(|_| source_from),
                                direction.map(|_| source_offset),
                            ),
                            None => (
                                default_smiles_bond_order(&imported_aromatic_atoms, other, atom),
                                None,
                                None,
                                None,
                            ),
                        };
                    add_smiles_program_bond(
                        &mut bonds,
                        (other, atom),
                        token,
                        direction,
                        (offset, direction_from, direction_offset),
                        component,
                        options.max_bonds,
                    )?;
                    resolve_tetrahedral_ring_carrier(
                        &mut tetrahedral_carriers,
                        other,
                        label,
                        open_component,
                        atom,
                    );
                    push_tetrahedral_carrier(
                        &mut tetrahedral_carriers,
                        atom,
                        SmilesStereoCarrier::Atom(other),
                    );
                } else {
                    rings.insert(label, (atom, close_bond, component));
                    push_tetrahedral_ring_carrier(
                        &mut tetrahedral_carriers,
                        atom,
                        label,
                        component,
                    );
                }
                previous = SmilesTokenKind::Ring;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::Ring,
                    span: offset..token_end(next_cursor),
                });
                cursor = next_cursor;
            }
            '[' => {
                let (atom, aromatic, chirality, next_cursor) = parse_bracket_atom(chars, cursor)?;
                let specified_hydrogens = atom.specified_hydrogens;
                let atom_id = next_smiles_atom_index(atoms.len(), offset, options.max_atoms)?;
                let end = chars
                    .get(next_cursor)
                    .map(|(offset, _)| *offset)
                    .unwrap_or(input.len());
                atoms.push(SmilesProgramAtom {
                    syntax: atom,
                    span: offset..end,
                    component,
                });
                if aromatic {
                    imported_aromatic_atoms.insert(atom_id);
                }
                if let Some((orientation, class)) = chirality {
                    pending_chirality.push(PendingChirality {
                        center: atom_id,
                        orientation,
                        class,
                    });
                }
                if chirality.is_some() || every_neighbor_order {
                    tetrahedral_carriers.insert(
                        atom_id,
                        initial_tetrahedral_carriers(current, specified_hydrogens),
                    );
                }
                if let Some(previous) = current {
                    let (token, direction, direction_from, direction_offset) = match pending_bond
                        .take()
                    {
                        Some((token, direction, source_offset)) => (
                            token,
                            direction,
                            direction.map(|_| previous),
                            direction.map(|_| source_offset),
                        ),
                        None => (
                            default_smiles_bond_order(&imported_aromatic_atoms, previous, atom_id),
                            None,
                            None,
                            None,
                        ),
                    };
                    add_smiles_program_bond(
                        &mut bonds,
                        (previous, atom_id),
                        token,
                        direction,
                        (offset, direction_from, direction_offset),
                        component,
                        options.max_bonds,
                    )?;
                    push_tetrahedral_carrier(
                        &mut tetrahedral_carriers,
                        previous,
                        SmilesStereoCarrier::Atom(atom_id),
                    );
                } else if pending_bond.is_some() {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The bond does not follow an atom.",
                    ));
                }
                current = Some(atom_id);
                previous = SmilesTokenKind::Atom;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::Atom,
                    span: offset..end,
                });
                cursor = next_cursor;
            }
            '@' | '*' => {
                return Err(parse_error(
                    DiagnosticKind::Unsupported,
                    offset,
                    format!(
                        "The character \"{}\" is not supported outside brackets.",
                        ch.escape_debug()
                    ),
                ));
            }
            _ => {
                let (atom, aromatic, next_cursor) = parse_organic_atom(chars, cursor)?;
                let atom_id = next_smiles_atom_index(atoms.len(), offset, options.max_atoms)?;
                let end = chars
                    .get(next_cursor)
                    .map(|(offset, _)| *offset)
                    .unwrap_or(input.len());
                atoms.push(SmilesProgramAtom {
                    syntax: atom,
                    span: offset..end,
                    component,
                });
                if aromatic {
                    imported_aromatic_atoms.insert(atom_id);
                }
                if every_neighbor_order {
                    // Implicit hydrogens of an organic-subset atom stand where
                    // a bracket atom states them, right after the previous atom.
                    let mut carriers = initial_tetrahedral_carriers(current, 0);
                    carriers.push(PendingStereoCarrier::ImplicitHydrogens);
                    tetrahedral_carriers.insert(atom_id, carriers);
                }
                if let Some(previous) = current {
                    let (token, direction, direction_from, direction_offset) = match pending_bond
                        .take()
                    {
                        Some((token, direction, source_offset)) => (
                            token,
                            direction,
                            direction.map(|_| previous),
                            direction.map(|_| source_offset),
                        ),
                        None => (
                            default_smiles_bond_order(&imported_aromatic_atoms, previous, atom_id),
                            None,
                            None,
                            None,
                        ),
                    };
                    add_smiles_program_bond(
                        &mut bonds,
                        (previous, atom_id),
                        token,
                        direction,
                        (offset, direction_from, direction_offset),
                        component,
                        options.max_bonds,
                    )?;
                    push_tetrahedral_carrier(
                        &mut tetrahedral_carriers,
                        previous,
                        SmilesStereoCarrier::Atom(atom_id),
                    );
                } else if pending_bond.is_some() {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The bond does not follow an atom.",
                    ));
                }
                current = Some(atom_id);
                previous = SmilesTokenKind::Atom;
                tokens.push(SmilesDocumentToken {
                    kind: SmilesDocumentTokenKind::Atom,
                    span: offset..end,
                });
                cursor = next_cursor;
            }
        }
    }
    if !stack.is_empty() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            input.len(),
            "A branch is not closed.",
        ));
    }
    if !rings.is_empty() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            input.len(),
            format!(
                "Ring bond {} is not closed.",
                rings.keys().next().copied().unwrap_or_default()
            ),
        ));
    }
    if let Some((_, _, offset)) = pending_bond {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            offset,
            "No atom follows the bond.",
        ));
    }
    if matches!(previous, SmilesTokenKind::Dot | SmilesTokenKind::BranchOpen) {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            input.len(),
            "The SMILES ends without an atom.",
        ));
    }
    // Dots separate written fragments, not necessarily connected components:
    // ring bonds may join fragments, including fragments inside branches.
    let mut adjacency = vec![Vec::new(); atoms.len()];
    let mut edges = BTreeSet::new();
    for bond in &bonds {
        if !edges.insert((bond.left.min(bond.right), bond.left.max(bond.right))) {
            return Err(parse_error(
                DiagnosticKind::Inconsistent,
                bond.offset,
                "The same two atoms are bonded twice.",
            ));
        }
        adjacency[bond.left].push(bond.right);
        adjacency[bond.right].push(bond.left);
    }
    let mut membership = vec![usize::MAX; atoms.len()];
    let mut next_component = 0;
    for root in 0..atoms.len() {
        if membership[root] != usize::MAX {
            continue;
        }
        membership[root] = next_component;
        let mut pending = vec![root];
        while let Some(atom) = pending.pop() {
            for &neighbor in &adjacency[atom] {
                if membership[neighbor] == usize::MAX {
                    membership[neighbor] = next_component;
                    pending.push(neighbor);
                }
            }
        }
        next_component += 1;
    }
    for (index, atom) in atoms.iter_mut().enumerate() {
        atom.component = membership[index];
    }
    for bond in &mut bonds {
        bond.component = membership[bond.left];
    }
    fragments.push(fragment_start..tokens.len());
    Ok((
        SmilesProgram {
            atoms,
            bonds,
            imported_aromatic_atoms,
            chirality: pending_chirality,
            neighbor_orders: tetrahedral_carriers,
        },
        tokens,
        fragments,
    ))
}

fn next_smiles_atom_index(
    atom_count: usize,
    offset: usize,
    max_atoms: usize,
) -> Result<usize, FormatError> {
    if atom_count >= max_atoms {
        let limit = LimitExceeded::first_beyond(Resource::Atoms, max_atoms);
        return Err(parse_error(
            DiagnosticKind::Limit,
            offset,
            format!("The SMILES exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    if atom_count > u32::MAX as usize {
        return Err(parse_error(
            DiagnosticKind::Limit,
            offset,
            "The SMILES has more than 4,294,967,295 atoms.",
        ));
    }
    Ok(atom_count)
}

fn add_smiles_program_bond(
    bonds: &mut Vec<SmilesProgramBond>,
    endpoints: (usize, usize),
    token: SmilesBondToken,
    direction: Option<SmilesDirectionToken>,
    source_offsets: (usize, Option<usize>, Option<usize>),
    component: usize,
    max_bonds: usize,
) -> Result<(), FormatError> {
    let (offset, direction_from, direction_offset) = source_offsets;
    let (left, right) = endpoints;
    if bonds.len() >= max_bonds {
        let limit = LimitExceeded::first_beyond(Resource::Bonds, max_bonds);
        return Err(parse_error(
            DiagnosticKind::Limit,
            offset,
            format!("The SMILES exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    if left == right {
        return Err(parse_error(
            DiagnosticKind::InvalidValue,
            offset,
            "An atom is bonded to itself.",
        ));
    }
    bonds.push(SmilesProgramBond {
        left,
        right,
        token,
        direction,
        direction_from,
        direction_offset,
        offset,
        component,
    });
    Ok(())
}

fn initial_tetrahedral_carriers(
    previous: Option<usize>,
    specified_hydrogens: u8,
) -> Vec<PendingStereoCarrier> {
    let mut carriers = Vec::new();
    if let Some(previous) = previous {
        carriers.push(PendingStereoCarrier::Resolved(SmilesStereoCarrier::Atom(
            previous,
        )));
    }
    for _ in 0..specified_hydrogens {
        carriers.push(PendingStereoCarrier::Resolved(
            SmilesStereoCarrier::ImplicitHydrogen,
        ));
    }
    carriers
}

fn push_tetrahedral_carrier(
    carriers_by_center: &mut BTreeMap<usize, Vec<PendingStereoCarrier>>,
    center: usize,
    carrier: SmilesStereoCarrier,
) {
    if let Some(carriers) = carriers_by_center.get_mut(&center) {
        carriers.push(PendingStereoCarrier::Resolved(carrier));
    }
}

fn push_tetrahedral_ring_carrier(
    carriers_by_center: &mut BTreeMap<usize, Vec<PendingStereoCarrier>>,
    center: usize,
    label: usize,
    component: usize,
) {
    if let Some(carriers) = carriers_by_center.get_mut(&center) {
        carriers.push(PendingStereoCarrier::Ring { label, component });
    }
}

fn resolve_tetrahedral_ring_carrier(
    carriers_by_center: &mut BTreeMap<usize, Vec<PendingStereoCarrier>>,
    center: usize,
    label: usize,
    component: usize,
    carrier: usize,
) {
    let Some(carriers) = carriers_by_center.get_mut(&center) else {
        return;
    };
    if let Some(pending) = carriers.iter_mut().find(|pending| {
        matches!(
            pending,
            PendingStereoCarrier::Ring {
                label: pending_label,
                component: pending_component,
            } if *pending_label == label && *pending_component == component
        )
    }) {
        *pending = PendingStereoCarrier::Resolved(SmilesStereoCarrier::Atom(carrier));
    }
}

/// A bracket atom's `@` or `@@`: tetrahedral, or an allene's at its middle
/// atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct PendingChirality {
    pub(super) center: usize,
    pub(super) orientation: SmilesChiralityToken,
    pub(super) class: SmilesChiralityClass,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum PendingStereoCarrier {
    Resolved(SmilesStereoCarrier),
    Ring {
        label: usize,
        component: usize,
    },
    /// Where the implicit hydrogens of an organic-subset atom stand.
    ImplicitHydrogens,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesStereoCarrier {
    Atom(usize),
    ImplicitHydrogen,
}

fn default_smiles_bond_order(
    imported_aromatic_atoms: &BTreeSet<usize>,
    left: usize,
    right: usize,
) -> SmilesBondToken {
    if imported_aromatic_atoms.contains(&left) && imported_aromatic_atoms.contains(&right) {
        SmilesBondToken::Aromatic
    } else {
        SmilesBondToken::Single
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SmilesTokenKind {
    Start,
    Atom,
    BranchOpen,
    BranchClose,
    Bond,
    Ring,
    Dot,
}

fn parse_smiles_ring_label(
    chars: &[(usize, char)],
    cursor: usize,
) -> Result<(usize, usize), FormatError> {
    let (offset, ch) = chars[cursor];
    if ch != '%' {
        return Ok(((ch as u8 - b'0') as usize, cursor + 1));
    }
    let first = chars
        .get(cursor + 1)
        .filter(|(_, ch)| ch.is_ascii_digit())
        .ok_or_else(|| {
            parse_error(
                DiagnosticKind::Syntax,
                offset,
                "A ring bond number after \"%\" needs two digits.",
            )
        })?;
    let second = chars
        .get(cursor + 2)
        .filter(|(_, ch)| ch.is_ascii_digit())
        .ok_or_else(|| {
            parse_error(
                DiagnosticKind::Syntax,
                offset,
                "A ring bond number after \"%\" needs two digits.",
            )
        })?;
    let label = first.1.to_digit(10).unwrap_or(0) as usize * 10
        + second.1.to_digit(10).unwrap_or(0) as usize;
    if label < 10 {
        return Err(parse_error(
            DiagnosticKind::InvalidValue,
            offset,
            format!("The ring bond number \"%{label:02}\" is below 10."),
        ));
    }
    Ok((label, cursor + 3))
}

fn parse_organic_atom(
    chars: &[(usize, char)],
    cursor: usize,
) -> Result<(SmilesAtomSyntax, bool, usize), FormatError> {
    let (offset, ch) = chars[cursor];
    let mut symbol = ch.to_string();
    let mut aromatic = false;
    let mut next = cursor + 1;
    let following = chars.get(cursor + 1).map(|(_, c)| *c);
    if (ch == 'C' && following == Some('l')) || (ch == 'B' && following == Some('r')) {
        symbol.push(chars[cursor + 1].1);
        next += 1;
    } else if matches!(ch, 'b' | 'c' | 'n' | 'o' | 'p' | 's') {
        symbol = ch.to_ascii_uppercase().to_string();
        aromatic = true;
    } else if !ch.is_ascii_alphabetic() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            offset,
            format!(
                "The character \"{}\" is not valid SMILES.",
                ch.escape_debug()
            ),
        ));
    } else if !matches!(ch, 'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I') {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            offset,
            format!("The atom symbol \"{ch}\" needs brackets."),
        ));
    }
    Ok((
        SmilesAtomSyntax {
            symbol,
            isotope: None,
            specified_hydrogens: 0,
            formal_charge: 0,
            atom_map: None,
            aromatic,
            bracketed: false,
        },
        aromatic,
        next,
    ))
}

/// A bracket atom's `@` or `@@` and the class it names.
type BracketChirality = Option<(SmilesChiralityToken, SmilesChiralityClass)>;

fn parse_bracket_atom(
    chars: &[(usize, char)],
    cursor: usize,
) -> Result<(SmilesAtomSyntax, bool, BracketChirality, usize), FormatError> {
    let start = chars[cursor].0;
    let mut end = cursor + 1;
    while end < chars.len() && chars[end].1 != ']' {
        end += 1;
    }
    if end == chars.len() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            start,
            "The bracket atom is not closed.",
        ));
    }
    let text = chars[cursor + 1..end]
        .iter()
        .map(|(_, c)| *c)
        .collect::<String>();
    if text.is_empty() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            start,
            "The bracket atom is empty.",
        ));
    }
    if !text.is_ascii() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            start,
            "The bracket atom contains non-ASCII characters.",
        ));
    }
    let bytes = text.as_bytes();
    let mut index = 0;
    let isotope_end = ascii_digits_end(bytes, index);
    let isotope = if isotope_end > index {
        let value = text[index..isotope_end].parse::<u16>().map_err(|_| {
            parse_error(
                DiagnosticKind::InvalidValue,
                start + 1 + index,
                format!("The isotope {:?} is too large.", &text[index..isotope_end]),
            )
        })?;
        index = isotope_end;
        (value != 0).then_some(value)
    } else {
        None
    };
    let symbol_start = index;
    let first = *bytes.get(index).ok_or_else(|| {
        parse_error(
            DiagnosticKind::Syntax,
            start,
            "The bracket atom has no element symbol.",
        )
    })?;
    let aromatic = first.is_ascii_lowercase();
    let canonical_symbol = if aromatic {
        let (symbol, symbol_len) =
            parse_aromatic_bracket_element(bytes, index).ok_or_else(|| {
                parse_error(
                    DiagnosticKind::InvalidValue,
                    start + 1 + index,
                    "The aromatic element symbol is not supported.",
                )
            })?;
        index += symbol_len;
        symbol.to_owned()
    } else if first.is_ascii_uppercase() {
        index += 1;
        if bytes.get(index).is_some_and(u8::is_ascii_lowercase) {
            index += 1;
        }
        text[symbol_start..index].to_owned()
    } else {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            start + 1 + index,
            "The bracket atom has no element symbol.",
        ));
    };
    let mut specified_hydrogens = 0;
    let mut formal_charge = 0;
    let mut atom_map = None;
    let mut saw_chirality = false;
    let mut chirality = None;
    let mut saw_hydrogen = false;
    let mut saw_charge = false;
    let mut saw_map = false;
    while index < text.len() {
        match bytes[index] {
            b'@' if !saw_chirality && !saw_hydrogen && !saw_charge && !saw_map => {
                saw_chirality = true;
                index += 1;
                let classes = [
                    (
                        &b"TH1"[..],
                        SmilesChiralityToken::At,
                        SmilesChiralityClass::Tetrahedral,
                    ),
                    (
                        b"TH2",
                        SmilesChiralityToken::AtAt,
                        SmilesChiralityClass::Tetrahedral,
                    ),
                    (
                        b"AL1",
                        SmilesChiralityToken::At,
                        SmilesChiralityClass::Allene,
                    ),
                    (
                        b"AL2",
                        SmilesChiralityToken::AtAt,
                        SmilesChiralityClass::Allene,
                    ),
                ];
                chirality = if bytes.get(index) == Some(&b'@') {
                    index += 1;
                    Some((SmilesChiralityToken::AtAt, SmilesChiralityClass::Unstated))
                } else if let Some((name, orientation, class)) = classes
                    .into_iter()
                    .find(|(name, _, _)| bytes[index..].starts_with(name))
                {
                    index += name.len();
                    Some((orientation, class))
                } else {
                    Some((SmilesChiralityToken::At, SmilesChiralityClass::Unstated))
                };
            }
            b'H' if !saw_hydrogen && !saw_charge && !saw_map => {
                saw_hydrogen = true;
                index += 1;
                let digit_end = ascii_digits_end(bytes, index);
                specified_hydrogens = if digit_end == index {
                    1
                } else {
                    let value = text[index..digit_end].parse::<u8>().map_err(|_| {
                        parse_error(
                            DiagnosticKind::InvalidValue,
                            start + 1 + index,
                            "The hydrogen count is too large.",
                        )
                    })?;
                    index = digit_end;
                    value
                };
            }
            b'+' | b'-' if !saw_charge && !saw_map => {
                saw_charge = true;
                let sign_byte = bytes[index];
                let sign = if sign_byte == b'+' { 1i16 } else { -1i16 };
                index += 1;
                let mut magnitude = 1u16;
                while bytes.get(index) == Some(&sign_byte) {
                    magnitude = magnitude.checked_add(1).ok_or_else(|| {
                        parse_error(
                            DiagnosticKind::InvalidValue,
                            start + 1 + index,
                            "The charge is too large.",
                        )
                    })?;
                    index += 1;
                }
                let digit_end = ascii_digits_end(bytes, index);
                if digit_end > index {
                    if magnitude != 1 {
                        return Err(parse_error(
                            DiagnosticKind::Syntax,
                            start + 1 + index,
                            "The charge mixes repeated signs and digits.",
                        ));
                    }
                    magnitude = text[index..digit_end].parse::<u16>().map_err(|_| {
                        parse_error(
                            DiagnosticKind::InvalidValue,
                            start + 1 + index,
                            "The charge is too large.",
                        )
                    })?;
                    index = digit_end;
                }
                let charge = sign
                    .checked_mul(i16::try_from(magnitude).map_err(|_| {
                        parse_error(
                            DiagnosticKind::InvalidValue,
                            start + 1 + index,
                            "The charge is too large.",
                        )
                    })?)
                    .ok_or_else(|| {
                        parse_error(
                            DiagnosticKind::InvalidValue,
                            start + 1 + index,
                            "The charge is too large.",
                        )
                    })?;
                formal_charge = i8::try_from(charge).map_err(|_| {
                    parse_error(
                        DiagnosticKind::InvalidValue,
                        start + 1 + index,
                        format!("The charge {charge} is outside -128 to 127."),
                    )
                })?;
            }
            b':' if !saw_map => {
                saw_map = true;
                index += 1;
                let digit_end = ascii_digits_end(bytes, index);
                if digit_end == index {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        start + 1 + index,
                        "The atom map has no digits.",
                    ));
                }
                let map = text[index..digit_end].parse::<u32>().map_err(|_| {
                    parse_error(
                        DiagnosticKind::InvalidValue,
                        start + 1 + index,
                        "The atom map number is too large.",
                    )
                })?;
                atom_map = Some(map);
                index = digit_end;
            }
            b'/' | b'\\' | b'*' => {
                return Err(parse_error(
                    DiagnosticKind::Unsupported,
                    start + 1 + index,
                    format!(
                        "The character \"{}\" is not supported in a bracket atom.",
                        (bytes[index] as char).escape_debug()
                    ),
                ));
            }
            _ => {
                return Err(parse_error(
                    DiagnosticKind::Unsupported,
                    start + 1 + index,
                    format!(
                        "The character \"{}\" is not supported in a bracket atom.",
                        (bytes[index] as char).escape_debug()
                    ),
                ));
            }
        }
    }
    Ok((
        SmilesAtomSyntax {
            symbol: canonical_symbol,
            isotope,
            specified_hydrogens,
            formal_charge,
            atom_map,
            aromatic,
            bracketed: true,
        },
        aromatic,
        chirality,
        end + 1,
    ))
}

fn parse_aromatic_bracket_element(bytes: &[u8], index: usize) -> Option<(&'static str, usize)> {
    match bytes.get(index)? {
        b'a' if bytes.get(index + 1) == Some(&b's') => Some(("As", 2)),
        b'b' => Some(("B", 1)),
        b'c' => Some(("C", 1)),
        b'n' => Some(("N", 1)),
        b'o' => Some(("O", 1)),
        b'p' => Some(("P", 1)),
        b's' if bytes.get(index + 1) == Some(&b'e') => Some(("Se", 2)),
        b's' => Some(("S", 1)),
        b't' if bytes.get(index + 1) == Some(&b'e') => Some(("Te", 2)),
        _ => None,
    }
}

fn ascii_digits_end(bytes: &[u8], mut index: usize) -> usize {
    while bytes.get(index).is_some_and(u8::is_ascii_digit) {
        index += 1;
    }
    index
}

/// Streams the records of a multi-record SMILES input, one per line.
///
/// Blank lines are skipped. A malformed, oversized, or non-UTF-8 line yields
/// one error and reading continues with the next line; a failure to read the
/// input ends the stream. Every record's locations count lines of the input.
#[derive(Debug)]
pub struct SmilesRecords<R> {
    reader: BufReader<R>,
    options: SmilesParseOptions,
    line: Vec<u8>,
    lines_read: usize,
    done: bool,
}

impl<R: Read> SmilesRecords<R> {
    /// Streams the nonblank lines of `reader` as records, each bounded by
    /// `options`.
    pub fn new(reader: R, options: SmilesParseOptions) -> Self {
        Self {
            reader: BufReader::new(reader),
            options,
            line: Vec::new(),
            lines_read: 0,
            done: false,
        }
    }
}

impl<R: Read> Iterator for SmilesRecords<R> {
    type Item = Result<SmilesDocument, FormatError>;

    fn next(&mut self) -> Option<Self::Item> {
        while !self.done {
            let number = self.lines_read + 1;
            let truncated = match read_line(
                &mut self.reader,
                &mut self.line,
                self.options.max_input_bytes,
            ) {
                Ok(Some(truncated)) => truncated,
                Ok(None) => {
                    self.done = true;
                    return None;
                }
                Err(error) => {
                    self.done = true;
                    return Some(Err(parse_error(DiagnosticKind::Io, 0, "")
                        .with_source(error)
                        .on_line(number)));
                }
            };
            self.lines_read = number;
            if truncated {
                let limit = LimitExceeded::first_beyond(
                    Resource::RecordBytes,
                    self.options.max_input_bytes,
                );
                return Some(Err(parse_error(
                    DiagnosticKind::Limit,
                    0,
                    format!("The record exceeds its {}.", limit.describe()),
                )
                .exceeding(limit)
                .on_line(number)));
            }
            let text = match std::str::from_utf8(&self.line) {
                Ok(text) => text,
                Err(error) => {
                    return Some(Err(parse_error(
                        DiagnosticKind::Io,
                        error.valid_up_to(),
                        "The record is not valid UTF-8.",
                    )
                    .with_source(error)
                    .on_line(number)))
                }
            };
            if text.trim().is_empty() {
                continue;
            }
            return Some(parse_smiles_record(text, number, self.options));
        }
        None
    }
}

impl<R: Read> std::iter::FusedIterator for SmilesRecords<R> {}
