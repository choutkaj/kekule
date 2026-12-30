//! SMILES record parsing into a typed [`SmilesDocument`] and streaming
//! line readers.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufReader, Read};
use std::ops::Range;

use crate::diagnostics::{
    read_line, DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};

use super::cx::{parse_cx_fields, SmilesCxField};
use super::interpret::{interpret_document, SmilesInterpretOptions, SmilesInterpretation};

/// One source record: base SMILES, an optional CX extension, and an optional name.
///
/// Spaces or tabs separate these fields. The document keeps the record text
/// and the byte spans of its fields; CX fields are typed while parsing.
/// Newlines belong to the enclosing record reader.
#[derive(Debug, Clone, PartialEq)]
pub struct SmilesDocument {
    source: String,
    line: usize,
    smiles_span: Range<usize>,
    cx_extension_span: Option<Range<usize>>,
    cx_fields: Vec<SmilesCxField>,
    name_span: Option<Range<usize>>,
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

    /// The fields of the CXSMILES extension in source order.
    pub(super) fn cx_fields(&self) -> &[SmilesCxField] {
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

    /// Interprets this document as one topology, one molecule per connected
    /// component, atoms in source order.
    ///
    /// Reads CX radicals, tetrahedral and allene enhanced stereo groups, and
    /// the record-level relative configuration flag. Other fields fail with
    /// [`DiagnosticKind::Unsupported`] unless `options` omits and reports
    /// them.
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
        options: SmilesInterpretOptions,
    ) -> Result<SmilesInterpretation, FormatError> {
        interpret_document(self, Some(options))
    }

    /// Interprets the base SMILES alone, omitting the whole extension.
    ///
    /// CXSMILES can change represented chemistry, so this is a lossy
    /// projection, not a fallback for [`Self::interpret`]. The result keeps
    /// the extension text and reports its omitted span.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::interpret`] that concern the base SMILES.
    pub fn interpret_base(&self) -> Result<SmilesInterpretation, FormatError> {
        interpret_document(self, None)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub(super) struct SmilesProgram {
    pub(super) atoms: Vec<SmilesProgramAtom>,
    pub(super) bonds: Vec<SmilesProgramBond>,
    pub(super) chirality: Vec<PendingChirality>,
    /// The neighbors of every atom in written order, empty when the record
    /// has no `@`: an allene's `@` reads the neighbor orders of its chain's
    /// ends.
    pub(super) neighbor_orders: Vec<Vec<SmilesStereoCarrier>>,
}

#[derive(Debug, Clone, PartialEq)]
pub(super) struct SmilesProgramAtom {
    pub(super) syntax: SmilesAtomSyntax,
    pub(super) span: Range<usize>,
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
    pub(super) direction: Option<SmilesBondDirection>,
    /// Offset of the atom or ring-bond label that makes the bond.
    pub(super) offset: usize,
}

/// A `/` or `\` on a bond: the mark, the atom it is read from, and its offset.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct SmilesBondDirection {
    pub(super) token: SmilesDirectionToken,
    pub(super) from: usize,
    pub(super) offset: usize,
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

/// Resource limits for parsing one SMILES record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SmilesParseOptions {
    max_input_bytes: usize,
    max_atoms: usize,
    max_bonds: usize,
}

impl SmilesParseOptions {
    /// The [`Default`] bound of [`Self::max_input_bytes`].
    pub const DEFAULT_MAX_INPUT_BYTES: usize = 16 * 1024 * 1024;
    /// The [`Default`] bound of [`Self::max_atoms`].
    pub const DEFAULT_MAX_ATOMS: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_bonds`].
    pub const DEFAULT_MAX_BONDS: usize = 2_000_000;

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
        self.max_atoms = identifier_bound(max_atoms)?;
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
        self.max_bonds = identifier_bound(max_bonds)?;
        Ok(self)
    }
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

fn identifier_bound(bound: usize) -> Result<usize, FormatError> {
    if bound > u32::MAX as usize {
        return Err(parse_error(
            DiagnosticKind::Limit,
            0,
            "Atom and bond limits cannot exceed 4,294,967,295.",
        ));
    }
    Ok(bound)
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

/// Parses one record located on `line` of its input.
pub(super) fn parse_smiles_record(
    input: &str,
    line: usize,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    parse_smiles_record_text(input, line, options).map_err(|error| error.on_line(line))
}

fn parse_smiles_record_text(
    source: &str,
    line: usize,
    options: SmilesParseOptions,
) -> Result<SmilesDocument, FormatError> {
    if source.len() > options.max_input_bytes {
        let limit = LimitExceeded::new(Resource::InputBytes, options.max_input_bytes, source.len());
        return Err(parse_error(
            DiagnosticKind::Limit,
            0,
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    let record = split_smiles_record(source)?;
    // Keep original byte offsets while excluding metadata from the grammar.
    let input = &source[..record.smiles.end];
    let chars = input
        .char_indices()
        .filter(|(offset, _)| *offset >= record.smiles.start)
        .collect::<Vec<_>>();
    let program = parse_smiles_program(input, &chars, options)?;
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

/// An open ring bond: its opening atom, the bond symbol there, and the
/// position of its placeholder in the opening atom's neighbor order.
type OpenRing = (usize, Option<PendingRingBond>, Option<usize>);

/// Parses the base SMILES into the program that interpretation consumes.
fn parse_smiles_program(
    input: &str,
    chars: &[(usize, char)],
    options: SmilesParseOptions,
) -> Result<SmilesProgram, FormatError> {
    let token_end = |cursor: usize| {
        chars
            .get(cursor)
            .map(|(offset, _)| *offset)
            .unwrap_or(input.len())
    };
    let mut atoms = Vec::<SmilesProgramAtom>::new();
    let mut bonds = Vec::<SmilesProgramBond>::new();
    let mut current: Option<usize> = None;
    let mut stack = Vec::<usize>::new();
    let mut pending_bond = None::<(SmilesBondToken, Option<SmilesDirectionToken>, usize)>;
    let mut rings = BTreeMap::<usize, OpenRing>::new();
    let mut chirality = Vec::<PendingChirality>::new();
    let mut neighbor_orders = Vec::<Vec<SmilesStereoCarrier>>::new();
    let every_neighbor_order = chars.iter().any(|(_, ch)| *ch == '@');
    let mut previous = SmilesTokenKind::Start;
    let mut cursor = 0;
    while cursor < chars.len() {
        let (offset, ch) = chars[cursor];
        let (syntax, stated_chirality, next_cursor) = match ch {
            '(' => {
                let Some(atom) = current.filter(|_| {
                    matches!(
                        previous,
                        SmilesTokenKind::Atom
                            | SmilesTokenKind::Ring
                            | SmilesTokenKind::BranchClose
                    ) && pending_bond.is_none()
                }) else {
                    return Err(parse_error(
                        DiagnosticKind::Syntax,
                        offset,
                        "The branch does not follow an atom.",
                    ));
                };
                stack.push(atom);
                previous = SmilesTokenKind::BranchOpen;
                cursor += 1;
                continue;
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
                cursor += 1;
                continue;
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
                previous = SmilesTokenKind::Dot;
                cursor += 1;
                continue;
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
                let (token, direction) = match ch {
                    '-' => (SmilesBondToken::Single, None),
                    '=' => (SmilesBondToken::Double, None),
                    '#' => (SmilesBondToken::Triple, None),
                    '$' => (SmilesBondToken::Quadruple, None),
                    ':' => (SmilesBondToken::Aromatic, None),
                    '/' => (SmilesBondToken::Single, Some(SmilesDirectionToken::Up)),
                    _ => (SmilesBondToken::Single, Some(SmilesDirectionToken::Down)),
                };
                pending_bond = Some((token, direction, offset));
                previous = SmilesTokenKind::Bond;
                cursor += 1;
                continue;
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
                if let Some((other, open_bond, slot)) = rings.remove(&label) {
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
                    let (token, direction) = match directed(&open_bond)
                        .or(directed(&close_bond))
                        .or(open_bond)
                        .or(close_bond)
                    {
                        Some((token, direction, source_offset, from)) => (
                            token,
                            direction.map(|token| SmilesBondDirection {
                                token,
                                from,
                                offset: source_offset,
                            }),
                        ),
                        None => (default_bond_token(&atoms, other, atom), None),
                    };
                    add_smiles_program_bond(
                        &mut bonds,
                        SmilesProgramBond {
                            left: other,
                            right: atom,
                            token,
                            direction,
                            offset,
                        },
                        options.max_bonds,
                    )?;
                    if let Some(slot) = slot {
                        neighbor_orders[other][slot] = SmilesStereoCarrier::Atom(atom);
                    }
                    push_carrier(&mut neighbor_orders, atom, SmilesStereoCarrier::Atom(other));
                } else {
                    // A placeholder until the ring closes; an unclosed ring
                    // fails parsing.
                    let slot = neighbor_orders.get_mut(atom).map(|carriers| {
                        carriers.push(SmilesStereoCarrier::Atom(atom));
                        carriers.len() - 1
                    });
                    rings.insert(label, (atom, close_bond, slot));
                }
                previous = SmilesTokenKind::Ring;
                cursor = next_cursor;
                continue;
            }
            '[' => parse_bracket_atom(chars, cursor)?,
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
                let (syntax, next_cursor) = parse_organic_atom(chars, cursor)?;
                (syntax, None, next_cursor)
            }
        };
        if atoms.len() >= options.max_atoms {
            let limit = LimitExceeded::first_beyond(Resource::Atoms, options.max_atoms);
            return Err(parse_error(
                DiagnosticKind::Limit,
                offset,
                format!("The SMILES exceeds its {}.", limit.describe()),
            )
            .exceeding(limit));
        }
        let atom = atoms.len();
        if every_neighbor_order {
            let mut carriers = Vec::new();
            carriers.extend(current.map(SmilesStereoCarrier::Atom));
            if syntax.bracketed {
                carriers.extend(
                    (0..syntax.specified_hydrogens).map(|_| SmilesStereoCarrier::ImplicitHydrogen),
                );
            } else {
                // Implicit hydrogens of an organic-subset atom stand where
                // a bracket atom states them, right after the previous atom.
                carriers.push(SmilesStereoCarrier::ImplicitHydrogens);
            }
            neighbor_orders.push(carriers);
        }
        if let Some((orientation, class)) = stated_chirality {
            chirality.push(PendingChirality {
                center: atom,
                orientation,
                class,
            });
        }
        atoms.push(SmilesProgramAtom {
            syntax,
            span: offset..token_end(next_cursor),
        });
        if let Some(previous) = current {
            let (token, direction) = match pending_bond.take() {
                Some((token, direction, source_offset)) => (
                    token,
                    direction.map(|token| SmilesBondDirection {
                        token,
                        from: previous,
                        offset: source_offset,
                    }),
                ),
                None => (default_bond_token(&atoms, previous, atom), None),
            };
            add_smiles_program_bond(
                &mut bonds,
                SmilesProgramBond {
                    left: previous,
                    right: atom,
                    token,
                    direction,
                    offset,
                },
                options.max_bonds,
            )?;
            push_carrier(
                &mut neighbor_orders,
                previous,
                SmilesStereoCarrier::Atom(atom),
            );
        } else if pending_bond.is_some() {
            return Err(parse_error(
                DiagnosticKind::Syntax,
                offset,
                "The bond does not follow an atom.",
            ));
        }
        current = Some(atom);
        previous = SmilesTokenKind::Atom;
        cursor = next_cursor;
    }
    if !stack.is_empty() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            input.len(),
            "A branch is not closed.",
        ));
    }
    if let Some(label) = rings.keys().next() {
        return Err(parse_error(
            DiagnosticKind::Syntax,
            input.len(),
            format!("Ring bond {label} is not closed."),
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
    let mut edges = BTreeSet::new();
    for bond in &bonds {
        if !edges.insert((bond.left.min(bond.right), bond.left.max(bond.right))) {
            return Err(parse_error(
                DiagnosticKind::Inconsistent,
                bond.offset,
                "The same two atoms are bonded twice.",
            ));
        }
    }
    Ok(SmilesProgram {
        atoms,
        bonds,
        chirality,
        neighbor_orders,
    })
}

fn add_smiles_program_bond(
    bonds: &mut Vec<SmilesProgramBond>,
    bond: SmilesProgramBond,
    max_bonds: usize,
) -> Result<(), FormatError> {
    if bonds.len() >= max_bonds {
        let limit = LimitExceeded::first_beyond(Resource::Bonds, max_bonds);
        return Err(parse_error(
            DiagnosticKind::Limit,
            bond.offset,
            format!("The SMILES exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    if bond.left == bond.right {
        return Err(parse_error(
            DiagnosticKind::InvalidValue,
            bond.offset,
            "An atom is bonded to itself.",
        ));
    }
    bonds.push(bond);
    Ok(())
}

/// Appends `carrier` to the neighbor order of `center`, if the record keeps
/// neighbor orders.
fn push_carrier(
    neighbor_orders: &mut [Vec<SmilesStereoCarrier>],
    center: usize,
    carrier: SmilesStereoCarrier,
) {
    if let Some(carriers) = neighbor_orders.get_mut(center) {
        carriers.push(carrier);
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

/// One neighbor of an atom in written order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesStereoCarrier {
    Atom(usize),
    /// A hydrogen a bracket atom states.
    ImplicitHydrogen,
    /// Where the implicit hydrogens of an organic-subset atom stand.
    ImplicitHydrogens,
}

/// An unwritten bond is aromatic between aromatic atoms, single otherwise.
fn default_bond_token(atoms: &[SmilesProgramAtom], left: usize, right: usize) -> SmilesBondToken {
    if atoms[left].syntax.aromatic && atoms[right].syntax.aromatic {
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
    let digit = |index: usize| {
        chars
            .get(index)
            .and_then(|(_, ch)| ch.to_digit(10))
            .ok_or_else(|| {
                parse_error(
                    DiagnosticKind::Syntax,
                    offset,
                    "A ring bond number after \"%\" needs two digits.",
                )
            })
    };
    let label = digit(cursor + 1)? as usize * 10 + digit(cursor + 2)? as usize;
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
) -> Result<(SmilesAtomSyntax, usize), FormatError> {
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
        next,
    ))
}

/// A bracket atom's `@` or `@@` and the class it names.
type BracketChirality = Option<(SmilesChiralityToken, SmilesChiralityClass)>;

fn parse_bracket_atom(
    chars: &[(usize, char)],
    cursor: usize,
) -> Result<(SmilesAtomSyntax, BracketChirality, usize), FormatError> {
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
    let symbol = if aromatic {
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
    let mut chirality = None;
    let mut saw_hydrogen = false;
    let mut saw_charge = false;
    let mut saw_map = false;
    while index < text.len() {
        match bytes[index] {
            b'@' if chirality.is_none() && !saw_hydrogen && !saw_charge && !saw_map => {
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
                let too_large = |index: usize| {
                    parse_error(
                        DiagnosticKind::InvalidValue,
                        start + 1 + index,
                        "The charge is too large.",
                    )
                };
                let mut magnitude = 1u16;
                while bytes.get(index) == Some(&sign_byte) {
                    magnitude = magnitude.checked_add(1).ok_or_else(|| too_large(index))?;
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
                    magnitude = text[index..digit_end]
                        .parse::<u16>()
                        .map_err(|_| too_large(index))?;
                    index = digit_end;
                }
                let charge = i16::try_from(magnitude)
                    .ok()
                    .and_then(|magnitude| sign.checked_mul(magnitude))
                    .ok_or_else(|| too_large(index))?;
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
            other => {
                return Err(parse_error(
                    DiagnosticKind::Unsupported,
                    start + 1 + index,
                    format!(
                        "The character \"{}\" is not supported in a bracket atom.",
                        (other as char).escape_debug()
                    ),
                ));
            }
        }
    }
    Ok((
        SmilesAtomSyntax {
            symbol,
            isotope,
            specified_hydrogens,
            formal_charge,
            atom_map,
            aromatic,
            bracketed: true,
        },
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
