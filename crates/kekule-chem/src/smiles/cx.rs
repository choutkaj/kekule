//! CXSMILES extension fields: typed while parsing, then interpreted against
//! record-global SMILES atom indices.
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use kekule_core::diagnostics::{DiagnosticKind, FormatError, UnsupportedContent};
use kekule_core::topology::{AtomIndex, TopologyEditor};
use kekule_core::{
    molecule::AtomRadical,
    stereo::{StereoElementKind, StereoGroup, StereoGroupKind},
};

use super::interpret::interpret_error as error;
use super::parse::{parse_error, SmilesDocument};

/// The atom that names a stereo element in a CXSMILES stereo group: the
/// center of a tetrahedral or allene element; other elements cannot be
/// members.
pub(super) fn group_center(kind: &StereoElementKind) -> Option<AtomIndex> {
    match kind {
        StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
        StereoElementKind::Allene(stereo) => Some(stereo.center),
        StereoElementKind::DoubleBond(_) | StereoElementKind::Axis(_) => None,
    }
}

/// Kind and number of a CXSMILES enhanced stereo group.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum SmilesCxStereoGroupKind {
    /// `a:`.
    Absolute,
    /// `on:`.
    Or(usize),
    /// `&n:`.
    And(usize),
}

/// What one CXSMILES field states. Atom indices are zero-based positions in
/// the base SMILES, as written.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(super) enum SmilesCxFieldKind {
    /// `^n:` radical declaration, decoded from its code into an unpaired
    /// electron count and, when the code states one, a spin multiplicity.
    Radical {
        /// Unpaired electrons per atom, 1 to 3.
        electrons: u8,
        /// Spin multiplicity; `None` when the code leaves it unstated.
        multiplicity: Option<u8>,
        /// The atoms carrying the radical.
        atoms: Vec<usize>,
    },
    /// Enhanced stereo group membership.
    StereoGroup {
        /// Kind and number of the group.
        kind: SmilesCxStereoGroupKind,
        /// The group's member atoms.
        atoms: Vec<usize>,
    },
    /// `r`: tetrahedral centers and allenes outside stereo groups share one
    /// relative configuration.
    RelativeConfiguration,
    /// A field Kekule does not interpret, as written.
    Unsupported(String),
}

/// One field of a CXSMILES extension and its byte span in the record.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(super) struct SmilesCxField {
    pub(super) kind: SmilesCxFieldKind,
    pub(super) span: Range<usize>,
}

/// Parses the fields of the extension at `span`, including its vertical bars.
pub(super) fn parse_cx_fields(
    source: &str,
    span: Range<usize>,
) -> Result<Vec<SmilesCxField>, FormatError> {
    let mut reader = CxReader {
        text: &source[span.start + 1..span.end - 1],
        offset: span.start + 1,
        cursor: 0,
    };
    let mut fields = Vec::new();
    reader.skip_space();
    while reader.peek().is_some() {
        let start = reader.position();
        let kind = reader.field()?;
        fields.push(SmilesCxField {
            kind,
            span: start..reader.position(),
        });
        reader.skip_space();
        if reader.peek().is_some() {
            reader.expect(b',')?;
            reader.skip_space();
            if reader.peek().is_none() {
                return Err(syntax(
                    reader.position(),
                    "The CXSMILES extension ends with a comma.",
                ));
            }
        }
    }
    Ok(fields)
}

fn syntax(offset: usize, message: &str) -> FormatError {
    parse_error(DiagnosticKind::Syntax, offset, message)
}

struct CxReader<'a> {
    text: &'a str,
    offset: usize,
    cursor: usize,
}

impl CxReader<'_> {
    fn position(&self) -> usize {
        self.offset + self.cursor
    }

    fn peek(&self) -> Option<u8> {
        self.text.as_bytes().get(self.cursor).copied()
    }

    fn skip_space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t')) {
            self.cursor += 1;
        }
    }

    fn expect(&mut self, expected: u8) -> Result<(), FormatError> {
        self.skip_space();
        if self.peek() != Some(expected) {
            return Err(parse_error(
                DiagnosticKind::Syntax,
                self.position(),
                format!(
                    "The CXSMILES extension lacks a \"{}\" here.",
                    char::from(expected).escape_debug()
                ),
            ));
        }
        self.cursor += 1;
        Ok(())
    }

    /// Reads one field. Radicals, stereo groups, and the relative flag are
    /// typed; any other field is kept as written.
    fn field(&mut self) -> Result<SmilesCxFieldKind, FormatError> {
        let start = self.cursor;
        let rest = &self.text[start..];
        let tag_len = rest.find([':', ',', ' ', '\t']).unwrap_or(rest.len());
        let tag = &rest[..tag_len];
        let has_atoms = rest[tag_len..].starts_with(':');
        if tag.is_empty() {
            return Err(syntax(self.position(), "A CXSMILES field is empty."));
        }
        if tag == "r" && !has_atoms {
            self.cursor += 1;
            return Ok(SmilesCxFieldKind::RelativeConfiguration);
        }
        let first = tag.as_bytes()[0];
        if !has_atoms || !(tag == "a" || matches!(first, b'o' | b'&' | b'^')) {
            self.skip_unsupported();
            let text = self.text[start..self.cursor].trim_end();
            self.cursor = start + text.len();
            return Ok(SmilesCxFieldKind::Unsupported(text.to_owned()));
        }
        let number = if tag == "a" {
            0
        } else {
            self.tag_number(&tag[1..])?
        };
        let code_offset = self.position() + 1;
        self.cursor += tag_len + 1;
        let atoms = self.atoms()?;
        let kind = match first {
            b'o' => SmilesCxStereoGroupKind::Or(number),
            b'&' => SmilesCxStereoGroupKind::And(number),
            b'a' => SmilesCxStereoGroupKind::Absolute,
            _ => {
                let (electrons, multiplicity) = match number {
                    1 => (1, None),
                    2 => (2, None),
                    3 => (2, Some(1)),
                    4 => (2, Some(3)),
                    5 => (3, None),
                    6 => (3, Some(2)),
                    7 => (3, Some(4)),
                    _ => {
                        return Err(parse_error(
                            DiagnosticKind::InvalidValue,
                            code_offset,
                            format!("The CXSMILES radical code {number} is not 1 to 7."),
                        ))
                    }
                };
                return Ok(SmilesCxFieldKind::Radical {
                    electrons,
                    multiplicity,
                    atoms,
                });
            }
        };
        Ok(SmilesCxFieldKind::StereoGroup { kind, atoms })
    }

    /// The number after a group or radical tag character.
    fn tag_number(&self, digits: &str) -> Result<usize, FormatError> {
        let offset = self.position() + 1;
        if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
            return Err(syntax(
                offset,
                "The CXSMILES field has no number after its tag.",
            ));
        }
        digits.parse().map_err(|_| {
            parse_error(
                DiagnosticKind::InvalidValue,
                offset,
                "The number after the CXSMILES field tag is too large.",
            )
        })
    }

    /// Skips an unsupported field. Commas inside parentheses or `$` labels
    /// do not end it, nor does a comma that continues an index list.
    fn skip_unsupported(&mut self) {
        let mut depth = 0usize;
        let mut label = false;
        while let Some(byte) = self.peek() {
            match byte {
                b'$' => label = !label,
                b'(' if !label => depth += 1,
                b')' if !label => depth = depth.saturating_sub(1),
                b',' if !label && depth == 0 => {
                    let next = self.text.as_bytes()[self.cursor + 1..]
                        .iter()
                        .find(|byte| !matches!(byte, b' ' | b'\t'));
                    if !next.is_some_and(u8::is_ascii_digit) {
                        break;
                    }
                }
                _ => {}
            }
            self.cursor += 1;
        }
    }

    fn number(&mut self) -> Result<usize, FormatError> {
        self.skip_space();
        let start = self.position();
        if !self.peek().is_some_and(|ch| ch.is_ascii_digit()) {
            return Err(syntax(start, "A CXSMILES atom index is missing."));
        }
        let mut value = 0usize;
        while let Some(ch @ b'0'..=b'9') = self.peek() {
            value = value
                .checked_mul(10)
                .and_then(|value| value.checked_add(usize::from(ch - b'0')))
                .ok_or_else(|| {
                    parse_error(
                        DiagnosticKind::InvalidValue,
                        start,
                        "A CXSMILES atom index is too large.",
                    )
                })?;
            self.cursor += 1;
        }
        Ok(value)
    }

    fn atoms(&mut self) -> Result<Vec<usize>, FormatError> {
        let mut atoms = Vec::new();
        loop {
            atoms.push(self.number()?);
            self.skip_space();
            if self.peek() != Some(b',') {
                break;
            }
            let separator = self.cursor;
            self.cursor += 1;
            self.skip_space();
            if !self.peek().is_some_and(|ch| ch.is_ascii_digit()) {
                self.cursor = separator;
                break;
            }
        }
        Ok(atoms)
    }
}

#[derive(Default)]
pub(super) struct CxFeatures {
    pub(super) radicals: BTreeMap<usize, AtomRadical>,
    pub(super) groups: Vec<CxStereoGroup>,
    pub(super) omitted: Vec<SmilesCxField>,
}

pub(super) struct CxStereoGroup {
    pub(super) kind: StereoGroupKind,
    pub(super) atoms: Vec<usize>,
    pub(super) offset: usize,
}

impl CxFeatures {
    pub(super) fn interpret(
        document: &SmilesDocument,
        unsupported: UnsupportedContent,
    ) -> Result<Self, FormatError> {
        let atom_count = document.program.atoms.len();
        let mut features = Self::default();
        let mut group_indices = BTreeMap::new();
        let mut grouped_atoms = BTreeSet::new();
        let mut relative = None;
        for field in document.cx_fields() {
            let offset = field.span.start;
            let inconsistent =
                |message: String| error(DiagnosticKind::Inconsistent, offset, message);
            let atoms = match &field.kind {
                SmilesCxFieldKind::Radical { atoms, .. }
                | SmilesCxFieldKind::StereoGroup { atoms, .. } => atoms.as_slice(),
                _ => &[],
            };
            if let Some(atom) = atoms.iter().find(|&&atom| atom >= atom_count) {
                return Err(error(
                    DiagnosticKind::InvalidReference,
                    offset,
                    format!(
                        "CXSMILES atom index {atom} is out of range. The SMILES has {}.",
                        format_args!(
                            "{} {}",
                            kekule_core::diagnostics::Count(atom_count),
                            if atom_count == 1 { "atom" } else { "atoms" }
                        )
                    ),
                ));
            }
            match &field.kind {
                SmilesCxFieldKind::Radical {
                    electrons,
                    multiplicity,
                    atoms,
                } => {
                    let radical = AtomRadical::new(*electrons, *multiplicity)
                        .expect("CX radical codes specify valid electron/spin states");
                    for &atom in atoms {
                        if features.radicals.insert(atom, radical).is_some() {
                            return Err(inconsistent(format!(
                                "CXSMILES lists atom index {atom} as a radical twice."
                            )));
                        }
                    }
                }
                SmilesCxFieldKind::StereoGroup { kind, atoms } => {
                    for &atom in atoms {
                        if !grouped_atoms.insert(atom) {
                            return Err(inconsistent(format!(
                                "CXSMILES lists atom index {atom} in more than one stereo group."
                            )));
                        }
                    }
                    let index = *group_indices.entry(*kind).or_insert_with(|| {
                        features.groups.push(CxStereoGroup {
                            kind: match kind {
                                SmilesCxStereoGroupKind::Absolute => StereoGroupKind::Absolute,
                                SmilesCxStereoGroupKind::Or(_) => StereoGroupKind::Or,
                                SmilesCxStereoGroupKind::And(_) => StereoGroupKind::And,
                            },
                            atoms: Vec::new(),
                            offset,
                        });
                        features.groups.len() - 1
                    });
                    features.groups[index].atoms.extend(atoms);
                }
                SmilesCxFieldKind::RelativeConfiguration => {
                    if relative.replace(offset).is_some() {
                        return Err(inconsistent(
                            "CXSMILES has the relative configuration flag twice.".into(),
                        ));
                    }
                }
                SmilesCxFieldKind::Unsupported(text) => match unsupported {
                    UnsupportedContent::Report => features.omitted.push(field.clone()),
                    UnsupportedContent::Reject => {
                        return Err(error(
                            DiagnosticKind::Unsupported,
                            offset,
                            format!("The CXSMILES field {text:?} is not supported."),
                        ))
                    }
                },
            }
        }
        if let Some(offset) = relative {
            // Enhanced groups take precedence over the legacy chiral flag.
            // Preserve the common relative configuration of the remaining
            // tetrahedral and allene assertions, without asserting a pure or
            // racemic sample.
            let atoms = document
                .program
                .chirality
                .iter()
                .map(|stereo| stereo.center)
                .filter(|atom| !grouped_atoms.contains(atom))
                .collect::<Vec<_>>();
            if !atoms.is_empty() {
                features.groups.push(CxStereoGroup {
                    kind: StereoGroupKind::Relative,
                    atoms,
                    offset,
                });
            }
        }
        Ok(features)
    }
}

/// Adds `groups`, whose members are source atom indices, to the stereo
/// elements at those atoms; `atoms` maps source atoms to the topology.
pub(super) fn install_stereo_groups(
    editor: &mut TopologyEditor,
    atoms: &[AtomIndex],
    groups: &[CxStereoGroup],
) -> Result<(), FormatError> {
    if groups.is_empty() {
        return Ok(());
    }
    let centers = editor
        .stereo_elements()
        .filter_map(|(id, element)| Some((group_center(&element.kind)?, id)))
        .collect::<BTreeMap<_, _>>();
    for group in groups {
        let members = group
            .atoms
            .iter()
            .map(|&source| {
                centers
                    .get(&atoms[source])
                    .copied()
                    .ok_or_else(|| {
                        error(
                            DiagnosticKind::Chemistry,
                            group.offset,
                            format!(
                                "CXSMILES stereo group atom index {source} is not a tetrahedral stereocenter or the middle atom of an allene."
                            ),
                        )
                    })
            })
            .collect::<Result<Vec<_>, _>>()?;
        editor
            .add_stereo_group(StereoGroup {
                kind: group.kind,
                members,
            })
            .map_err(|cause| {
                error(
                    DiagnosticKind::Chemistry,
                    group.offset,
                    "Cannot add a CXSMILES stereo group.",
                )
                .with_source(cause)
            })?;
    }
    Ok(())
}
