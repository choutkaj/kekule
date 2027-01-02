//! Lexing and recursive-descent parsing of selection text.

use std::ops::Range;

use super::ast::{
    CompareOp, DistanceUnit, Field, FieldType, Flag, HostTermKind, Level, Literal, Node, NodeKind,
    Span, ValueMatch,
};
use super::{SelectParseOptions, SelectionExpr};
use kekule_core::diagnostics::{
    DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};
use kekule_core::molecule::Element;
use kekule_core::topology::{MoleculeClass, ResidueClass};

/// Every reserved keyword; an unquoted value equal to one ends a value list.
pub(crate) const KEYWORDS: &[&str] = &[
    "and",
    "or",
    "not",
    "to",
    "of",
    "as",
    "within",
    "byres",
    "bychain",
    "bymolecule",
    "same",
    "residue",
    "chain",
    "molecule",
    "bonded",
    "all",
    "none",
    "smarts",
    "property",
    "aromatic",
    "ring",
    "hydrogen",
    "heavy",
    "polar_hydrogen",
    "protein",
    "nucleic",
    "water",
    "ion",
    "ligand",
    "backbone",
    "sidechain",
    "index",
    "element",
    "elem",
    "name",
    "label_name",
    "charge",
    "isotope",
    "bfactor",
    "occupancy",
    "resname",
    "resid",
    "label_resid",
    "resclass",
    "label_chain",
    "molclass",
    "unique_molecule",
];

#[derive(Debug, Clone, PartialEq)]
enum TokenKind {
    Open,
    Close,
    Op(CompareOp),
    Word { text: String, quoted: bool },
}

#[derive(Debug, Clone)]
struct Token {
    kind: TokenKind,
    span: Range<usize>,
}

pub(crate) fn error(
    input: &str,
    kind: DiagnosticKind,
    span: Range<usize>,
    message: impl Into<String>,
) -> FormatError {
    let start = span.start.min(input.len());
    let before = &input.as_bytes()[..start];
    let line = 1 + before.iter().filter(|&&byte| byte == b'\n').count();
    let line_start = before
        .iter()
        .rposition(|&byte| byte == b'\n')
        .map_or(0, |index| index + 1);
    FormatError::parse(Format::Selection, kind, message)
        .at(SourceLocation::at_column(line, start - line_start + 1))
        .with_span(span)
}

fn syntax(input: &str, span: Range<usize>, message: impl Into<String>) -> FormatError {
    error(input, DiagnosticKind::Syntax, span, message)
}

fn invalid(input: &str, span: Range<usize>, message: impl Into<String>) -> FormatError {
    error(input, DiagnosticKind::InvalidValue, span, message)
}

fn is_word_byte(character: char) -> bool {
    !character.is_whitespace() && !matches!(character, '(' | ')' | '"' | '<' | '>' | '=' | '!')
}

fn lex(input: &str) -> Result<Vec<Token>, FormatError> {
    let mut tokens = Vec::new();
    let mut chars = input.char_indices().peekable();
    while let Some(&(start, character)) = chars.peek() {
        if character.is_whitespace() {
            chars.next();
            continue;
        }
        match character {
            '(' | ')' => {
                chars.next();
                tokens.push(Token {
                    kind: if character == '(' {
                        TokenKind::Open
                    } else {
                        TokenKind::Close
                    },
                    span: start..start + 1,
                });
            }
            '<' | '>' | '=' | '!' => {
                chars.next();
                let equals = chars.peek().is_some_and(|&(_, next)| next == '=');
                if equals {
                    chars.next();
                }
                let op = match (character, equals) {
                    ('<', false) => CompareOp::Less,
                    ('<', true) => CompareOp::LessEqual,
                    ('>', false) => CompareOp::Greater,
                    ('>', true) => CompareOp::GreaterEqual,
                    ('=', _) => CompareOp::Equal,
                    ('!', true) => CompareOp::NotEqual,
                    _ => return Err(syntax(
                        input,
                        start..start + 1,
                        "The character \"!\" stands alone. Write \"!=\", or \"not\" for negation.",
                    )),
                };
                tokens.push(Token {
                    kind: TokenKind::Op(op),
                    span: start..start + if equals { 2 } else { 1 },
                });
            }
            '"' | '\'' => {
                chars.next();
                let mut text = String::new();
                let mut end = None;
                while let Some((index, next)) = chars.next() {
                    if next == character {
                        end = Some(index + next.len_utf8());
                        break;
                    }
                    if next == '\\' {
                        match chars.next() {
                            Some((_, escaped)) => text.push(escaped),
                            None => break,
                        }
                    } else {
                        text.push(next);
                    }
                }
                let Some(end) = end else {
                    return Err(syntax(
                        input,
                        start..input.len(),
                        "The quoted value is not closed.",
                    ));
                };
                tokens.push(Token {
                    kind: TokenKind::Word { text, quoted: true },
                    span: start..end,
                });
            }
            _ => {
                let mut end = start;
                while let Some(&(index, next)) = chars.peek() {
                    if !is_word_byte(next) {
                        break;
                    }
                    end = index + next.len_utf8();
                    chars.next();
                }
                tokens.push(Token {
                    kind: TokenKind::Word {
                        text: input[start..end].to_owned(),
                        quoted: false,
                    },
                    span: start..end,
                });
            }
        }
    }
    Ok(tokens)
}

pub(crate) fn parse(input: &str, options: &SelectParseOptions) -> Result<Node, FormatError> {
    if input.len() > options.max_input_bytes {
        return Err(error(
            input,
            DiagnosticKind::Limit,
            0..0,
            format!(
                "The selection exceeds its {}.",
                LimitExceeded::new(Resource::InputBytes, options.max_input_bytes, input.len())
                    .describe()
            ),
        )
        .exceeding(LimitExceeded::new(
            Resource::InputBytes,
            options.max_input_bytes,
            input.len(),
        )));
    }
    let tokens = lex(input)?;
    let mut parser = Parser {
        input,
        tokens,
        position: 0,
        depth: 0,
        options,
    };
    if parser.tokens.is_empty() {
        return Err(syntax(input, 0..input.len(), "The selection is empty."));
    }
    let node = parser.or()?;
    if let Some(token) = parser.tokens.get(parser.position) {
        let message = match &token.kind {
            TokenKind::Close => "This \")\" closes no \"(\".".to_owned(),
            _ => {
                "Expected \"and\", \"or\" or the end. Join terms with \"and\" or \"or\".".to_owned()
            }
        };
        return Err(syntax(input, token.span.clone(), message));
    }
    Ok(node)
}

struct Parser<'a> {
    input: &'a str,
    tokens: Vec<Token>,
    position: usize,
    depth: usize,
    options: &'a SelectParseOptions,
}

/// Every unit spelling the language recognizes after a number, and its
/// canonical spelling. A `within` distance takes the units of length; after a
/// property value every unit is an error, since property values have none.
pub(crate) const UNITS: &[(&str, &str)] = &[
    ("A", "A"),
    ("Å", "A"),
    ("angstrom", "A"),
    ("nm", "nm"),
    ("pm", "pm"),
    ("bohr", "bohr"),
    ("Da", "Da"),
    ("e", "e"),
    ("K", "K"),
    ("ps", "ps"),
    ("fs", "fs"),
    ("kJ/mol", "kJ/mol"),
    ("kcal/mol", "kcal/mol"),
    ("deg", "deg"),
    ("rad", "rad"),
];

/// The canonical spelling of a recognized unit spelling.
fn unit(word: &str) -> Option<&'static str> {
    UNITS
        .iter()
        .find(|&&(spelling, _)| spelling == word)
        .map(|&(_, canonical)| canonical)
}

/// A recognized distance unit spelling: a unit of length.
fn distance_unit(word: &str) -> Option<DistanceUnit> {
    Some(match unit(word)? {
        "A" => DistanceUnit::Angstrom,
        "nm" => DistanceUnit::Nanometer,
        "pm" => DistanceUnit::Picometer,
        "bohr" => DistanceUnit::Bohr,
        _ => return None,
    })
}

fn flag(word: &str) -> Option<Flag> {
    Some(match word {
        "aromatic" => Flag::Aromatic,
        "ring" => Flag::Ring,
        "hydrogen" => Flag::Hydrogen,
        "heavy" => Flag::Heavy,
        "polar_hydrogen" => Flag::PolarHydrogen,
        "protein" => Flag::Protein,
        "nucleic" => Flag::Nucleic,
        "water" => Flag::Water,
        "ion" => Flag::Ion,
        "ligand" => Flag::Ligand,
        "backbone" => Flag::Backbone,
        "sidechain" => Flag::Sidechain,
        _ => return None,
    })
}

fn field(word: &str) -> Option<Field> {
    Some(match word {
        "index" => Field::Index,
        "element" | "elem" => Field::Element,
        "name" => Field::Name,
        "label_name" => Field::LabelName,
        "charge" => Field::Charge,
        "isotope" => Field::Isotope,
        "bfactor" => Field::BFactor,
        "occupancy" => Field::Occupancy,
        "resname" => Field::ResName,
        "resid" => Field::ResId,
        "label_resid" => Field::LabelResId,
        "resclass" => Field::ResClass,
        "chain" => Field::Chain,
        "label_chain" => Field::LabelChain,
        "molclass" => Field::MolClass,
        "molecule" => Field::Molecule,
        "unique_molecule" => Field::UniqueMolecule,
        _ => return None,
    })
}

pub(crate) fn residue_class(word: &str) -> Option<ResidueClass> {
    word.parse().ok()
}

pub(crate) fn molecule_class(word: &str) -> Option<MoleculeClass> {
    word.parse().ok()
}

fn element(word: &str) -> Option<Element> {
    let mut characters = word.chars();
    let first = characters.next()?.to_ascii_uppercase();
    let normalized = std::iter::once(first)
        .chain(characters.map(|character| character.to_ascii_lowercase()))
        .collect::<String>();
    Element::from_symbol(&normalized)
}

/// A residue number with an optional insertion code, such as `52` or `52A`.
fn residue_number(word: &str) -> Option<(i64, Option<String>)> {
    let digits = word
        .char_indices()
        .find(|&(index, character)| {
            !(character.is_ascii_digit() || (index == 0 && character == '-'))
        })
        .map_or(word.len(), |(index, _)| index);
    let number = word[..digits].parse().ok()?;
    let code = &word[digits..];
    if !code
        .chars()
        .all(|character| character.is_ascii_alphabetic())
    {
        return None;
    }
    Some((number, (!code.is_empty()).then(|| code.to_owned())))
}

impl Parser<'_> {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.position)
    }

    fn end_span(&self) -> Range<usize> {
        self.input.len()..self.input.len()
    }

    fn keyword_at(&self, position: usize) -> Option<&str> {
        match self.tokens.get(position) {
            Some(Token {
                kind:
                    TokenKind::Word {
                        text,
                        quoted: false,
                    },
                ..
            }) => Some(text.as_str()),
            _ => None,
        }
    }

    fn peek_keyword(&self) -> Option<&str> {
        self.keyword_at(self.position)
    }

    fn expect_keyword(&mut self, keyword: &str) -> Result<Range<usize>, FormatError> {
        match self.tokens.get(self.position) {
            Some(token) if matches!(&token.kind, TokenKind::Word { text, quoted: false } if text == keyword) =>
            {
                self.position += 1;
                Ok(token.span.clone())
            }
            Some(token) => Err(syntax(
                self.input,
                token.span.clone(),
                format!("Expected \"{keyword}\"."),
            )),
            None => Err(syntax(
                self.input,
                self.end_span(),
                format!("Expected \"{keyword}\" before the end."),
            )),
        }
    }

    fn enter(&mut self, span: Range<usize>) -> Result<(), FormatError> {
        self.depth += 1;
        if self.depth > self.options.max_depth {
            return Err(error(
                self.input,
                DiagnosticKind::Limit,
                span,
                format!(
                    "The selection exceeds its {}.",
                    LimitExceeded::new(
                        Resource::ExpressionDepth,
                        self.options.max_depth,
                        self.depth
                    )
                    .describe()
                ),
            )
            .exceeding(LimitExceeded::new(
                Resource::ExpressionDepth,
                self.options.max_depth,
                self.depth,
            )));
        }
        Ok(())
    }

    fn or(&mut self) -> Result<Node, FormatError> {
        let first = self.and()?;
        if self.peek_keyword() != Some("or") {
            return Ok(first);
        }
        let start = first.span.0.start;
        let mut operands = Vec::new();
        push_flat(&mut operands, first, true);
        while self.peek_keyword() == Some("or") {
            self.position += 1;
            let operand = self.and()?;
            push_flat(&mut operands, operand, true);
        }
        let end = operands.last().map_or(start, |node| node.span.0.end);
        Ok(Node {
            kind: NodeKind::Or(operands),
            span: Span(start..end),
        })
    }

    fn and(&mut self) -> Result<Node, FormatError> {
        let first = self.unary()?;
        if self.peek_keyword() != Some("and") {
            return Ok(first);
        }
        let start = first.span.0.start;
        let mut operands = Vec::new();
        push_flat(&mut operands, first, false);
        while self.peek_keyword() == Some("and") {
            self.position += 1;
            let operand = self.unary()?;
            push_flat(&mut operands, operand, false);
        }
        let end = operands.last().map_or(start, |node| node.span.0.end);
        Ok(Node {
            kind: NodeKind::And(operands),
            span: Span(start..end),
        })
    }

    fn unary(&mut self) -> Result<Node, FormatError> {
        let Some(token) = self.peek().cloned() else {
            return Err(syntax(
                self.input,
                self.end_span(),
                "Expected a term before the end.",
            ));
        };
        self.enter(token.span.clone())?;
        let start = token.span.start;
        let node = match self.peek_keyword() {
            Some("not") => {
                self.position += 1;
                let inner = self.unary()?;
                let end = inner.span.0.end;
                Node {
                    kind: NodeKind::Not(Box::new(inner)),
                    span: Span(start..end),
                }
            }
            Some("within") => {
                self.position += 1;
                let (distance, unit) = self.distance()?;
                self.expect_keyword("of")?;
                let reference = self.prefix_operand(start)?;
                let end = reference.span.0.end;
                Node {
                    kind: NodeKind::Within {
                        distance,
                        unit,
                        reference: Box::new(SelectionExpr { root: reference }),
                    },
                    span: Span(start..end),
                }
            }
            Some(word @ ("byres" | "bychain" | "bymolecule")) => {
                let level = match word {
                    "byres" => Level::Residue,
                    "bychain" => Level::Chain,
                    _ => Level::Molecule,
                };
                self.position += 1;
                self.expand(start, level)?
            }
            Some("same") => {
                self.position += 1;
                let level = match self.peek_keyword() {
                    Some("residue") => Level::Residue,
                    Some("chain") => Level::Chain,
                    Some("molecule") => Level::Molecule,
                    _ => {
                        let span = self
                            .peek()
                            .map_or(self.end_span(), |token| token.span.clone());
                        return Err(syntax(
                            self.input,
                            span,
                            "Expected \"residue\", \"chain\" or \"molecule\" after \"same\".",
                        ));
                    }
                };
                self.position += 1;
                self.expect_keyword("as")?;
                self.expand(start, level)?
            }
            Some("bonded") => {
                self.position += 1;
                self.expect_keyword("to")?;
                let inner = self.prefix_operand(start)?;
                let end = inner.span.0.end;
                Node {
                    kind: NodeKind::Bonded(Box::new(inner)),
                    span: Span(start..end),
                }
            }
            _ => self.primary()?,
        };
        self.depth -= 1;
        Ok(node)
    }

    fn expand(&mut self, start: usize, level: Level) -> Result<Node, FormatError> {
        let inner = self.prefix_operand(start)?;
        let end = inner.span.0.end;
        Ok(Node {
            kind: NodeKind::Expand {
                level,
                inner: Box::new(inner),
            },
            span: Span(start..end),
        })
    }

    /// The operand of a prefix operator that starts at `start`: one term.
    ///
    /// Other tools let `byres`, `within … of` and the like reach across a
    /// following `and` or `or`, so an operand that is not in parentheses
    /// and is followed by one is refused rather than read one way.
    fn prefix_operand(&mut self, start: usize) -> Result<Node, FormatError> {
        let grouped = matches!(
            self.peek(),
            Some(Token {
                kind: TokenKind::Open,
                ..
            })
        );
        let operand = self.unary()?;
        if grouped {
            return Ok(operand);
        }
        let Some(joiner @ ("and" | "or")) = self.peek_keyword() else {
            return Ok(operand);
        };
        let joiner = joiner.to_owned();
        let joiner_span = self.tokens[self.position].span.clone();
        let operator = self.input[start..operand.span.0.start].trim_end();
        let term = &self.input[operand.span.0.clone()];
        Err(syntax(
            self.input,
            start..joiner_span.end,
            format!(
                "Parenthesize what \"{operator}\" applies to before \"{joiner}\": \
                 write \"{operator} ({term}) {joiner} …\" or \"{operator} ({term} {joiner} …)\"."
            ),
        ))
    }

    fn distance(&mut self) -> Result<(f64, DistanceUnit), FormatError> {
        let Some(token) = self.peek().cloned() else {
            return Err(syntax(
                self.input,
                self.end_span(),
                "Expected a distance after \"within\".",
            ));
        };
        let TokenKind::Word {
            text,
            quoted: false,
        } = &token.kind
        else {
            return Err(syntax(
                self.input,
                token.span,
                "Expected a distance after \"within\".",
            ));
        };
        let distance = text
            .parse::<f64>()
            .ok()
            .filter(|distance| distance.is_finite() && *distance >= 0.0)
            .ok_or_else(|| {
                invalid(
                    self.input,
                    token.span.clone(),
                    "The distance is not a non-negative number. Separate it from its unit.",
                )
            })?;
        self.position += 1;
        let unit = match self.peek_keyword().and_then(distance_unit) {
            Some(unit) => {
                self.position += 1;
                unit
            }
            None => DistanceUnit::Angstrom,
        };
        Ok((distance, unit))
    }

    /// Whether the next token can be a value rather than the end of a list.
    fn at_value(&self) -> bool {
        match self.peek() {
            Some(Token {
                kind: TokenKind::Word { quoted: true, .. },
                ..
            }) => true,
            Some(Token {
                kind:
                    TokenKind::Word {
                        text,
                        quoted: false,
                    },
                ..
            }) => {
                !KEYWORDS.contains(&text.as_str())
                    && !text.starts_with(['#', '$'])
                    && !self.options.is_host_keyword(text)
            }
            _ => false,
        }
    }

    /// Whether the next word is a class name after a class keyword: class
    /// names such as `water` are also keywords, and are values here.
    fn at_class_name(&self, field: &Field) -> bool {
        self.peek_keyword()
            .is_some_and(|word| match field.value_type() {
                FieldType::ResidueClass => residue_class(word).is_some(),
                FieldType::MoleculeClass => molecule_class(word).is_some(),
                _ => false,
            })
    }

    fn primary(&mut self) -> Result<Node, FormatError> {
        let token = self.peek().cloned().ok_or_else(|| {
            syntax(
                self.input,
                self.end_span(),
                "Expected a term before the end.",
            )
        })?;
        let start = token.span.start;
        match &token.kind {
            TokenKind::Open => {
                self.position += 1;
                let mut inner = self.or()?;
                match self.peek() {
                    Some(Token {
                        kind: TokenKind::Close,
                        span,
                    }) => {
                        inner.span = Span(start..span.end);
                        self.position += 1;
                        Ok(inner)
                    }
                    Some(other) => Err(syntax(
                        self.input,
                        other.span.clone(),
                        "Expected \")\", \"and\" or \"or\".",
                    )),
                    None => Err(syntax(
                        self.input,
                        start..start + 1,
                        "This \"(\" is not closed.",
                    )),
                }
            }
            TokenKind::Close => Err(syntax(
                self.input,
                token.span,
                "Expected a term before \")\".",
            )),
            TokenKind::Op(_) => Err(syntax(
                self.input,
                token.span,
                "The comparison has no keyword before it, as in \"bfactor > 50\".",
            )),
            TokenKind::Word { text, quoted: true } => Err(syntax(
                self.input,
                token.span.clone(),
                format!("Expected a keyword, not the value {text:?}."),
            )),
            TokenKind::Word {
                text,
                quoted: false,
            } => {
                let text = text.clone();
                self.position += 1;
                let leaf = |kind| Node {
                    kind,
                    span: Span(token.span.clone()),
                };
                if text == "all" {
                    return Ok(leaf(NodeKind::All));
                }
                if text == "none" {
                    return Ok(leaf(NodeKind::None));
                }
                if let Some(flag) = flag(&text) {
                    return Ok(leaf(NodeKind::Flag(flag)));
                }
                if let Some(reference) = text.strip_prefix('#') {
                    if reference.is_empty() {
                        return Err(syntax(self.input, token.span, "\"#\" needs a reference."));
                    }
                    return Ok(leaf(NodeKind::Host(
                        HostTermKind::Reference,
                        reference.to_owned(),
                    )));
                }
                if let Some(name) = text.strip_prefix('$') {
                    if name.is_empty() {
                        return Err(syntax(self.input, token.span, "\"$\" needs a name."));
                    }
                    return Ok(leaf(NodeKind::Host(HostTermKind::Named, name.to_owned())));
                }
                if self.options.is_host_keyword(&text) {
                    return Ok(leaf(NodeKind::Host(HostTermKind::Keyword, text)));
                }
                match text.as_str() {
                    "smarts" => return self.smarts(start),
                    "property" => return self.property(start),
                    _ => {}
                }
                let Some(field) = field(&text) else {
                    return Err(syntax(
                        self.input,
                        token.span,
                        format!("The word {text:?} is not a keyword."),
                    ));
                };
                self.field(start, field)
            }
        }
    }

    /// The next word, quoted or not, as a raw value.
    fn word(&mut self, what: &str) -> Result<(String, bool, Range<usize>), FormatError> {
        match self.peek().cloned() {
            Some(Token {
                kind: TokenKind::Word { text, quoted },
                span,
            }) => {
                self.position += 1;
                Ok((text, quoted, span))
            }
            Some(token) => Err(syntax(self.input, token.span, format!("Expected {what}."))),
            None => Err(syntax(
                self.input,
                self.end_span(),
                format!("Expected {what} before the end."),
            )),
        }
    }

    fn smarts(&mut self, start: usize) -> Result<Node, FormatError> {
        let (text, _, span) = self.word("a SMARTS pattern")?;
        if let Err(error) = kekule_chem::smarts::parse(&text) {
            return Err(invalid(
                self.input,
                span.clone(),
                format!("The SMARTS pattern {text:?} is invalid."),
            )
            .with_source(error));
        }
        Ok(Node {
            kind: NodeKind::Smarts(text),
            span: Span(start..span.end),
        })
    }

    fn property(&mut self, start: usize) -> Result<Node, FormatError> {
        // Any string is a key; quote one that is no bare word.
        let (key, _, span) = self.word("a property key")?;
        let field = Field::Property(key.clone());
        if matches!(self.peek().map(|token| &token.kind), Some(TokenKind::Op(_))) || self.at_value()
        {
            return self.field(start, field);
        }
        Ok(Node {
            kind: NodeKind::PropertyTrue(key),
            span: Span(start..span.end),
        })
    }

    fn field(&mut self, start: usize, field: Field) -> Result<Node, FormatError> {
        if let Some(Token {
            kind: TokenKind::Op(op),
            span,
        }) = self.peek().cloned()
        {
            self.position += 1;
            if !field.is_ordered() && !matches!(op, CompareOp::Equal | CompareOp::NotEqual) {
                return Err(syntax(
                    self.input,
                    span,
                    "Ordering comparisons apply only to numeric keywords.",
                ));
            }
            let (text, quoted, value_span) = self.word("a value after the comparison")?;
            self.refuse_comma(&text, quoted, &value_span)?;
            let value = self.literal(&field, &text, quoted, value_span.clone())?;
            self.refuse_unit(&value)?;
            return Ok(Node {
                kind: NodeKind::Compare { field, op, value },
                span: Span(start..value_span.end.max(self.previous_end())),
            });
        }
        let mut values = Vec::new();
        while self.at_value() || self.at_class_name(&field) {
            let (text, quoted, span) = self.word("a value")?;
            self.refuse_comma(&text, quoted, &span)?;
            if field.is_ordered()
                && !quoted
                && self.peek_keyword() != Some("to")
                && let Some((low, high)) = range_halves(&text)
            {
                let split = low.len();
                let low_span = span.start..span.start + split;
                let high_span = span.start + split + 1..span.end;
                // A property range needs numbers on both sides; `a-b` is
                // otherwise one text value.
                let splits = field.value_type() != FieldType::Property || is_property_range(&text);
                if splits
                    && let (Ok(low), Ok(high)) = (
                        self.literal(&field, low, false, low_span),
                        self.literal(&field, high, false, high_span),
                    )
                {
                    self.refuse_unit(&high)?;
                    self.refuse_empty_range(&low, &high, span)?;
                    values.push(ValueMatch::Range(low, high));
                    continue;
                }
            }
            // The value, then possibly `to` and the range's end.
            let low = self.literal(&field, &text, quoted, span.clone())?;
            self.refuse_unit(&low)?;
            if self.peek_keyword() == Some("to") {
                if !field.is_ordered() {
                    return Err(syntax(
                        self.input,
                        self.peek().map_or(span, |token| token.span.clone()),
                        "Ranges apply only to numeric keywords.",
                    ));
                }
                self.position += 1;
                let (high_text, high_quoted, high_span) = self.word("the end of a range")?;
                self.refuse_comma(&high_text, high_quoted, &high_span)?;
                let high = self.literal(&field, &high_text, high_quoted, high_span.clone())?;
                self.refuse_unit(&high)?;
                self.refuse_empty_range(&low, &high, span.start..high_span.end)?;
                values.push(ValueMatch::Range(low, high));
                continue;
            }
            values.push(ValueMatch::Exact(low));
        }
        if values.is_empty() {
            let span = self
                .peek()
                .map_or(self.end_span(), |token| token.span.clone());
            return Err(syntax(self.input, span, "Expected a value."));
        }
        Ok(Node {
            kind: NodeKind::Match { field, values },
            span: Span(start..self.previous_end()),
        })
    }

    fn previous_end(&self) -> usize {
        self.position
            .checked_sub(1)
            .and_then(|index| self.tokens.get(index))
            .map_or(0, |token| token.span.end)
    }

    /// Refuses a bare value with a comma: values are separated by spaces.
    fn refuse_comma(
        &self,
        text: &str,
        quoted: bool,
        span: &Range<usize>,
    ) -> Result<(), FormatError> {
        if quoted || !text.contains(',') {
            return Ok(());
        }
        Err(syntax(
            self.input,
            span.clone(),
            "Values are separated by spaces, not commas. Quote a value that contains a comma.",
        ))
    }

    /// Refuses a range whose start lies above its end, which would match
    /// nothing.
    fn refuse_empty_range(
        &self,
        low: &Literal,
        high: &Literal,
        span: Range<usize>,
    ) -> Result<(), FormatError> {
        let empty = match (low, high) {
            (Literal::Real(low), Literal::Real(high)) => low > high,
            // A property's column may hold text, which orders
            // lexicographically on the literal as it was written, so a
            // numerically reversed range can still match. Refuse only a
            // range that is empty whichever way the column reads.
            (
                Literal::Property {
                    text: low_text,
                    number: Some(low),
                },
                Literal::Property {
                    text: high_text,
                    number: Some(high),
                },
            ) => low > high && low_text > high_text,
            _ => super::eval::order(low, high) == Some(std::cmp::Ordering::Greater),
        };
        if !empty {
            return Ok(());
        }
        let text = &self.input[span.clone()];
        Err(invalid(
            self.input,
            span,
            format!("The range {text:?} matches nothing, because its start lies above its end."),
        ))
    }

    /// Refuses a unit after a property number: property values have none.
    fn refuse_unit(&self, literal: &Literal) -> Result<(), FormatError> {
        if !matches!(
            literal,
            Literal::Property {
                number: Some(_),
                ..
            }
        ) {
            return Ok(());
        }
        match self.peek() {
            Some(Token {
                kind:
                    TokenKind::Word {
                        text,
                        quoted: false,
                    },
                span,
            }) if is_unit(text) => Err(syntax(
                self.input,
                span.clone(),
                "Property values have no unit. Write the number in the property's own unit.",
            )),
            _ => Ok(()),
        }
    }

    fn literal(
        &self,
        field: &Field,
        text: &str,
        quoted: bool,
        span: Range<usize>,
    ) -> Result<Literal, FormatError> {
        let fail = |what: &str| {
            invalid(
                self.input,
                span.clone(),
                format!("The value {text:?} is not {what}."),
            )
        };
        Ok(match field.value_type() {
            FieldType::Integer => Literal::Integer(text.parse().map_err(|_| fail("an integer"))?),
            FieldType::Real => Literal::Real(
                text.parse::<f64>()
                    .ok()
                    .filter(|value| value.is_finite())
                    .ok_or_else(|| fail("a finite number"))?,
            ),
            // Bare text with `*` or `?` is a pattern; quoted text is literal.
            FieldType::Text if !quoted && text.contains(['*', '?']) => {
                Literal::Pattern(text.to_owned())
            }
            FieldType::Text => Literal::Text(text.to_owned()),
            FieldType::Element => {
                Literal::Element(element(text).ok_or_else(|| fail("an element symbol"))?)
            }
            FieldType::ResId => {
                let (number, insertion_code) =
                    residue_number(text).ok_or_else(|| fail("a residue number"))?;
                Literal::ResId {
                    number,
                    insertion_code,
                }
            }
            FieldType::ResidueClass => {
                Literal::ResidueClass(residue_class(text).ok_or_else(|| fail("a residue class"))?)
            }
            FieldType::MoleculeClass => Literal::MoleculeClass(
                molecule_class(text).ok_or_else(|| fail("a molecule class"))?,
            ),
            FieldType::Property => {
                let number = if quoted { None } else { property_number(text) };
                Literal::Property {
                    text: text.to_owned(),
                    number,
                }
            }
        })
    }
}

/// The two sides of a bare `low-high` range, split at the first `-` after
/// the first character, so `-2--1` is `-2` to `-1`.
fn range_halves(word: &str) -> Option<(&str, &str)> {
    let split = word
        .char_indices()
        .skip(1)
        .find(|&(_, character)| character == '-')?
        .0;
    Some((&word[..split], &word[split + 1..]))
}

/// The number a bare property word reads as.
pub(crate) fn property_number(word: &str) -> Option<f64> {
    word.parse::<f64>().ok().filter(|value| value.is_finite())
}

/// Whether a bare property word reads as a range, as `1-2` does.
pub(crate) fn is_property_range(word: &str) -> bool {
    range_halves(word).is_some_and(|(low, high)| {
        property_number(low).is_some() && property_number(high).is_some()
    })
}

/// Whether a bare word reads as a unit after a number, which a property
/// value refuses.
pub(crate) fn is_unit(word: &str) -> bool {
    unit(word).is_some()
}

/// Appends `node`, splicing in the operands of a nested operator of the
/// same kind, so equal expressions have one form.
fn push_flat(operands: &mut Vec<Node>, node: Node, or: bool) {
    match node.kind {
        NodeKind::Or(inner) if or => operands.extend(inner),
        NodeKind::And(inner) if !or => operands.extend(inner),
        kind => operands.push(Node {
            kind,
            span: node.span,
        }),
    }
}

#[cfg(test)]
mod tests;
