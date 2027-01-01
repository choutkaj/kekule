//! Canonical printing of selection expressions.

use std::fmt::{self, Write};

use super::ast::{
    DistanceUnit, Field, Flag, HostTermKind, Level, Literal, Node, NodeKind, ValueMatch,
};
use super::syntax::{is_property_range, is_unit, property_number, KEYWORDS};

/// Binding strength: an operand weaker than its position requires is
/// parenthesized.
fn strength(node: &Node) -> u8 {
    match node.kind {
        NodeKind::Or(_) => 1,
        NodeKind::And(_) => 2,
        _ => 3,
    }
}

pub(crate) fn node(formatter: &mut fmt::Formatter<'_>, node: &Node, required: u8) -> fmt::Result {
    followed_node(formatter, node, required, false)
}

/// Writes `node`; `followed` says an `and` or `or` follows it unenclosed,
/// where the operand of a prefix operator must be in parentheses.
fn followed_node(
    formatter: &mut fmt::Formatter<'_>,
    node: &Node,
    required: u8,
    followed: bool,
) -> fmt::Result {
    let parenthesize = strength(node) < required;
    let followed = followed && !parenthesize;
    if parenthesize {
        formatter.write_char('(')?;
    }
    match &node.kind {
        NodeKind::All => formatter.write_str("all")?,
        NodeKind::None => formatter.write_str("none")?,
        NodeKind::Or(operands) => operator(formatter, operands, " or ", 2, followed)?,
        NodeKind::And(operands) => operator(formatter, operands, " and ", 3, followed)?,
        NodeKind::Not(inner) => {
            formatter.write_str("not ")?;
            followed_node(formatter, inner, 3, followed)?;
        }
        NodeKind::Within {
            distance,
            unit,
            reference,
        } => {
            write!(formatter, "within {distance}")?;
            match unit {
                DistanceUnit::Angstrom => {}
                DistanceUnit::Nanometer => formatter.write_str(" nm")?,
                DistanceUnit::Picometer => formatter.write_str(" pm")?,
                DistanceUnit::Bohr => formatter.write_str(" bohr")?,
            }
            formatter.write_str(" of ")?;
            prefix_operand(formatter, &reference.root, followed)?;
        }
        NodeKind::Expand { level, inner } => {
            formatter.write_str(match level {
                Level::Residue => "byres ",
                Level::Chain => "bychain ",
                Level::Molecule => "bymolecule ",
            })?;
            prefix_operand(formatter, inner, followed)?;
        }
        NodeKind::Bonded(inner) => {
            formatter.write_str("bonded to ")?;
            prefix_operand(formatter, inner, followed)?;
        }
        NodeKind::Flag(flag) => formatter.write_str(flag_name(*flag))?,
        NodeKind::Match { field, values } => {
            field_name(formatter, field)?;
            for value in values {
                formatter.write_char(' ')?;
                match value {
                    ValueMatch::Exact(literal) => self::literal(formatter, literal)?,
                    ValueMatch::Range(low, high) => {
                        self::literal(formatter, low)?;
                        if is_nonnegative(low) && is_nonnegative(high) {
                            formatter.write_char('-')?;
                        } else {
                            formatter.write_str(" to ")?;
                        }
                        self::literal(formatter, high)?;
                    }
                }
            }
        }
        NodeKind::Compare { field, op, value } => {
            field_name(formatter, field)?;
            write!(formatter, " {} ", op.symbol())?;
            literal(formatter, value)?;
        }
        NodeKind::PropertyTrue(key) => {
            formatter.write_str("property ")?;
            property_key(formatter, key)?;
        }
        NodeKind::Smarts(pattern) => {
            formatter.write_str("smarts ")?;
            quoted(formatter, pattern)?;
        }
        NodeKind::Host(kind, text) => match kind {
            HostTermKind::Reference => write!(formatter, "#{text}")?,
            HostTermKind::Named => write!(formatter, "${text}")?,
            HostTermKind::Keyword => formatter.write_str(text)?,
        },
    }
    if parenthesize {
        formatter.write_char(')')?;
    }
    Ok(())
}

fn operator(
    formatter: &mut fmt::Formatter<'_>,
    operands: &[Node],
    separator: &str,
    required: u8,
    followed: bool,
) -> fmt::Result {
    for (index, operand) in operands.iter().enumerate() {
        if index > 0 {
            formatter.write_str(separator)?;
        }
        let followed = followed || index + 1 < operands.len();
        followed_node(formatter, operand, required, followed)?;
    }
    Ok(())
}

/// Writes the operand of a prefix operator, in parentheses where an `and`
/// or `or` follows it.
fn prefix_operand(
    formatter: &mut fmt::Formatter<'_>,
    operand: &Node,
    followed: bool,
) -> fmt::Result {
    if followed && strength(operand) >= 3 {
        formatter.write_char('(')?;
        node(formatter, operand, 0)?;
        formatter.write_char(')')
    } else {
        followed_node(formatter, operand, 3, followed)
    }
}

pub(crate) const fn flag_name(flag: Flag) -> &'static str {
    match flag {
        Flag::Aromatic => "aromatic",
        Flag::Ring => "ring",
        Flag::Hydrogen => "hydrogen",
        Flag::Heavy => "heavy",
        Flag::PolarHydrogen => "polar_hydrogen",
        Flag::Protein => "protein",
        Flag::Nucleic => "nucleic",
        Flag::Water => "water",
        Flag::Ion => "ion",
        Flag::Ligand => "ligand",
        Flag::Backbone => "backbone",
        Flag::Sidechain => "sidechain",
    }
}

pub(crate) fn field_name(formatter: &mut fmt::Formatter<'_>, field: &Field) -> fmt::Result {
    formatter.write_str(match field {
        Field::Index => "index",
        Field::Element => "element",
        Field::Name => "name",
        Field::LabelName => "label_name",
        Field::Charge => "charge",
        Field::Isotope => "isotope",
        Field::BFactor => "bfactor",
        Field::Occupancy => "occupancy",
        Field::Property(key) => {
            formatter.write_str("property ")?;
            return property_key(formatter, key);
        }
        Field::ResName => "resname",
        Field::ResId => "resid",
        Field::LabelResId => "label_resid",
        Field::ResClass => "resclass",
        Field::Chain => "chain",
        Field::LabelChain => "label_chain",
        Field::MolClass => "molclass",
        Field::Molecule => "molecule",
        Field::UniqueMolecule => "unique_molecule",
    })
}

fn is_nonnegative(literal: &Literal) -> bool {
    match literal {
        Literal::Integer(value) => *value >= 0,
        Literal::ResId { number, .. } => *number >= 0,
        Literal::Real(value) => *value >= 0.0 && !value.is_sign_negative(),
        _ => false,
    }
}

fn literal(formatter: &mut fmt::Formatter<'_>, literal: &Literal) -> fmt::Result {
    match literal {
        Literal::Integer(value) => write!(formatter, "{value}"),
        Literal::Real(value) => write!(formatter, "{value}"),
        Literal::Text(text) => word(formatter, text),
        // A pattern reads back as itself only bare.
        Literal::Pattern(pattern) => formatter.write_str(pattern),
        Literal::Element(element) => formatter.write_str(element.symbol()),
        Literal::ResId {
            number,
            insertion_code,
        } => {
            write!(formatter, "{number}")?;
            if let Some(code) = insertion_code {
                formatter.write_str(code)?;
            }
            Ok(())
        }
        Literal::ResidueClass(class) => formatter.write_str(class.name()),
        Literal::MoleculeClass(class) => formatter.write_str(class.name()),
        Literal::Property { text, number } => {
            // Bare text reads back as a number, a range such as `1-2`, or,
            // after a number, a refused unit; such text stays quoted.
            if number.is_none()
                && (property_number(text).is_some() || is_property_range(text) || is_unit(text))
            {
                quoted(formatter, text)
            } else {
                word(formatter, text)
            }
        }
    }
}

/// Writes a property key bare when it is an identifier (a letter or `_`,
/// then letters, digits, `_`, `-` or `.`), else quoted, so any key reads
/// back as itself.
fn property_key(formatter: &mut fmt::Formatter<'_>, key: &str) -> fmt::Result {
    let mut bytes = key.bytes();
    let identifier = bytes
        .next()
        .is_some_and(|first| first.is_ascii_alphabetic() || first == b'_')
        && bytes.all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'.'));
    if identifier {
        formatter.write_str(key)
    } else {
        quoted(formatter, key)
    }
}

/// Writes `text` bare when it reads back as the same value, else quoted.
///
/// Lower-case identifiers are always quoted, so a value can never read back
/// as a keyword, including host keywords and keywords added later.
fn word(formatter: &mut fmt::Formatter<'_>, text: &str) -> fmt::Result {
    let identifier_like = text
        .chars()
        .all(|character| character.is_ascii_lowercase() || character == '_');
    let safe = !text.is_empty()
        && !identifier_like
        && !KEYWORDS.contains(&text)
        && !text.starts_with(['\'', '#', '$'])
        && text.chars().all(|character| {
            !character.is_whitespace()
                && !matches!(
                    character,
                    '(' | ')' | '"' | '<' | '>' | '=' | '!' | '\\' | ',' | '*' | '?'
                )
        });
    if safe {
        formatter.write_str(text)
    } else {
        quoted(formatter, text)
    }
}

fn quoted(formatter: &mut fmt::Formatter<'_>, text: &str) -> fmt::Result {
    formatter.write_char('"')?;
    for character in text.chars() {
        if matches!(character, '"' | '\\') {
            formatter.write_char('\\')?;
        }
        formatter.write_char(character)?;
    }
    formatter.write_char('"')
}
