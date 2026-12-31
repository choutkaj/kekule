//! The conformance corpus pins every keyword, distance unit, comparison,
//! and class name in its role: a keyword where it acts as one, a distance
//! unit after the number of a `within`, a class name after `resclass` or
//! `molclass`. A unit after a property value is a parse error.

use std::collections::BTreeSet;

use super::{
    distance_unit, lex, molecule_class, parse, residue_class, unit, TokenKind, KEYWORDS, UNITS,
};
use crate::select::ast::{CompareOp, Literal, Node, NodeKind, ValueMatch};
use crate::select::SelectParseOptions;
use kekule_core::topology::{MoleculeClass, ResidueClass};

/// The conformance corpus: structure, expression, and expected atoms per line.
const CORPUS: &str = include_str!("../../../../kekule/tests/fixtures/select/conformance.txt");

const MESSAGE: &str = "add a line for it to crates/kekule/tests/fixtures/select/conformance.txt";

fn expressions() -> Vec<&'static str> {
    CORPUS
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            line.split('\t')
                .nth(1)
                .expect("a corpus line has three fields")
        })
        .collect()
}

fn parsed(text: &str) -> Option<Node> {
    parse(text, &SelectParseOptions::default()).ok()
}

/// An unquoted word of a corpus expression that acts in its role, and the
/// unquoted words before it.
struct Use {
    word: &'static str,
    before: Vec<&'static str>,
}

/// The unquoted words of the corpus that act in their role: quoting one
/// changes what its expression parses to, so it is no plain value there.
fn acting() -> Vec<Use> {
    let mut uses = Vec::new();
    for expression in expressions() {
        let parsed_as = parsed(expression).expect("corpus expressions parse");
        let tokens = lex(expression).expect("corpus expressions lex");
        let words = tokens
            .iter()
            .map(|token| match &token.kind {
                TokenKind::Word { quoted: false, .. } => Some(&expression[token.span.clone()]),
                _ => None,
            })
            .collect::<Vec<_>>();
        for (index, token) in tokens.iter().enumerate() {
            let Some(word) = words[index] else { continue };
            let quoted = format!(
                "{}\"{word}\"{}",
                &expression[..token.span.start],
                &expression[token.span.end..]
            );
            if parsed(&quoted).as_ref() != Some(&parsed_as) {
                uses.push(Use {
                    word,
                    before: words[..index].iter().flatten().copied().collect(),
                });
            }
        }
    }
    uses
}

/// The names of the class literals of `node` and its operands.
fn classes(
    node: &Node,
    residues: &mut BTreeSet<&'static str>,
    molecules: &mut BTreeSet<&'static str>,
) {
    let mut literal = |literal: &Literal| match literal {
        Literal::ResidueClass(class) => {
            residues.insert(class.name());
        }
        Literal::MoleculeClass(class) => {
            molecules.insert(class.name());
        }
        _ => {}
    };
    match &node.kind {
        NodeKind::And(operands) | NodeKind::Or(operands) => {
            for operand in operands {
                classes(operand, residues, molecules);
            }
        }
        NodeKind::Not(inner) | NodeKind::Expand { inner, .. } | NodeKind::Bonded(inner) => {
            classes(inner, residues, molecules);
        }
        NodeKind::Within { reference, .. } => classes(&reference.root, residues, molecules),
        NodeKind::Match { values, .. } => {
            for value in values {
                match value {
                    ValueMatch::Exact(value) => literal(value),
                    ValueMatch::Range(low, high) => {
                        literal(low);
                        literal(high);
                    }
                }
            }
        }
        NodeKind::Compare { value, .. } => literal(value),
        NodeKind::All
        | NodeKind::None
        | NodeKind::Flag(_)
        | NodeKind::PropertyTrue(_)
        | NodeKind::Smarts(_)
        | NodeKind::Host(..) => {}
    }
}

/// Every residue class; the match stops compiling when a class is added.
fn residue_classes() -> Vec<ResidueClass> {
    use ResidueClass::*;
    let all = vec![
        AminoAcid,
        DnaNucleotide,
        RnaNucleotide,
        Carbohydrate,
        Water,
        Ion,
        Other,
    ];
    for class in &all {
        match class {
            AminoAcid | DnaNucleotide | RnaNucleotide | Carbohydrate | Water | Ion | Other => {}
        }
    }
    all
}

/// Every molecule class; the match stops compiling when a class is added.
fn molecule_classes() -> Vec<MoleculeClass> {
    use MoleculeClass::*;
    let all = vec![
        Protein,
        Dna,
        Rna,
        Carbohydrate,
        Water,
        Ion,
        SmallMolecule,
        Other,
    ];
    for class in &all {
        match class {
            Protein | Dna | Rna | Carbohydrate | Water | Ion | SmallMolecule | Other => {}
        }
    }
    all
}

/// Every comparison spelling. The lexer reads comparisons character by
/// character, so there is no table to read them from: this lists every
/// operator by its canonical symbol, the match stops compiling when one is
/// added, and `=` is the one alias.
fn comparisons() -> Vec<(&'static str, CompareOp)> {
    use CompareOp::*;
    let mut all = [Less, LessEqual, Greater, GreaterEqual, Equal, NotEqual]
        .into_iter()
        .map(|op| {
            match op {
                Less | LessEqual | Greater | GreaterEqual | Equal | NotEqual => {}
            }
            (op.symbol(), op)
        })
        .collect::<Vec<_>>();
    all.push(("=", Equal));
    all
}

fn assert_none_missing(kind: &str, missing: Vec<&str>) {
    assert!(missing.is_empty(), "{kind} {missing:?}: {MESSAGE}");
}

#[test]
fn the_corpus_uses_every_keyword_as_a_keyword() {
    let acting = acting();
    let missing = KEYWORDS
        .iter()
        .copied()
        .filter(|keyword| !acting.iter().any(|used| used.word == *keyword))
        .collect();
    assert_none_missing("keywords", missing);
}

#[test]
fn the_corpus_uses_every_distance_unit_after_within() {
    let acting = acting();
    // Whether `within` is the last of `within` and `property` before a use.
    let after_within = |used: &Use| {
        used.before
            .iter()
            .rev()
            .find(|word| matches!(**word, "within" | "property"))
            .is_some_and(|word| *word == "within")
    };
    for &(spelling, _) in UNITS {
        assert!(unit(spelling).is_some(), "{spelling} is a unit");
    }
    let missing = UNITS
        .iter()
        .map(|&(spelling, _)| spelling)
        .filter(|spelling| {
            distance_unit(spelling).is_some()
                && !acting
                    .iter()
                    .any(|used| used.word == *spelling && after_within(used))
        })
        .collect();
    assert_none_missing("distance units after within", missing);
}

#[test]
fn every_unit_after_a_property_number_is_refused() {
    let message = "Property values have no unit. Write the number in the property's own unit.";
    for &(spelling, _) in UNITS {
        for text in [
            format!("property q < 1.5 {spelling}"),
            format!("property q 1 {spelling}"),
            format!("property q 1-2 {spelling}"),
            format!("property q 1 {spelling} to 2"),
            format!("property q 1 to 2 {spelling}"),
        ] {
            let error = parse(&text, &SelectParseOptions::default()).unwrap_err();
            assert!(error.to_string().ends_with(message), "{text}: {error}");
            let start = text.rfind(spelling).unwrap();
            assert_eq!(error.span(), Some(start..start + spelling.len()), "{text}");
        }
        // Quoted, the spelling is a value.
        assert!(parsed(&format!("property q 1 \"{spelling}\"")).is_some());
    }
}

#[test]
fn the_corpus_uses_every_class_name_after_its_keyword() {
    let (mut residues, mut molecules) = (BTreeSet::new(), BTreeSet::new());
    for expression in expressions() {
        classes(&parsed(expression).unwrap(), &mut residues, &mut molecules);
    }
    for class in residue_classes() {
        assert_eq!(residue_class(class.name()), Some(class));
    }
    let missing = residue_classes()
        .into_iter()
        .map(ResidueClass::name)
        .filter(|name| !residues.contains(name))
        .collect();
    assert_none_missing("residue classes after resclass", missing);
    for class in molecule_classes() {
        assert_eq!(molecule_class(class.name()), Some(class));
    }
    let missing = molecule_classes()
        .into_iter()
        .map(MoleculeClass::name)
        .filter(|name| !molecules.contains(name))
        .collect();
    assert_none_missing("molecule classes after molclass", missing);
}

#[test]
fn the_corpus_uses_every_comparison() {
    let mut spelled = BTreeSet::new();
    for expression in expressions() {
        for token in lex(expression).unwrap() {
            if let TokenKind::Op(_) = token.kind {
                spelled.insert(&expression[token.span]);
            }
        }
    }
    for (spelling, op) in comparisons() {
        let tokens = lex(spelling).unwrap();
        assert_eq!(tokens.len(), 1);
        assert_eq!(tokens[0].kind, TokenKind::Op(op));
    }
    let missing = comparisons()
        .into_iter()
        .map(|(spelling, _)| spelling)
        .filter(|spelling| !spelled.contains(spelling))
        .collect();
    assert_none_missing("comparisons", missing);
}
