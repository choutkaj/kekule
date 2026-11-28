use std::collections::BTreeSet;

use super::{distance_unit, lex, molecule_class, residue_class, unit, TokenKind, KEYWORDS};
use crate::selection_language::ast::{CompareOp, DistanceUnit};
use crate::selection_language::print::{molecule_class_name, residue_class_name};
use crate::topology::{MoleculeClass, ResidueClass};

/// The conformance corpus: structure, expression, and expected atoms per line.
const CORPUS: &str = include_str!("../../../tests/fixtures/select/conformance.txt");

/// Every unquoted word and operator spelling of the corpus's expressions.
fn spellings() -> BTreeSet<String> {
    let mut spellings = BTreeSet::new();
    for line in CORPUS.lines().filter(|line| !line.starts_with('#')) {
        let expression = line
            .split('\t')
            .nth(1)
            .expect("a corpus line has three fields");
        for token in lex(expression).expect("corpus expressions lex") {
            match token.kind {
                TokenKind::Word { quoted: true, .. } => {}
                TokenKind::Word { text, .. } => {
                    spellings.insert(text);
                }
                _ => {
                    spellings.insert(expression[token.span].to_owned());
                }
            }
        }
    }
    spellings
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

/// Every comparison spelling; the match stops compiling when an operator
/// is added.
fn comparisons() -> Vec<(&'static str, CompareOp)> {
    use CompareOp::*;
    let all = vec![
        ("<", Less),
        ("<=", LessEqual),
        (">", Greater),
        (">=", GreaterEqual),
        ("==", Equal),
        ("=", Equal),
        ("!=", NotEqual),
    ];
    for (_, op) in &all {
        match op {
            Less | LessEqual | Greater | GreaterEqual | Equal | NotEqual => {}
        }
    }
    all
}

/// Every unit spelling. Distance units are checked against every
/// `DistanceUnit`; the match stops compiling when one is added.
fn units() -> Vec<&'static str> {
    let all = vec![
        "A", "Å", "angstrom", "nm", "pm", "bohr", "Da", "e", "K", "ps", "fs", "kJ/mol", "kcal/mol",
        "deg", "rad",
    ];
    for spelling in &all {
        if let Some(distance) = distance_unit(spelling) {
            match distance {
                DistanceUnit::Angstrom
                | DistanceUnit::Nanometer
                | DistanceUnit::Picometer
                | DistanceUnit::Bohr => {}
            }
        }
    }
    all
}

#[test]
fn the_conformance_corpus_pins_every_keyword_operator_unit_and_class() {
    let spellings = spellings();
    let missing = |names: &mut dyn Iterator<Item = &str>| {
        names
            .filter(|name| !spellings.contains(*name))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let message = "add a line for it to tests/fixtures/select/conformance.txt";
    let keywords = missing(&mut KEYWORDS.iter().copied());
    assert!(keywords.is_empty(), "keywords {keywords:?}: {message}");

    for class in residue_classes() {
        assert_eq!(residue_class(residue_class_name(class)), Some(class));
    }
    let names = residue_classes()
        .into_iter()
        .map(residue_class_name)
        .collect::<Vec<_>>();
    let classes = missing(&mut names.into_iter());
    assert!(classes.is_empty(), "residue classes {classes:?}: {message}");

    for class in molecule_classes() {
        assert_eq!(molecule_class(molecule_class_name(class)), Some(class));
    }
    let names = molecule_classes()
        .into_iter()
        .map(molecule_class_name)
        .collect::<Vec<_>>();
    let classes = missing(&mut names.into_iter());
    assert!(
        classes.is_empty(),
        "molecule classes {classes:?}: {message}"
    );

    for (spelling, op) in comparisons() {
        let tokens = lex(spelling).unwrap();
        assert_eq!(tokens.len(), 1);
        assert_eq!(tokens[0].kind, TokenKind::Op(op));
    }
    let operators = missing(&mut comparisons().into_iter().map(|(spelling, _)| spelling));
    assert!(operators.is_empty(), "comparisons {operators:?}: {message}");

    for spelling in units() {
        assert!(unit(spelling).is_some(), "{spelling} is a unit");
    }
    let units = missing(&mut units().into_iter());
    assert!(units.is_empty(), "units {units:?}: {message}");
}
