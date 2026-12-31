//! Pairwise alignment of two chain sequences: Gotoh's affine-gap dynamic
//! programming with free end gaps, scored by BLOSUM62 or by match and
//! mismatch.

use std::collections::HashMap;

use kekule_io::sequence::ChainSequence;
use kekule_core::topology::polymer::PolymerKind;

/// How [`align`] scores an alignment. [`align`] picks it from the kinds of
/// the two chains.
///
/// A gap of `k` monomers costs `open + k · extend`, as BLAST counts it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SequenceScoring {
    /// BLOSUM62 substitution scores, gap open 11 and extend 1, the BLASTp
    /// defaults. Two peptide chains take it.
    ///
    /// A one-letter code the matrix does not list, such as `U` for
    /// selenocysteine, scores as `X`. A code of several letters, such as `TYG`
    /// for the chromophore `CRO`, scores 4, the matrix's lowest identity,
    /// against the same code, and -4, its lowest substitution, against any
    /// other.
    Blosum62,
    /// Match +2, mismatch -3, gap open 5 and extend 2, the BLASTn defaults.
    /// Two nucleic-acid chains take it, and so does any other pair of chains,
    /// such as a peptide and a nucleic acid or a mixed chain.
    ///
    /// The unknown of a monomer's kind, `X` for a peptide or `N` for a
    /// nucleotide, scores -1 against every code, itself included.
    MatchMismatch,
}

impl SequenceScoring {
    /// The cost of opening a gap and of each monomer it spans.
    const fn gap_costs(self) -> (i32, i32) {
        match self {
            Self::Blosum62 => (11, 1),
            Self::MatchMismatch => (5, 2),
        }
    }
}

/// Two chain sequences lined up monomer by monomer.
///
/// See [`align`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SequenceAlignment {
    scoring: SequenceScoring,
    score: i32,
    columns: Vec<(Option<usize>, Option<usize>)>,
    pairs: Vec<(usize, usize)>,
    identical: usize,
}

impl SequenceAlignment {
    /// The scoring the alignment was made with.
    pub const fn scoring(&self) -> SequenceScoring {
        self.scoring
    }

    /// The alignment's score under its scoring. End gaps cost nothing.
    pub const fn score(&self) -> i32 {
        self.score
    }

    /// Every column in order: the monomer index of the first sequence and of
    /// the second, `None` for a gap. Each monomer of both sequences is in
    /// exactly one column, and no column is a gap on both sides.
    pub fn columns(&self) -> &[(Option<usize>, Option<usize>)] {
        &self.columns
    }

    /// The columns that pair a monomer of the first sequence with one of the
    /// second, in order.
    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }

    /// The pairs whose monomers have the same code, other than the unknown of
    /// their kind (`X` or `N`).
    pub const fn identical_count(&self) -> usize {
        self.identical
    }

    /// Identical pairs per pair, from 0 to 1; 0 when nothing pairs.
    pub fn identity(&self) -> f64 {
        if self.pairs.is_empty() {
            0.0
        } else {
            self.identical as f64 / self.pairs.len() as f64
        }
    }
}

/// Aligns two chain sequences monomer by monomer.
///
/// Two peptide chains are scored with BLOSUM62, any other pair by match and
/// mismatch ([`SequenceScoring`]). The alignment is semi-global: gaps before
/// the first or after the last monomer of either sequence cost nothing, so a
/// domain aligns inside a longer construct. Gaps inside it cost their affine
/// penalty, found by Gotoh's dynamic programming. A code of several letters
/// pairs best with the same code; codes are compared exactly.
///
/// Of equally scoring alignments, the one returned ends with the last
/// monomers of both sequences when one does, else with the latest monomer of
/// the second sequence, then of the first. Read from its end back, each
/// column pairs two monomers when that scores as well, else leaves a monomer
/// of the first sequence unpaired, else one of the second.
///
/// Time is proportional to the product of the lengths, and memory to it
/// in bytes: two chains of 1,500 monomers take a few milliseconds and about
/// 2 MB.
///
/// # Examples
///
/// ```
/// use kekule::pdb;
/// use kekule::sequence::{self, SequenceOptions, SequenceScoring};
///
/// // Two Cα traces numbered differently; the second lacks the first residue.
/// let trace = |residues: &[(&str, i32)]| -> Result<_, Box<dyn std::error::Error>> {
///     let mut text = String::new();
///     for (serial, &(name, number)) in residues.iter().enumerate() {
///         let x = 3.8 * serial as f64;
///         text.push_str(&format!(
///             "ATOM  {:>5}  CA  {name} A{number:>4}    {x:8.3}   0.000   0.000  1.00  0.00           C\n",
///             serial + 1,
///         ));
///     }
///     let structure = pdb::parse_str(&text, Default::default())?
///         .interpret(Default::default())?
///         .into_structure();
///     Ok(sequence::chain_sequences(structure.topology(), &SequenceOptions::default())
///         .remove(0))
/// };
/// let first = trace(&[("MET", 1), ("LYS", 2), ("TRP", 3), ("GLU", 4)])?;
/// let second = trace(&[("LYS", 102), ("TRP", 103), ("ASP", 104)])?;
///
/// let alignment = sequence::align(&first, &second);
/// assert_eq!(alignment.scoring(), SequenceScoring::Blosum62);
/// assert_eq!(alignment.pairs(), [(1, 0), (2, 1), (3, 2)]);
/// assert_eq!(alignment.identical_count(), 2);
/// // K-K 5, W-W 11, E-D 2; the leading M costs nothing.
/// assert_eq!(alignment.score(), 18);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn align(first: &ChainSequence, second: &ChainSequence) -> SequenceAlignment {
    let scoring = if first.kind() == Some(PolymerKind::Peptide)
        && second.kind() == Some(PolymerKind::Peptide)
    {
        SequenceScoring::Blosum62
    } else {
        SequenceScoring::MatchMismatch
    };
    align_tokens(&tokens(first), &tokens(second), scoring)
}

fn tokens(sequence: &ChainSequence) -> Vec<Token<'_>> {
    sequence
        .monomers()
        .iter()
        .map(|monomer| Token {
            code: monomer.code().as_str(),
            unknown: monomer.is_unknown(),
        })
        .collect()
}

/// Whether [`align`] reads the same input from two chains: the same kind and,
/// monomer by monomer, the same code and unknown status. Two such chains
/// score identically against any third.
pub(crate) fn scores_alike(first: &ChainSequence, second: &ChainSequence) -> bool {
    first.kind() == second.kind() && tokens(first) == tokens(second)
}

/// One monomer as an alignment scores it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Token<'a> {
    /// Its code.
    pub(crate) code: &'a str,
    /// Whether the code is the unknown of the monomer's kind.
    pub(crate) unknown: bool,
}

/// BLOSUM62 from NCBI's public-domain matrix file
/// (<https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62>), in half-bit
/// units, rows and columns in [`BLOSUM62_ORDER`]; the stop column is left out.
#[rustfmt::skip]
const BLOSUM62: [[i8; 23]; 23] = [
    [  4,  -1,  -2,  -2,   0,  -1,  -1,   0,  -2,  -1,  -1,  -1,  -1,  -2,  -1,   1,   0,  -3,  -2,   0,  -2,  -1,   0], // A
    [ -1,   5,   0,  -2,  -3,   1,   0,  -2,   0,  -3,  -2,   2,  -1,  -3,  -2,  -1,  -1,  -3,  -2,  -3,  -1,   0,  -1], // R
    [ -2,   0,   6,   1,  -3,   0,   0,   0,   1,  -3,  -3,   0,  -2,  -3,  -2,   1,   0,  -4,  -2,  -3,   3,   0,  -1], // N
    [ -2,  -2,   1,   6,  -3,   0,   2,  -1,  -1,  -3,  -4,  -1,  -3,  -3,  -1,   0,  -1,  -4,  -3,  -3,   4,   1,  -1], // D
    [  0,  -3,  -3,  -3,   9,  -3,  -4,  -3,  -3,  -1,  -1,  -3,  -1,  -2,  -3,  -1,  -1,  -2,  -2,  -1,  -3,  -3,  -2], // C
    [ -1,   1,   0,   0,  -3,   5,   2,  -2,   0,  -3,  -2,   1,   0,  -3,  -1,   0,  -1,  -2,  -1,  -2,   0,   3,  -1], // Q
    [ -1,   0,   0,   2,  -4,   2,   5,  -2,   0,  -3,  -3,   1,  -2,  -3,  -1,   0,  -1,  -3,  -2,  -2,   1,   4,  -1], // E
    [  0,  -2,   0,  -1,  -3,  -2,  -2,   6,  -2,  -4,  -4,  -2,  -3,  -3,  -2,   0,  -2,  -2,  -3,  -3,  -1,  -2,  -1], // G
    [ -2,   0,   1,  -1,  -3,   0,   0,  -2,   8,  -3,  -3,  -1,  -2,  -1,  -2,  -1,  -2,  -2,   2,  -3,   0,   0,  -1], // H
    [ -1,  -3,  -3,  -3,  -1,  -3,  -3,  -4,  -3,   4,   2,  -3,   1,   0,  -3,  -2,  -1,  -3,  -1,   3,  -3,  -3,  -1], // I
    [ -1,  -2,  -3,  -4,  -1,  -2,  -3,  -4,  -3,   2,   4,  -2,   2,   0,  -3,  -2,  -1,  -2,  -1,   1,  -4,  -3,  -1], // L
    [ -1,   2,   0,  -1,  -3,   1,   1,  -2,  -1,  -3,  -2,   5,  -1,  -3,  -1,   0,  -1,  -3,  -2,  -2,   0,   1,  -1], // K
    [ -1,  -1,  -2,  -3,  -1,   0,  -2,  -3,  -2,   1,   2,  -1,   5,   0,  -2,  -1,  -1,  -1,  -1,   1,  -3,  -1,  -1], // M
    [ -2,  -3,  -3,  -3,  -2,  -3,  -3,  -3,  -1,   0,   0,  -3,   0,   6,  -4,  -2,  -2,   1,   3,  -1,  -3,  -3,  -1], // F
    [ -1,  -2,  -2,  -1,  -3,  -1,  -1,  -2,  -2,  -3,  -3,  -1,  -2,  -4,   7,  -1,  -1,  -4,  -3,  -2,  -2,  -1,  -2], // P
    [  1,  -1,   1,   0,  -1,   0,   0,   0,  -1,  -2,  -2,   0,  -1,  -2,  -1,   4,   1,  -3,  -2,  -2,   0,   0,   0], // S
    [  0,  -1,   0,  -1,  -1,  -1,  -1,  -2,  -2,  -1,  -1,  -1,  -1,  -2,  -1,   1,   5,  -2,  -2,   0,  -1,  -1,   0], // T
    [ -3,  -3,  -4,  -4,  -2,  -2,  -3,  -2,  -2,  -3,  -2,  -3,  -1,   1,  -4,  -3,  -2,  11,   2,  -3,  -4,  -3,  -2], // W
    [ -2,  -2,  -2,  -3,  -2,  -1,  -2,  -3,   2,  -1,  -1,  -2,  -1,   3,  -3,  -2,  -2,   2,   7,  -1,  -3,  -2,  -1], // Y
    [  0,  -3,  -3,  -3,  -1,  -2,  -2,  -3,  -3,   3,   1,  -2,   1,  -1,  -2,  -2,   0,  -3,  -1,   4,  -3,  -2,  -1], // V
    [ -2,  -1,   3,   4,  -3,   0,   1,  -1,   0,  -3,  -4,   0,  -3,  -3,  -2,   0,  -1,  -4,  -3,  -3,   4,   1,  -1], // B
    [ -1,   0,   0,   1,  -3,   3,   4,  -2,   0,  -3,  -3,   1,  -1,  -3,  -1,   0,  -1,  -3,  -2,  -2,   1,   4,  -1], // Z
    [  0,  -1,  -1,  -1,  -2,  -1,  -1,  -1,  -1,  -1,  -1,  -1,  -1,  -1,  -2,   0,   0,  -2,  -1,  -1,  -1,  -1,  -1], // X
];

/// The letters of [`BLOSUM62`]'s rows and columns.
const BLOSUM62_ORDER: &[u8; 23] = b"ARNDCQEGHILKMFPSTWYVBZX";

/// [`BLOSUM62`]'s row of `X`.
const BLOSUM62_UNKNOWN: u32 = 22;

/// The score of a code of several letters against the same code, and against
/// any other.
const MULTI_LETTER_MATCH: i32 = 4;
const MULTI_LETTER_MISMATCH: i32 = -4;

/// The match-and-mismatch scores, and the unknown's score against any code.
const MATCH: i32 = 2;
const MISMATCH: i32 = -3;
const UNKNOWN_SCORE: i32 = -1;

/// The symbol of an unknown monomer under [`SequenceScoring::MatchMismatch`].
const UNKNOWN_SYMBOL: u32 = u32::MAX;

/// A score no alignment reaches, far enough from `i32::MIN` that subtracting
/// gap costs cannot overflow.
const UNREACHABLE: i32 = i32::MIN / 4;

/// The states of Gotoh's recursion: the last column pairs two monomers,
/// leaves a monomer of the first sequence unpaired, or one of the second.
const PAIR: u8 = 0;
const FIRST_UNPAIRED: u8 = 1;
const SECOND_UNPAIRED: u8 = 2;

/// The BLOSUM62 index of a one-letter code, or `X`'s for any other.
fn blosum62_index(code: &str) -> u32 {
    match code.as_bytes() {
        [letter] => BLOSUM62_ORDER
            .iter()
            .position(|known| known == letter)
            .map_or(BLOSUM62_UNKNOWN, |index| index as u32),
        _ => BLOSUM62_UNKNOWN,
    }
}

/// Each token as a small integer the scoring compares: a [`BLOSUM62`] index,
/// or an interned code.
fn symbols<'a>(
    tokens: &[Token<'a>],
    scoring: SequenceScoring,
    interned: &mut HashMap<&'a str, u32>,
) -> Vec<u32> {
    let mut intern = |code: &'a str, base: u32| {
        let next = interned.len() as u32;
        base + *interned.entry(code).or_insert(next)
    };
    tokens
        .iter()
        .map(|token| match scoring {
            SequenceScoring::Blosum62 if token.unknown || token.code.len() == 1 => {
                if token.unknown {
                    BLOSUM62_UNKNOWN
                } else {
                    blosum62_index(token.code)
                }
            }
            SequenceScoring::Blosum62 => intern(token.code, BLOSUM62_ORDER.len() as u32),
            SequenceScoring::MatchMismatch if token.unknown => UNKNOWN_SYMBOL,
            SequenceScoring::MatchMismatch => intern(token.code, 0),
        })
        .collect()
}

/// The substitution score of two symbols.
fn substitution(scoring: SequenceScoring, first: u32, second: u32) -> i32 {
    match scoring {
        SequenceScoring::Blosum62 => {
            let size = BLOSUM62_ORDER.len() as u32;
            if first < size && second < size {
                i32::from(BLOSUM62[first as usize][second as usize])
            } else if first == second {
                MULTI_LETTER_MATCH
            } else {
                MULTI_LETTER_MISMATCH
            }
        }
        SequenceScoring::MatchMismatch => {
            if first == UNKNOWN_SYMBOL || second == UNKNOWN_SYMBOL {
                UNKNOWN_SCORE
            } else if first == second {
                MATCH
            } else {
                MISMATCH
            }
        }
    }
}

/// The best of three state scores and its state; ties prefer the earlier
/// state.
fn best_state(pair: i32, first_unpaired: i32, second_unpaired: i32) -> (i32, u8) {
    let mut best = (pair, PAIR);
    if first_unpaired > best.0 {
        best = (first_unpaired, FIRST_UNPAIRED);
    }
    if second_unpaired > best.0 {
        best = (second_unpaired, SECOND_UNPAIRED);
    }
    best
}

/// [`align`] on tokens under a given scoring.
pub(crate) fn align_tokens(
    first: &[Token<'_>],
    second: &[Token<'_>],
    scoring: SequenceScoring,
) -> SequenceAlignment {
    let mut interned = HashMap::new();
    let first_symbols = symbols(first, scoring, &mut interned);
    let second_symbols = symbols(second, scoring, &mut interned);
    let (n, m) = (first.len(), second.len());
    let (open, extend) = scoring.gap_costs();
    let open_extend = open + extend;

    // Rows of the three state matrices, the previous and the current. A cell
    // (i, j) scores the best alignment of the first i and the first j
    // monomers ending in that state. Leading gaps cost nothing: row 0 may
    // leave second-sequence monomers unpaired, column 0 first-sequence ones.
    let mut previous_pair = vec![UNREACHABLE; m + 1];
    let mut previous_first = vec![UNREACHABLE; m + 1];
    let mut previous_second = vec![0; m + 1];
    previous_pair[0] = 0;
    previous_second[0] = UNREACHABLE;
    let mut pair = vec![UNREACHABLE; m + 1];
    let mut first_unpaired = vec![UNREACHABLE; m + 1];
    let mut second_unpaired = vec![UNREACHABLE; m + 1];
    // Each cell's predecessor state for each of its states, two bits apiece.
    let mut trace = vec![0_u8; n * m];
    // The best state of each row's last cell, where trailing gaps of the first
    // sequence start.
    let mut last_column = Vec::with_capacity(n + 1);
    last_column.push(best_state(
        previous_pair[m],
        previous_first[m],
        previous_second[m],
    ));
    for i in 1..=n {
        pair[0] = UNREACHABLE;
        first_unpaired[0] = 0;
        second_unpaired[0] = UNREACHABLE;
        let symbol = first_symbols[i - 1];
        let row = &mut trace[(i - 1) * m..i * m];
        for j in 1..=m {
            let (diagonal, from_pair) = best_state(
                previous_pair[j - 1],
                previous_first[j - 1],
                previous_second[j - 1],
            );
            let (up, from_first) = best_state(
                previous_pair[j] - open_extend,
                previous_first[j] - extend,
                previous_second[j] - open_extend,
            );
            let (left, from_second) = best_state(
                pair[j - 1] - open_extend,
                first_unpaired[j - 1] - open_extend,
                second_unpaired[j - 1] - extend,
            );
            pair[j] = diagonal + substitution(scoring, symbol, second_symbols[j - 1]);
            first_unpaired[j] = up;
            second_unpaired[j] = left;
            row[j - 1] = from_pair | (from_first << 2) | (from_second << 4);
        }
        last_column.push(best_state(pair[m], first_unpaired[m], second_unpaired[m]));
        std::mem::swap(&mut previous_pair, &mut pair);
        std::mem::swap(&mut previous_first, &mut first_unpaired);
        std::mem::swap(&mut previous_second, &mut second_unpaired);
    }

    // The end: the best cell of the last row or column, where trailing gaps
    // start; (n, m) first, then the last row from its end, then the last
    // column from its end.
    let mut end = (UNREACHABLE, n, m, PAIR);
    let last_row = (0..=m).rev().map(|j| {
        let (score, state) = best_state(previous_pair[j], previous_first[j], previous_second[j]);
        (score, n, j, state)
    });
    let column = (0..n)
        .rev()
        .map(|i| (last_column[i].0, i, m, last_column[i].1));
    for candidate in last_row.chain(column) {
        if candidate.0 > end.0 {
            end = candidate;
        }
    }

    let (score, mut i, mut j, mut state) = end;
    let mut columns = Vec::with_capacity(n + m);
    columns.extend((j..m).rev().map(|k| (None, Some(k))));
    columns.extend((i..n).rev().map(|k| (Some(k), None)));
    while i > 0 && j > 0 {
        let predecessors = trace[(i - 1) * m + (j - 1)];
        match state {
            PAIR => {
                columns.push((Some(i - 1), Some(j - 1)));
                state = predecessors & 3;
                i -= 1;
                j -= 1;
            }
            FIRST_UNPAIRED => {
                columns.push((Some(i - 1), None));
                state = (predecessors >> 2) & 3;
                i -= 1;
            }
            _ => {
                columns.push((None, Some(j - 1)));
                state = (predecessors >> 4) & 3;
                j -= 1;
            }
        }
    }
    columns.extend((0..i).rev().map(|k| (Some(k), None)));
    columns.extend((0..j).rev().map(|k| (None, Some(k))));
    columns.reverse();

    let pairs: Vec<(usize, usize)> = columns
        .iter()
        .filter_map(|&(left, right)| Some((left?, right?)))
        .collect();
    let identical = pairs
        .iter()
        .filter(|&&(left, right)| {
            let (left, right) = (first[left], second[right]);
            !left.unknown && !right.unknown && left.code == right.code
        })
        .count();
    SequenceAlignment {
        scoring,
        score,
        columns,
        pairs,
        identical,
    }
}

#[cfg(test)]
mod tests;
