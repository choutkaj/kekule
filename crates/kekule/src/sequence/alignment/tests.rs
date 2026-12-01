use std::time::Instant;

use super::*;

/// Tokens of one-letter codes; `unknown` names the letter that is the
/// unknown of the sequence's kind.
fn tokens<'a>(codes: &'a str, unknown: char) -> Vec<Token<'a>> {
    codes
        .char_indices()
        .map(|(index, letter)| Token {
            code: &codes[index..index + letter.len_utf8()],
            unknown: letter == unknown,
        })
        .collect()
}

fn protein(first: &str, second: &str) -> SequenceAlignment {
    align_tokens(
        &tokens(first, 'X'),
        &tokens(second, 'X'),
        SequenceScoring::Blosum62,
    )
}

fn nucleic(first: &str, second: &str) -> SequenceAlignment {
    align_tokens(
        &tokens(first, 'N'),
        &tokens(second, 'N'),
        SequenceScoring::MatchMismatch,
    )
}

/// The columns as text, `-` for a gap: `["A-", "CC"]`.
fn rendered(alignment: &SequenceAlignment, first: &str, second: &str) -> (String, String) {
    let letter = |codes: &str, index: Option<usize>| {
        index.map_or('-', |index| codes.as_bytes()[index] as char)
    };
    alignment
        .columns()
        .iter()
        .map(|&(left, right)| (letter(first, left), letter(second, right)))
        .unzip()
}

fn blosum62(first: u8, second: u8) -> i32 {
    let index = |letter: u8| blosum62_index(std::str::from_utf8(&[letter]).unwrap()) as usize;
    i32::from(BLOSUM62[index(first)][index(second)])
}

#[test]
fn blosum62_matches_ncbi_entries() {
    assert_eq!(blosum62(b'W', b'W'), 11);
    assert_eq!(blosum62(b'C', b'C'), 9);
    assert_eq!(blosum62(b'A', b'A'), 4);
    assert_eq!(blosum62(b'A', b'R'), -1);
    assert_eq!(blosum62(b'D', b'E'), 2);
    assert_eq!(blosum62(b'I', b'V'), 3);
    assert_eq!(blosum62(b'F', b'Y'), 3);
    assert_eq!(blosum62(b'W', b'N'), -4);
    assert_eq!(blosum62(b'E', b'Z'), 4);
    assert_eq!(blosum62(b'X', b'X'), -1);
    assert_eq!(blosum62(b'P', b'X'), -2);
    // Letters the matrix does not list score as X.
    assert_eq!(blosum62(b'U', b'A'), blosum62(b'X', b'A'));
    for (row, scores) in BLOSUM62.iter().enumerate() {
        for (column, &score) in scores.iter().enumerate() {
            assert_eq!(score, BLOSUM62[column][row]);
        }
    }
}

#[test]
fn identical_sequences_pair_every_monomer() {
    let alignment = protein("MKWVTF", "MKWVTF");
    assert_eq!(
        alignment.pairs(),
        [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5)]
    );
    assert_eq!(alignment.columns().len(), 6);
    assert_eq!(alignment.score(), 5 + 5 + 11 + 4 + 5 + 6);
    assert_eq!(alignment.identical_count(), 6);
    assert_eq!(alignment.identity(), 1.0);
}

#[test]
fn an_inner_gap_costs_open_plus_extend_per_monomer() {
    let first = "WWWWCHHHHWWWW";
    let second = "WWWWCWWWW";
    let alignment = protein(first, second);
    assert_eq!(
        rendered(&alignment, first, second),
        ("WWWWCHHHHWWWW".into(), "WWWWC----WWWW".into())
    );
    // Eight W-W pairs and C-C, less a gap of four.
    assert_eq!(alignment.score(), 8 * 11 + 9 - (11 + 4));
    assert_eq!(alignment.pairs().len(), 9);
    assert_eq!(alignment.identity(), 1.0);
}

#[test]
fn end_gaps_cost_nothing_on_either_side() {
    // A domain inside a longer construct, on either side.
    let construct = "GSHMAAWCHKWDEPPG";
    let domain = "WCHKWDE";
    for (first, second) in [(construct, domain), (domain, construct)] {
        let alignment = protein(first, second);
        let (left, right) = rendered(&alignment, first, second);
        let (long, short) = if first == construct {
            (left, right)
        } else {
            (right, left)
        };
        assert_eq!(long, construct);
        assert_eq!(short, "------WCHKWDE---");
        assert_eq!(alignment.score(), 11 + 9 + 8 + 5 + 11 + 6 + 5);
    }

    // Overhangs at opposite ends.
    let alignment = nucleic("ACGTACGT", "TACGTTTT");
    assert_eq!(
        rendered(&alignment, "ACGTACGT", "TACGTTTT"),
        ("ACGTACGT---".into(), "---TACGTTTT".into())
    );
    assert_eq!(alignment.score(), 5 * MATCH);
}

#[test]
fn nucleic_chains_score_matches_and_mismatches() {
    let alignment = nucleic("GATTACA", "GATCACA");
    assert_eq!(alignment.scoring(), SequenceScoring::MatchMismatch);
    assert_eq!(alignment.pairs().len(), 7);
    assert_eq!(alignment.score(), 6 * MATCH + MISMATCH);
    assert_eq!(alignment.identical_count(), 6);

    // N is unknown: it scores -1 against itself and is never identical.
    let alignment = nucleic("GANTACA", "GANTACA");
    assert_eq!(alignment.score(), 6 * MATCH + UNKNOWN_SCORE);
    assert_eq!(alignment.identical_count(), 6);
    assert!((alignment.identity() - 6.0 / 7.0).abs() < 1.0e-15);
}

#[test]
fn multi_letter_codes_match_only_the_same_code() {
    let token = |code: &'static str| Token {
        code,
        unknown: false,
    };
    let first = [token("S"), token("TYG"), token("V")];
    let alignment = align_tokens(
        &first,
        &[token("S"), token("TYG"), token("V")],
        SequenceScoring::Blosum62,
    );
    assert_eq!(alignment.pairs(), [(0, 0), (1, 1), (2, 2)]);
    assert_eq!(alignment.score(), 4 + MULTI_LETTER_MATCH + 4);
    assert_eq!(alignment.identical_count(), 3);

    // TYG against CRO's other code, or against the T it starts with.
    for other in ["GYG", "T"] {
        let alignment = align_tokens(
            &first,
            &[token("S"), token(other), token("V")],
            SequenceScoring::Blosum62,
        );
        assert_eq!(alignment.score(), 4 + MULTI_LETTER_MISMATCH + 4);
        assert_eq!(alignment.identical_count(), 2);
    }
}

#[test]
fn unknown_x_scores_as_blosum62_says() {
    let alignment = protein("WXW", "WXW");
    assert_eq!(alignment.score(), 11 - 1 + 11);
    assert_eq!(alignment.identical_count(), 2);
}

#[test]
fn ties_end_with_both_last_monomers_then_pair_before_a_gap() {
    // AA fits AAA at offset 0 or 1; the alignment ending with both last
    // monomers wins.
    let alignment = nucleic("AAA", "AA");
    assert_eq!(
        alignment.columns(),
        [(Some(0), None), (Some(1), Some(0)), (Some(2), Some(1))]
    );

    // No alignment ends with both last monomers: the one ending latest in
    // the second sequence wins.
    let alignment = nucleic("ACA", "AA");
    assert_eq!(alignment.score(), MATCH);
    assert_eq!(
        alignment.columns(),
        [
            (Some(0), None),
            (Some(1), None),
            (Some(2), Some(0)),
            (None, Some(1))
        ]
    );

    // The gap could leave either G unpaired; read from the end back, the
    // pair comes first, so the gap is the earlier G.
    let (first, second) = ("WWWGGWWW", "WWWGWWW");
    let alignment = protein(first, second);
    assert_eq!(
        rendered(&alignment, first, second),
        ("WWWGGWWW".into(), "WWW-GWWW".into())
    );
    assert_eq!(alignment.score(), 6 * 11 + 6 - 12);
}

#[test]
fn empty_and_dissimilar_sequences_pair_nothing() {
    let alignment = protein("", "MKV");
    assert_eq!(
        alignment.columns(),
        [(None, Some(0)), (None, Some(1)), (None, Some(2))]
    );
    assert_eq!(alignment.score(), 0);
    assert_eq!(alignment.identity(), 0.0);

    let alignment = protein("", "");
    assert!(alignment.columns().is_empty());

    let alignment = protein("WWW", "GGG");
    assert!(alignment.pairs().is_empty());
    assert_eq!(alignment.score(), 0);
    assert_eq!(alignment.columns().len(), 6);
}

#[test]
fn long_chains_align_quickly() {
    // Two 1,500-monomer chains: a shuffled-looking repeat and a copy with a
    // deletion and a substitution every 50 monomers.
    let alphabet = b"ACDEFGHIKLMNPQRSTVWY";
    let first: String = (0..1500_usize)
        .map(|index| alphabet[(index * 7 + index / 20) % alphabet.len()] as char)
        .collect();
    let second: String = first
        .char_indices()
        .filter(|(index, _)| !(700..710).contains(index))
        .map(|(index, letter)| if index % 50 == 0 { 'W' } else { letter })
        .collect();
    let start = Instant::now();
    let alignment = protein(&first, &second);
    let elapsed = start.elapsed();
    assert_eq!(alignment.pairs().len(), 1490);
    assert!(alignment
        .pairs()
        .iter()
        .all(|&(left, right)| left == right + if left >= 710 { 10 } else { 0 }));
    // Debug builds are slower; the bound only rules out pathological costs.
    assert!(elapsed.as_secs_f64() < 5.0, "took {elapsed:?}");
}
