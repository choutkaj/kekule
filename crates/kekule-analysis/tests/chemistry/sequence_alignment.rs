//! Pairwise alignment of chain sequences read from structures.

use kekule_analysis::sequence::SequenceScoring;
use kekule_core::topology::polymer::PolymerKind;
use kekule_io::pdb;
use kekule_io::sequence::{ChainSequence, SequenceOptions};

/// The chain sequences of a trace: one atom per residue, `atom` named, 3.8 Å
/// apart, in chain A numbered from 1.
fn trace(atom: &str, residues: &[&str]) -> ChainSequence {
    let mut text = String::new();
    for (index, name) in residues.iter().enumerate() {
        let x = 3.8 * index as f64;
        text.push_str(&format!(
            "ATOM  {:>5}  {atom:<3} {name:>3} A{:>4}    {x:8.3}   0.000   0.000  1.00  0.00           {}\n",
            index + 1,
            index + 1,
            &atom[..1],
        ));
    }
    text.push_str("END\n");
    let structure = pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    let mut chains =
        kekule_io::sequence::chain_sequences(structure.topology(), &SequenceOptions::default());
    assert_eq!(chains.len(), 1);
    chains.remove(0)
}

fn peptide(residues: &[&str]) -> ChainSequence {
    trace("CA", residues)
}

fn dna(residues: &[&str]) -> ChainSequence {
    trace("P", residues)
}

#[test]
fn chain_kinds_choose_the_scoring() {
    let kinase = peptide(&["MET", "LYS", "TRP", "GLU"]);
    let strand = dna(&["DG", "DA", "DT", "DC"]);
    assert_eq!(kinase.kind(), Some(PolymerKind::Peptide));
    assert_eq!(strand.kind(), Some(PolymerKind::NucleicAcid));
    assert_eq!(strand.sequence(), "GATC");

    assert_eq!(
        kekule_analysis::sequence::align(&kinase, &kinase).scoring(),
        SequenceScoring::Blosum62
    );
    assert_eq!(
        kekule_analysis::sequence::align(&strand, &strand).scoring(),
        SequenceScoring::MatchMismatch
    );
    assert_eq!(
        kekule_analysis::sequence::align(&kinase, &strand).scoring(),
        SequenceScoring::MatchMismatch
    );
}

#[test]
fn nucleic_chains_align_with_a_gap() {
    let first = dna(&["DG", "DA", "DT", "DT", "DA", "DC", "DA", "DG", "DG", "DC"]);
    let second = dna(&["DG", "DA", "DT", "DT", "DA", "DG", "DG", "DC"]);
    let alignment = kekule_analysis::sequence::align(&first, &second);
    // Eight matches and a gap of two: 8 · 2 less 5 + 2 · 2. The gap may
    // leave CA or AC unpaired; the earlier one is taken.
    assert_eq!(alignment.score(), 8 * 2 - 9);
    assert_eq!(
        alignment.pairs(),
        [
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (6, 4),
            (7, 5),
            (8, 6),
            (9, 7)
        ]
    );
    assert_eq!(alignment.identity(), 1.0);
}

#[test]
fn a_chromophore_matches_only_its_own_code() {
    let gfp = peptide(&["SER", "CRO", "VAL"]);
    assert_eq!(gfp.sequence(), "STYGV");
    let alignment = kekule_analysis::sequence::align(&gfp, &gfp);
    assert_eq!(alignment.pairs(), [(0, 0), (1, 1), (2, 2)]);
    assert_eq!(alignment.score(), 4 + 4 + 4);

    let mutant = peptide(&["SER", "GLY", "VAL"]);
    let alignment = kekule_analysis::sequence::align(&gfp, &mutant);
    // S-S 4, TYG against G -4, V-V 4.
    assert_eq!(alignment.score(), 4);
    assert_eq!(alignment.identical_count(), 2);
}

#[test]
fn modified_residues_align_by_their_parents_codes() {
    // Selenomethionine reads M and phosphothreonine T.
    let modified = peptide(&["MSE", "LYS", "TPO", "GLU"]);
    let plain = peptide(&["MET", "LYS", "THR", "GLU"]);
    let alignment = kekule_analysis::sequence::align(&modified, &plain);
    assert_eq!(alignment.identical_count(), 4);
    assert_eq!(alignment.score(), 5 + 5 + 5 + 5);
}
