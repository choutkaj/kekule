//! Atom pairs between different proteins: by aligned sequences, and the
//! residue-name guard of label pairs.

use std::sync::Arc;

use kekule::alignment::{
    fit_pruned, AlignmentError, AtomCorrespondence, CorrespondenceSide, LabelScheme,
    PruningOptions, SequenceCorrespondence,
};
use kekule::pdb;
use kekule::sequence::{SequenceOptions, SequenceScoring};
use kekule::structure::Structure;
use kekule::topology::{
    AtomSelection, AtomSiteMetadata, InstanceAtomId, Topology, TopologyAtomIndex, TopologyBuilder,
};
use kekule::units::ANGSTROM;

use crate::support::fixture;

fn read_text(text: &str) -> Structure {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure()
}

fn read_fixture(name: &str) -> Structure {
    read_text(&std::fs::read_to_string(fixture(name)).unwrap())
}

/// PDB records of traces: per chain, one `CA` atom per residue, 3.8 Å apart,
/// numbered from `first`; each chain 10 Å from the last.
fn traces(chains: &[(char, i32, &[&str])]) -> String {
    let mut text = String::new();
    let mut serial = 0;
    for (offset, &(chain, first, residues)) in chains.iter().enumerate() {
        for (index, name) in residues.iter().enumerate() {
            serial += 1;
            let x = 3.8 * index as f64;
            let y = 10.0 * offset as f64;
            let number = first + index as i32;
            text.push_str(&format!(
                "ATOM  {serial:>5}  CA  {name:>3} {chain}{number:>4}    {x:8.3}{y:8.3}   0.000  1.00  0.00           C\n",
            ));
        }
    }
    text.push_str("END\n");
    text
}

fn all(structure: &Structure) -> AtomSelection {
    AtomSelection::all(structure.shared_topology())
}

fn alpha_carbons(structure: &Structure) -> AtomSelection {
    AtomSelection::for_author_atom_names(structure.shared_topology(), ["CA"]).unwrap()
}

fn from_sequence(
    moving: &AtomSelection,
    reference: &AtomSelection,
) -> Result<SequenceCorrespondence, AlignmentError> {
    AtomCorrespondence::from_sequence(moving, reference, &SequenceOptions::default())
}

/// The author number and name of the residue of a paired atom.
fn residue_of(topology: &Topology, atom: TopologyAtomIndex) -> (i64, String) {
    let residue = topology.atom_site_at(atom).unwrap().residue();
    (
        residue.author_seq_id().unwrap().trim().parse().unwrap(),
        residue.name().to_owned(),
    )
}

#[test]
fn chains_numbered_differently_pair_by_sequence() {
    let moving = read_text(&traces(&[(
        'A',
        1,
        &["MET", "LYS", "TRP", "GLU", "HIS", "ALA"],
    )]));
    // Renumbered, a residue deleted, one mutated, and a longer tail.
    let reference = read_text(&traces(&[(
        'B',
        301,
        &["LYS", "TRP", "ASP", "HIS", "ALA", "GLY", "GLY"],
    )]));
    let paired = from_sequence(&all(&moving), &all(&reference)).unwrap();
    let alignment = paired.alignment();
    assert_eq!(alignment.scoring(), SequenceScoring::Blosum62);
    assert_eq!(alignment.pairs(), [(1, 0), (2, 1), (3, 2), (4, 3), (5, 4)]);
    assert_eq!(alignment.identical_count(), 4);
    assert_eq!(
        paired.sequence(CorrespondenceSide::Moving).sequence(),
        "MKWEHA"
    );
    assert_eq!(
        paired.sequence(CorrespondenceSide::Reference).sequence(),
        "KWDHAGG"
    );
    let pairs: Vec<_> = paired
        .correspondence()
        .index_pairs()
        .iter()
        .map(|&(moving_atom, reference_atom)| {
            (
                residue_of(moving.topology(), moving_atom).0,
                residue_of(reference.topology(), reference_atom).0,
            )
        })
        .collect();
    assert_eq!(pairs, [(2, 301), (3, 302), (4, 303), (5, 304), (6, 305)]);
    assert_eq!(paired.unpaired_moving().len(), 1);
    assert_eq!(paired.unpaired_reference().len(), 2);
}

#[test]
fn the_best_scoring_pair_of_chains_is_used() {
    // Chain A is unrelated; chain B is the reference's protein.
    let moving = read_text(&traces(&[
        ('A', 1, &["GLY", "SER", "GLY", "SER", "GLY"]),
        ('B', 1, &["TRP", "CYS", "HIS", "TRP", "TYR"]),
    ]));
    let reference = read_text(&traces(&[('C', 1, &["TRP", "CYS", "HIS", "TRP", "TYR"])]));
    let paired = from_sequence(&all(&moving), &all(&reference)).unwrap();
    let chain = paired.sequence(CorrespondenceSide::Moving).chain();
    assert_eq!(
        moving.topology().chain(chain).unwrap().author_id(),
        Some("B")
    );
    assert_eq!(paired.correspondence().len(), 5);
    // Chain A's atoms are unpaired.
    assert_eq!(paired.unpaired_moving().len(), 5);

    // Restricting the selection to chain A leaves only chain A.
    let chain_a = all(&moving).filter(|atom| {
        atom.chain()
            .is_some_and(|chain| chain.author_id() == Some("A"))
    });
    let paired = from_sequence(&chain_a, &all(&reference)).unwrap();
    let chain = paired.sequence(CorrespondenceSide::Moving).chain();
    assert_eq!(
        moving.topology().chain(chain).unwrap().author_id(),
        Some("A")
    );
}

#[test]
fn chains_spelling_the_same_codes_are_both_scored() {
    // Two mixed chains read NA: in chain A the N is the unknown nucleotide,
    // in chain B asparagine. Against the peptide NA only chain B's N matches.
    let moving = read_text(
        "ATOM      1  P     N A   1       0.000   0.000   0.000  1.00  0.00           P
ATOM      2  CA  ALA A   2       3.800   0.000   0.000  1.00  0.00           C
ATOM      3  CA  ASN B   1       0.000  10.000   0.000  1.00  0.00           C
ATOM      4  P    DA B   2       3.800  10.000   0.000  1.00  0.00           P
END
",
    );
    let reference = read_text(&traces(&[('C', 1, &["ASN", "ALA"])]));
    let chains = kekule::sequence::chain_sequences(moving.topology(), &SequenceOptions::default());
    assert_eq!(chains.len(), 2);
    for chain in &chains {
        assert_eq!(chain.sequence(), "NA");
        assert_eq!(chain.kind(), kekule::sequence::PolymerKind::Mixed);
    }
    let paired = from_sequence(&all(&moving), &all(&reference)).unwrap();
    let chain = paired.sequence(CorrespondenceSide::Moving).chain();
    assert_eq!(
        moving.topology().chain(chain).unwrap().author_id(),
        Some("B")
    );
    assert_eq!(paired.alignment().scoring(), SequenceScoring::MatchMismatch);
    assert_eq!(paired.alignment().score(), 2 + 2);
}

#[test]
fn a_selection_without_a_polymer_chain_is_refused_by_side() {
    let protein = read_text(&traces(&[('A', 1, &["MET", "LYS", "TRP"])]));
    let water = read_text(
        "HETATM    1  O   HOH W   1       0.000   0.000   0.000  1.00  0.00           O\nEND\n",
    );
    let error = from_sequence(&all(&water), &all(&protein)).unwrap_err();
    assert_eq!(
        error,
        AlignmentError::NoPolymerChain {
            side: CorrespondenceSide::Moving
        }
    );
    assert_eq!(
        error.to_string(),
        "The moving selection has no polymer chain."
    );
    let error = from_sequence(&all(&protein), &all(&water)).unwrap_err();
    assert_eq!(
        error,
        AlignmentError::NoPolymerChain {
            side: CorrespondenceSide::Reference
        }
    );
    // An empty selection has no chain either.
    let empty = AtomSelection::empty(protein.shared_topology());
    assert!(matches!(
        from_sequence(&empty, &all(&protein)),
        Err(AlignmentError::NoPolymerChain {
            side: CorrespondenceSide::Moving
        })
    ));
}

/// A topology of lone carbons in chain A, one residue per name, with the
/// residue's atoms named `CA`; residue 2 has `atoms_in_second` of them.
fn carbons(names: &[&str], atoms_in_second: usize) -> Arc<Topology> {
    let carbon = kekule::smiles::to_molecules("C").unwrap().pop().unwrap();
    let mut builder = TopologyBuilder::new();
    let chain = builder.hierarchy_mut().add_chain("A", None).unwrap();
    for (index, name) in names.iter().enumerate() {
        let number = index as i32 + 1;
        let residue = builder
            .hierarchy_mut()
            .add_residue(chain, *name, Some(number), Some(number.to_string()), None)
            .unwrap();
        let atoms = if number == 2 { atoms_in_second } else { 1 };
        for _ in 0..atoms {
            let instance = builder.add_molecule(carbon.clone()).unwrap();
            let atom = InstanceAtomId::new(instance, carbon.atom_ids().next().unwrap());
            builder
                .hierarchy_mut()
                .add_atom_site(
                    residue,
                    atom,
                    AtomSiteMetadata::default().with_auth_atom_id(Some("CA".to_owned())),
                )
                .unwrap();
        }
    }
    Arc::new(builder.build().unwrap())
}

#[test]
fn a_repeated_atom_name_in_a_residue_is_refused_by_name() {
    let moving = carbons(&["MET", "LYS", "TRP"], 2);
    let reference = carbons(&["MET", "LYS", "TRP"], 1);
    let error = from_sequence(
        &AtomSelection::all(Arc::clone(&moving)),
        &AtomSelection::all(Arc::clone(&reference)),
    )
    .unwrap_err();
    let AlignmentError::AmbiguousLabels { side, labels } = &error else {
        panic!("{error:?}");
    };
    assert_eq!(*side, CorrespondenceSide::Moving);
    assert_eq!(labels.len(), 1);
    assert_eq!(labels[0].label().residue_number(), 2);
    assert_eq!(labels[0].label().atom_name(), "CA");
    assert_eq!(labels[0].atoms(), &moving.atom_ids()[1..3]);
    assert!(
        error.to_string().starts_with(
            "A moving label names more than one selected atom: chain \"A\" residue 2 atom \"CA\""
        ),
        "{error}"
    );
    // The reference side is checked too.
    let error = from_sequence(
        &AtomSelection::all(Arc::clone(&reference)),
        &AtomSelection::all(Arc::clone(&moving)),
    )
    .unwrap_err();
    assert!(matches!(
        error,
        AlignmentError::AmbiguousLabels {
            side: CorrespondenceSide::Reference,
            ..
        }
    ));
    // Selecting one of the two resolves it.
    let narrowed =
        AtomSelection::from_indices(Arc::clone(&moving), [0, 1, 3].map(TopologyAtomIndex::new))
            .unwrap();
    let paired = from_sequence(&narrowed, &AtomSelection::all(reference)).unwrap();
    assert_eq!(paired.correspondence().len(), 3);
}

#[test]
fn label_pairs_count_residues_whose_names_differ() {
    let moving = read_text(&traces(&[('A', 1, &["MET", "LYS", "TRP", "GLU"])]));
    let same = read_text(&traces(&[('A', 1, &["MET", "LYS", "TRP", "GLU"])]));
    let other = read_text(&traces(&[('A', 1, &["MET", "ARG", "TRP", "ASP", "GLY"])]));
    let paired =
        AtomCorrespondence::from_labels(&all(&moving), &all(&same), LabelScheme::Author).unwrap();
    assert_eq!(paired.paired_residue_count(), 4);
    assert_eq!(paired.mismatched_residue_count(), 0);
    let paired =
        AtomCorrespondence::from_labels(&all(&moving), &all(&other), LabelScheme::Author).unwrap();
    assert_eq!(paired.paired_residue_count(), 4);
    assert_eq!(paired.mismatched_residue_count(), 2);
}

/// Abl (1IEP, numbered 225-498) onto Src (2OIQ, numbered 256-533), both with
/// imatinib. Labels pair residues that share numbers but not names; sequence
/// pairing pairs the kinase motifs.
#[test]
fn abl_superposes_onto_src_by_sequence() {
    let abl = read_fixture("pdb/1IEP-A.pdb");
    let src = read_fixture("pdb/2OIQ-A.pdb");
    let (abl_atoms, src_atoms) = (alpha_carbons(&abl), alpha_carbons(&src));

    let by_labels =
        AtomCorrespondence::from_labels(&abl_atoms, &src_atoms, LabelScheme::Author).unwrap();
    let paired_residues = by_labels.paired_residue_count();
    let mismatched = by_labels.mismatched_residue_count();
    eprintln!("labels: {mismatched} of {paired_residues} paired residues differ in name");
    assert!(paired_residues > 200);
    assert!(mismatched * 2 > paired_residues);

    let paired = from_sequence(&abl_atoms, &src_atoms).unwrap();
    let alignment = paired.alignment();
    let pairs = alignment.pairs().len();
    let identity = alignment.identity();
    eprintln!("sequence: {pairs} paired residues, identity {identity:.3}");
    assert_eq!(alignment.scoring(), SequenceScoring::Blosum62);
    assert!((0.40..0.60).contains(&identity), "identity {identity}");
    assert!(pairs > 240, "{pairs} pairs");

    // The catalytic lysine, the αC glutamate, the gatekeeper, and DFG.
    let partner = |number: i64| {
        paired
            .correspondence()
            .index_pairs()
            .iter()
            .find(|&&(atom, _)| residue_of(abl.topology(), atom).0 == number)
            .map(|&(_, atom)| residue_of(src.topology(), atom))
            .unwrap()
    };
    assert_eq!(partner(271), (295, "LYS".to_owned()));
    assert_eq!(partner(286), (310, "GLU".to_owned()));
    assert_eq!(partner(315), (338, "THR".to_owned()));
    assert_eq!(partner(381), (404, "ASP".to_owned()));
    assert_eq!(partner(382), (405, "PHE".to_owned()));
    assert_eq!(partner(383), (406, "GLY".to_owned()));

    let pruned = fit_pruned(
        abl.as_structure_view(),
        src.as_structure_view(),
        &paired,
        PruningOptions::default(),
    )
    .unwrap();
    let kept = pruned.kept_pairs().len();
    let total = pruned.pair_count();
    let rmsd = pruned.alignment().rmsd().value_in(ANGSTROM).unwrap();
    let all_rmsd = pruned.all_pairs_rmsd().value_in(ANGSTROM).unwrap();
    eprintln!(
        "pruned: kept {kept} of {total} Cα pairs, RMSD {rmsd:.3} Å (all pairs {all_rmsd:.3} Å)"
    );
    assert_eq!(total, paired.correspondence().len());
    assert!(rmsd <= 1.5, "RMSD {rmsd}");
    assert!(kept * 10 >= total * 7, "kept {kept} of {total}");
    assert!(all_rmsd > rmsd);

    // Every atom pairs by name, and the backbone of every paired residue
    // pairs.
    let atoms = from_sequence(&all(&abl), &all(&src)).unwrap();
    assert_eq!(atoms.alignment(), alignment);
    for &(abl_atom, src_atom) in atoms.correspondence().index_pairs() {
        let name = |topology: &Topology, atom| {
            topology
                .atom_site_at(atom)
                .unwrap()
                .metadata()
                .auth_atom_id()
                .unwrap()
                .to_owned()
        };
        assert_eq!(
            name(abl.topology(), abl_atom),
            name(src.topology(), src_atom)
        );
    }
    assert!(atoms.correspondence().len() > 4 * pairs);
}
