//! Atom correspondence of two topologies by aligning their chain sequences.

use std::collections::BTreeMap;

use super::labels::author_label;
use super::{AlignmentError, AmbiguousLabel, AtomCorrespondence, CorrespondenceSide};
use crate::sequence::{self, ChainSequence, SequenceAlignment, SequenceOptions};
use crate::topology::{AtomSelection, Topology, TopologyAtomIndex};

/// An [`AtomCorrespondence`] made by aligning the chain sequences of two
/// selections, with the alignment, the two chains, and the selected atoms of
/// each side it leaves unpaired.
///
/// See [`AtomCorrespondence::from_sequence`].
#[derive(Debug, Clone)]
pub struct SequenceCorrespondence {
    correspondence: AtomCorrespondence,
    alignment: SequenceAlignment,
    moving_sequence: ChainSequence,
    reference_sequence: ChainSequence,
    unpaired_moving: AtomSelection,
    unpaired_reference: AtomSelection,
}

impl SequenceCorrespondence {
    /// The atom pairs, in the moving selection's dense order.
    pub fn correspondence(&self) -> &AtomCorrespondence {
        &self.correspondence
    }

    /// The atom pairs, without the alignment and the unpaired atoms.
    pub fn into_correspondence(self) -> AtomCorrespondence {
        self.correspondence
    }

    /// The alignment of the two chains' sequences, moving first. Its monomer
    /// indices index [`Self::sequence`] of each side, and its identity is the
    /// share of paired residues with the same code.
    pub fn alignment(&self) -> &SequenceAlignment {
        &self.alignment
    }

    /// The sequence of the chain used on one side.
    pub fn sequence(&self, side: CorrespondenceSide) -> &ChainSequence {
        match side {
            CorrespondenceSide::Moving => &self.moving_sequence,
            CorrespondenceSide::Reference => &self.reference_sequence,
        }
    }

    /// The selected atoms of one side left unpaired: those outside the chain
    /// used, in residues the alignment leaves unpaired, without an atom name,
    /// or whose name the paired residue's selected atoms do not have.
    pub fn unpaired(&self, side: CorrespondenceSide) -> &AtomSelection {
        match side {
            CorrespondenceSide::Moving => &self.unpaired_moving,
            CorrespondenceSide::Reference => &self.unpaired_reference,
        }
    }

    /// The selected moving atoms left unpaired.
    pub fn unpaired_moving(&self) -> &AtomSelection {
        &self.unpaired_moving
    }

    /// The selected reference atoms left unpaired.
    pub fn unpaired_reference(&self) -> &AtomSelection {
        &self.unpaired_reference
    }
}

impl From<SequenceCorrespondence> for AtomCorrespondence {
    fn from(paired: SequenceCorrespondence) -> Self {
        paired.correspondence
    }
}

impl AtomCorrespondence {
    /// Pairs the atoms of two selections by aligning the sequences of their
    /// polymer chains, as PyMOL's `align` and ChimeraX's `matchmaker` do.
    ///
    /// Each side's chains are those whose monomers have selected atoms;
    /// `options` supplies the codes ([`sequence::chain_sequences`]). Every
    /// moving chain is aligned with every reference chain
    /// ([`sequence::align`], on whole chains), and the best-scoring pair is
    /// used; of equal scores, the first moving chain, then the first
    /// reference chain, in hierarchy order. Within each pair of residues the
    /// alignment pairs, selected atoms pair by atom name, the author atom
    /// name as [`LabelScheme::Author`](super::LabelScheme::Author) reads it.
    /// Residue numbers, residue names, and elements are not compared, so two
    /// proteins numbered differently pair, and so does a mutated residue's
    /// backbone. Pairs follow the moving selection's dense order.
    ///
    /// Only one pair of chains is used. Every selected atom left out, such as
    /// a ligand, another chain, a residue in a gap, or a side-chain atom the
    /// other residue lacks, stays unpaired
    /// ([`SequenceCorrespondence::unpaired`]). Calculations enforce their own
    /// minimum number of pairs; fit with
    /// [`fit_pruned`](super::super::fit_pruned) to leave out pairs that do not
    /// superpose, as the two programs do.
    ///
    /// # Errors
    ///
    /// - [`AlignmentError::NoPolymerChain`] when no monomer of a side has a
    ///   selected atom, the moving side first.
    /// - [`AlignmentError::AmbiguousLabels`] when an atom name repeats among
    ///   the selected atoms of one residue of a chain used, for example
    ///   alternate locations kept as separate atoms. It names every such
    ///   label of the first side, moving then reference, that has one. Narrow
    ///   the selection to resolve it.
    ///
    /// # Examples
    ///
    /// ```
    /// use kekule::alignment::{AtomCorrespondence, CorrespondenceSide};
    /// use kekule::pdb;
    /// use kekule::sequence::SequenceOptions;
    /// use kekule::topology::AtomSelection;
    ///
    /// // Two Cα traces numbered differently; the reference lacks the first
    /// // residue and has a ligand.
    /// let read = |text: &str| -> Result<_, Box<dyn std::error::Error>> {
    ///     Ok(pdb::parse_str(text, Default::default())?
    ///         .interpret(Default::default())?
    ///         .into_structure())
    /// };
    /// let moving = read("\
    /// ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00  0.00           C
    /// ATOM      2  CA  LYS A   2       3.800   0.000   0.000  1.00  0.00           C
    /// ATOM      3  CA  TRP A   3       7.600   0.000   0.000  1.00  0.00           C
    /// ATOM      4  CA  GLU A   4      11.400   0.000   0.000  1.00  0.00           C
    /// END
    /// ")?;
    /// let reference = read("\
    /// ATOM      1  CA  LYS B 102       3.800   1.000   0.000  1.00  0.00           C
    /// ATOM      2  CA  TRP B 103       7.600   1.000   0.000  1.00  0.00           C
    /// ATOM      3  CA  GLU B 104      11.400   1.000   0.000  1.00  0.00           C
    /// HETATM    4 NA    NA B 201      20.000   0.000   0.000  1.00  0.00          NA
    /// END
    /// ")?;
    ///
    /// let paired = AtomCorrespondence::from_sequence(
    ///     &AtomSelection::all(moving.shared_topology()),
    ///     &AtomSelection::all(reference.shared_topology()),
    ///     &SequenceOptions::default(),
    /// )?;
    /// assert_eq!(paired.correspondence().len(), 3);
    /// assert_eq!(paired.alignment().identity(), 1.0);
    /// assert_eq!(paired.sequence(CorrespondenceSide::Reference).sequence(), "KWE");
    /// assert_eq!(paired.unpaired_moving().len(), 1);
    /// assert_eq!(paired.unpaired_reference().len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_sequence(
        moving: &AtomSelection,
        reference: &AtomSelection,
        options: &SequenceOptions,
    ) -> Result<SequenceCorrespondence, AlignmentError> {
        let mut moving_chains = selected_chains(moving, options, CorrespondenceSide::Moving)?;
        let mut reference_chains =
            selected_chains(reference, options, CorrespondenceSide::Reference)?;
        let mut best: Option<(usize, usize, SequenceAlignment)> = None;
        for (moving_index, moving_chain) in moving_chains.iter().enumerate() {
            // A chain with the codes of an earlier one cannot score better.
            if repeats_earlier(&moving_chains, moving_index) {
                continue;
            }
            for (reference_index, reference_chain) in reference_chains.iter().enumerate() {
                if repeats_earlier(&reference_chains, reference_index) {
                    continue;
                }
                let alignment = sequence::align(moving_chain, reference_chain);
                if best
                    .as_ref()
                    .is_none_or(|(_, _, best)| alignment.score() > best.score())
                {
                    best = Some((moving_index, reference_index, alignment));
                }
            }
        }
        let (moving_index, reference_index, alignment) =
            best.expect("both sides have at least one chain");
        let moving_sequence = moving_chains.swap_remove(moving_index);
        let reference_sequence = reference_chains.swap_remove(reference_index);

        let moving_atoms = residue_atoms(moving, &moving_sequence, CorrespondenceSide::Moving)?;
        let reference_atoms = residue_atoms(
            reference,
            &reference_sequence,
            CorrespondenceSide::Reference,
        )?;
        let mut pairs = Vec::new();
        for &(moving_monomer, reference_monomer) in alignment.pairs() {
            let others = &reference_atoms[reference_monomer];
            for (name, moving_atom) in &moving_atoms[moving_monomer] {
                if let Some((_, reference_atom)) = others.iter().find(|(other, _)| other == name) {
                    pairs.push((*moving_atom, *reference_atom));
                }
            }
        }
        pairs.sort_unstable_by_key(|&(moving_atom, _)| moving_atom);
        let unpaired_moving = unpaired(moving, pairs.iter().map(|&(atom, _)| atom));
        let unpaired_reference = unpaired(reference, pairs.iter().map(|&(_, atom)| atom));
        Ok(SequenceCorrespondence {
            correspondence: AtomCorrespondence {
                moving: moving.shared_topology(),
                reference: reference.shared_topology(),
                pairs,
            },
            alignment,
            moving_sequence,
            reference_sequence,
            unpaired_moving,
            unpaired_reference,
        })
    }
}

/// The sequences of the chains whose monomers have selected atoms, in
/// hierarchy order.
fn selected_chains(
    selection: &AtomSelection,
    options: &SequenceOptions,
    side: CorrespondenceSide,
) -> Result<Vec<ChainSequence>, AlignmentError> {
    let topology = selection.topology();
    let chains: Vec<_> = sequence::chain_sequences(topology, options)
        .into_iter()
        .filter(|chain| {
            chain.monomers().iter().any(|monomer| {
                topology
                    .residue(monomer.residue())
                    .expect("a monomer of the topology")
                    .atom_sites()
                    .any(|site| selection.contains_at(site.atom_index()))
            })
        })
        .collect();
    if chains.is_empty() {
        return Err(AlignmentError::NoPolymerChain { side });
    }
    Ok(chains)
}

/// Whether the chain at `index` has the codes of an earlier chain.
fn repeats_earlier(chains: &[ChainSequence], index: usize) -> bool {
    let chain = &chains[index];
    chains[..index].iter().any(|earlier| {
        earlier.kind() == chain.kind()
            && earlier.monomers().len() == chain.monomers().len()
            && earlier
                .monomers()
                .iter()
                .zip(chain.monomers())
                .all(|(left, right)| left.code().as_str() == right.code().as_str())
    })
}

/// The selected atoms of each monomer of `chain`, with their author atom
/// names, in residue order; atoms without a name are left out.
fn residue_atoms<'a>(
    selection: &'a AtomSelection,
    chain: &ChainSequence,
    side: CorrespondenceSide,
) -> Result<Vec<Vec<(&'a str, TopologyAtomIndex)>>, AlignmentError> {
    let topology: &'a Topology = selection.topology();
    // Repeated names by the dense index of their first atom.
    let mut ambiguous: Vec<(TopologyAtomIndex, AmbiguousLabel)> = Vec::new();
    let mut monomers = Vec::with_capacity(chain.monomers().len());
    for monomer in chain.monomers() {
        let residue = topology
            .residue(monomer.residue())
            .expect("a monomer of the topology");
        let mut atoms: Vec<(&str, TopologyAtomIndex)> = Vec::new();
        // Repeated names by their first atom, with the atoms after it.
        let mut repeated: BTreeMap<TopologyAtomIndex, Vec<TopologyAtomIndex>> = BTreeMap::new();
        for site in residue.atom_sites() {
            let index = site.atom_index();
            if !selection.contains_at(index) {
                continue;
            }
            let metadata = site.metadata();
            let Some(name) = metadata.auth_atom_id().or(metadata.label_atom_id()) else {
                continue;
            };
            match atoms.iter().find(|(known, _)| *known == name) {
                Some(&(_, first)) => repeated.entry(first).or_default().push(index),
                None => atoms.push((name, index)),
            }
        }
        for (first, others) in repeated {
            let atom_id = |index| topology.atom_id(index).expect("a selected atom");
            ambiguous.push((
                first,
                AmbiguousLabel {
                    label: author_label(topology, first),
                    atoms: std::iter::once(first).chain(others).map(atom_id).collect(),
                },
            ));
        }
        monomers.push(atoms);
    }
    if !ambiguous.is_empty() {
        ambiguous.sort_by_key(|&(first, _)| first);
        return Err(AlignmentError::AmbiguousLabels {
            side,
            labels: ambiguous.into_iter().map(|(_, label)| label).collect(),
        });
    }
    Ok(monomers)
}

/// The selected atoms that no pair names.
fn unpaired(
    selection: &AtomSelection,
    paired: impl Iterator<Item = TopologyAtomIndex>,
) -> AtomSelection {
    let indices = selection.indices();
    let mut is_paired = vec![false; indices.len()];
    for atom in paired {
        let position = indices
            .binary_search(&atom)
            .expect("a paired atom is selected");
        is_paired[position] = true;
    }
    let left = indices
        .iter()
        .zip(&is_paired)
        .filter(|(_, &paired)| !paired)
        .map(|(&index, _)| index)
        .collect();
    AtomSelection::from_sorted_indices(selection.shared_topology(), left)
        .expect("a subsequence of a selection's sorted indices")
}
