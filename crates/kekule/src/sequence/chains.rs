//! The sequences of polymer chains.

use std::collections::HashMap;

use super::codes::{
    is_trace, linking_kind, molecules, residue_component, residue_unknown, unknown_code,
    CodeSources, ResidueCode,
};
use super::SequenceOptions;
use crate::ccd::{ComponentLinking, TemplateSources};
use crate::topology::polymer::PolymerKind;
use crate::topology::{ChainIndex, InstanceView, MoleculeInstanceId, ResidueIndex, Topology};

/// The residues of one chain that have codes, in chain order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChainSequence {
    chain: ChainIndex,
    kind: Option<PolymerKind>,
    monomers: Vec<ChainMonomer>,
    sequence: String,
}

impl ChainSequence {
    /// The chain.
    pub const fn chain(&self) -> ChainIndex {
        self.chain
    }

    /// Whether the chain is a peptide or a nucleic acid; `None` when it holds
    /// monomers of both kinds.
    pub const fn kind(&self) -> Option<PolymerKind> {
        self.kind
    }

    /// The residues that have codes, in chain order.
    pub fn monomers(&self) -> &[ChainMonomer] {
        &self.monomers
    }

    /// The monomers' codes joined, such as `MKV…`.
    pub fn sequence(&self) -> &str {
        &self.sequence
    }
}

/// One residue of a [`ChainSequence`] and its code.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChainMonomer {
    residue: ResidueIndex,
    code: ResidueCode,
    kind: PolymerKind,
}

impl ChainMonomer {
    /// The residue.
    pub const fn residue(&self) -> ResidueIndex {
        self.residue
    }

    /// Its code.
    pub const fn code(&self) -> &ResidueCode {
        &self.code
    }

    /// Whether its code is the unknown of its kind: `X` for a peptide, `N`
    /// for a nucleotide.
    pub(super) fn is_unknown(&self) -> bool {
        self.code.as_str() == unknown_code(self.kind)
    }
}

/// The sequence of every chain with at least one monomer, in hierarchy order.
/// Water, ions, ligands and free monomers a chain holds are left out
/// ([`residue_code`](super::residue_code)).
pub fn chain_sequences(topology: &Topology, options: &SequenceOptions) -> Vec<ChainSequence> {
    let sources = CodeSources::new(
        None,
        TemplateSources::of_caller(options.components().map(AsRef::as_ref)),
    );
    let mut known =
        HashMap::<(&str, Option<&'static str>), Option<(ResidueCode, PolymerKind)>>::new();
    // The code, kind, and molecules of each residue whose component is a
    // monomer's, and how many such residues each molecule holds.
    let mut candidates = Vec::with_capacity(topology.residues().len());
    let mut per_molecule = HashMap::<MoleculeInstanceId, usize>::new();
    for residue in topology.residues() {
        let unknown = residue_unknown(residue);
        let residue_kind = residue.polymer_kind();
        let component = residue_component(residue);
        let code = known
            .entry((component, unknown))
            .or_insert_with(|| {
                let code = sources.code(component, unknown)?;
                let kind = monomer_kind(sources.linking(component), residue_kind)?;
                Some((code, kind))
            })
            .clone();
        candidates.push(code.map(|(code, kind)| {
            let molecules = molecules(residue)
                .into_iter()
                .map(InstanceView::id)
                .collect::<Vec<_>>();
            for &molecule in &molecules {
                *per_molecule.entry(molecule).or_default() += 1;
            }
            (code, kind, molecules)
        }));
    }
    let mut sequences = Vec::new();
    for chain in topology.chains() {
        let mut monomers = Vec::new();
        let mut sequence = String::new();
        for residue in chain.residues() {
            let Some((code, kind, molecules)) = &candidates[residue.id().index()] else {
                continue;
            };
            let in_polymer = residue.label_seq_id().is_some()
                || is_trace(residue)
                || molecules.iter().any(|molecule| per_molecule[molecule] > 1);
            if in_polymer {
                sequence.push_str(code.as_str());
                monomers.push(ChainMonomer {
                    residue: residue.id(),
                    code: code.clone(),
                    kind: *kind,
                });
            }
        }
        if let Some(first) = monomers.first() {
            let kind = monomers
                .iter()
                .all(|monomer| monomer.kind == first.kind)
                .then_some(first.kind);
            sequences.push(ChainSequence {
                chain: chain.id(),
                kind,
                monomers,
                sequence,
            });
        }
    }
    sequences
}

/// The kind of a monomer: its component's polymer linkage, else its
/// residue's polymer kind.
fn monomer_kind(
    linking: Option<ComponentLinking>,
    residue: Option<PolymerKind>,
) -> Option<PolymerKind> {
    linking.and_then(linking_kind).or(residue)
}
