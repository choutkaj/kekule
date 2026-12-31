//! Source entities: the kind of each entity, and the polymer entities with
//! their sequences and instances.
use std::collections::{HashMap, HashSet};
use std::fmt;

use crate::components::{ComponentLinking, TemplateSources};
use crate::sequence::{CodeSources, ResidueCode};
use kekule_core::topology::{AtomIndex, ChainIndex, ResidueIndex, Topology};

/// The kind of an mmCIF entity, the `_entity.type` of a structural instance.
///
/// Matching of source values is case-insensitive.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum EntityKind {
    /// `polymer`: a polypeptide or polynucleotide chain.
    Polymer,
    /// `branched`: a branched oligosaccharide.
    Branched,
    /// `non-polymer`: a ligand, ion, or other small molecule.
    NonPolymer,
    /// `water`.
    Water,
    /// Any other `_entity.type` value, as written in the source.
    Other(String),
}

impl EntityKind {
    /// Whether the entity is a polymer or branched.
    pub(crate) fn is_macro(&self) -> bool {
        matches!(self, Self::Polymer | Self::Branched)
    }
}

/// Writes the `_entity.type` value, such as `non-polymer`.
impl fmt::Display for EntityKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Polymer => "polymer",
            Self::Branched => "branched",
            Self::NonPolymer => "non-polymer",
            Self::Water => "water",
            Self::Other(value) => value,
        })
    }
}

/// The type of a polymer entity, its `_entity_poly.type`.
///
/// Matching of source values is case-insensitive.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum EntityPolymerType {
    /// `polypeptide(L)`.
    PolypeptideL,
    /// `polypeptide(D)`.
    PolypeptideD,
    /// `polydeoxyribonucleotide`: DNA.
    Polydeoxyribonucleotide,
    /// `polyribonucleotide`: RNA.
    Polyribonucleotide,
    /// `polydeoxyribonucleotide/polyribonucleotide hybrid`.
    NucleotideHybrid,
    /// `peptide nucleic acid`.
    PeptideNucleicAcid,
    /// `cyclic-pseudo-peptide`.
    CyclicPseudoPeptide,
    /// `polysaccharide(D)`.
    PolysaccharideD,
    /// `polysaccharide(L)`.
    PolysaccharideL,
    /// Any other value, such as `other`, as written in the source.
    Other(String),
}

impl EntityPolymerType {
    /// Whether the entity is DNA, RNA, or a hybrid of the two.
    pub const fn is_nucleic_acid(&self) -> bool {
        matches!(
            self,
            Self::Polydeoxyribonucleotide | Self::Polyribonucleotide | Self::NucleotideHybrid
        )
    }
}

/// Whether the file states a part of a polymer entity or Kekule derives it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SequenceSource {
    /// The file states it.
    Stated,
    /// Derived: monomers from the atom sites, a sequence from the monomers'
    /// codes.
    Derived,
}

/// One polymer entity of an mmCIF block or a PDB entry: its monomers, its
/// canonical one-letter sequence, and its instances in the interpreted
/// structure.
///
/// Monomers come from `_entity_poly_seq` or `SEQRES`, which list the whole
/// polymer, residues the structure does not observe included. Without
/// either, an mmCIF entity's are the residues the atom sites place on it,
/// by `label_seq_id`. The canonical sequence is
/// `_entity_poly.pdbx_seq_one_letter_code_can` without its line breaks, or
/// else the monomers' codes joined.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolymerEntity {
    #[doc(hidden)]
    pub id: String,
    #[doc(hidden)]
    pub polymer_type: Option<EntityPolymerType>,
    #[doc(hidden)]
    pub monomers: Vec<EntityMonomer>,
    #[doc(hidden)]
    pub monomers_source: SequenceSource,
    #[doc(hidden)]
    pub sequence: String,
    #[doc(hidden)]
    pub sequence_source: SequenceSource,
    #[doc(hidden)]
    pub instances: Vec<PolymerEntityInstance>,
}

impl PolymerEntity {
    /// The entity identifier, `_entity.id`.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// The polymer type, `None` when the block states none.
    pub const fn polymer_type(&self) -> Option<&EntityPolymerType> {
        self.polymer_type.as_ref()
    }

    /// The monomers in sequence order.
    pub fn monomers(&self) -> &[EntityMonomer] {
        &self.monomers
    }

    /// Whether `_entity_poly_seq` lists the monomers.
    pub const fn monomers_source(&self) -> SequenceSource {
        self.monomers_source
    }

    /// The canonical one-letter sequence, where each modified monomer has its
    /// parent's code, such as `MSKGEELF…`.
    pub fn sequence(&self) -> &str {
        &self.sequence
    }

    /// Whether the block states the canonical sequence.
    pub const fn sequence_source(&self) -> SequenceSource {
        self.sequence_source
    }

    /// The entity's instances (`label_asym_id`), in the block's order.
    pub fn instances(&self) -> &[PolymerEntityInstance] {
        &self.instances
    }
}

/// One monomer of a polymer entity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EntityMonomer {
    #[doc(hidden)]
    pub number: i32,
    #[doc(hidden)]
    pub component_id: String,
    #[doc(hidden)]
    pub alternatives: Vec<String>,
    #[doc(hidden)]
    pub code: ResidueCode,
}

impl EntityMonomer {
    /// Its position in the entity, `_entity_poly_seq.num`, which an atom
    /// site's `label_seq_id` names.
    pub const fn number(&self) -> i32 {
        self.number
    }

    /// The component identifier, such as `MSE`.
    pub fn component_id(&self) -> &str {
        &self.component_id
    }

    /// Further components the block lists at the same position, where the
    /// sample holds either (microheterogeneity).
    pub fn alternatives(&self) -> &[String] {
        &self.alternatives
    }

    /// Its one-letter code. Where the canonical sequence the block states
    /// gives the monomer other letters than its component, the block's
    /// letters apply, with [`CodeOrigin::Sequence`](crate::sequence::CodeOrigin::Sequence).
    pub const fn code(&self) -> &ResidueCode {
        &self.code
    }
}

/// One instance of a polymer entity, a `label_asym_id`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolymerEntityInstance {
    #[doc(hidden)]
    pub asym_id: String,
    #[doc(hidden)]
    pub author_chain_id: Option<String>,
    #[doc(hidden)]
    pub chain: Option<ChainIndex>,
    #[doc(hidden)]
    pub positions: Vec<SequencePosition>,
}

impl PolymerEntityInstance {
    /// The label chain identifier, `label_asym_id`.
    pub fn asym_id(&self) -> &str {
        &self.asym_id
    }

    /// The author chain identifier, from `_pdbx_poly_seq_scheme` or the atom
    /// sites.
    pub fn author_chain_id(&self) -> Option<&str> {
        self.author_chain_id.as_deref()
    }

    /// The structure's chain of this instance; `None` when the structure has no
    /// atoms of it.
    pub const fn chain(&self) -> Option<ChainIndex> {
        self.chain
    }

    /// One position per [entity monomer](PolymerEntity::monomers), in the
    /// same order.
    pub fn positions(&self) -> &[SequencePosition] {
        &self.positions
    }
}

/// One monomer of one entity instance: the structure's residue there and its
/// author numbering.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SequencePosition {
    #[doc(hidden)]
    pub residue: Option<ResidueIndex>,
    #[doc(hidden)]
    pub author_seq_id: Option<String>,
    #[doc(hidden)]
    pub insertion_code: Option<String>,
}

impl SequencePosition {
    /// The structure's residue at this position; `None` where the structure
    /// does not observe the monomer.
    pub const fn residue(&self) -> Option<ResidueIndex> {
        self.residue
    }

    /// The author residue number, from `_pdbx_poly_seq_scheme.pdb_seq_num`
    /// for observed and unobserved monomers alike, or from the observed
    /// residue.
    pub fn author_seq_id(&self) -> Option<&str> {
        self.author_seq_id.as_deref()
    }

    /// The author insertion code, from the same source.
    pub fn insertion_code(&self) -> Option<&str> {
        self.insertion_code.as_deref()
    }
}

/// The polymer `entities` of `source` for `edited`, with `published` naming
/// each source atom's published atom: a chain or residue is the one its first
/// surviving atom is in, and residues that changed their name rename their
/// monomers. A chain none of whose atoms survive is the one `published_chain`
/// names for it. A position that no source residue fills takes a residue the
/// edit added to its instance's chain; see [`place_added_residues`].
pub(super) fn follow_polymer_entities(
    entities: &[PolymerEntity],
    source: &Topology,
    edited: &Topology,
    published: impl Fn(AtomIndex) -> Option<AtomIndex>,
    published_chain: impl Fn(ChainIndex) -> Option<ChainIndex>,
) -> Vec<PolymerEntity> {
    let sources = CodeSources::new(None, TemplateSources::of_caller(None));
    let followed_residue = |id: ResidueIndex| {
        source
            .residue(id)?
            .atoms()
            .iter()
            .find_map(|&atom| edited.residue_of(published(atom)?))
    };
    // The edited residue of each source residue a position names.
    let followed_ids = entities
        .iter()
        .flat_map(|entity| &entity.instances)
        .flat_map(|instance| &instance.positions)
        .filter_map(|position| {
            let id = position.residue?;
            Some((id, followed_residue(id)?.index()))
        })
        .collect::<HashMap<_, _>>();
    // The edited residues that are some position's, which no other takes.
    let mut placed = followed_ids.values().copied().collect::<HashSet<_>>();
    let mut followed = entities.to_vec();
    for entity in &mut followed {
        // The instance, the source name and the edited name of each monomer's
        // modelled residues, in instance order.
        let mut names = vec![Vec::<(usize, &str, &str)>::new(); entity.monomers.len()];
        for (index, instance) in entity.instances.iter_mut().enumerate() {
            let source_chain = instance.chain.take();
            for (position, names) in instance.positions.iter_mut().zip(&mut names) {
                let Some(id) = position.residue.take() else {
                    continue;
                };
                let after = followed_ids.get(&id).and_then(|&id| edited.residue(id));
                let (Some(before), Some(after)) = (source.residue(id), after) else {
                    continue;
                };
                position.residue = Some(after.index());
                instance.chain.get_or_insert(after.chain().index());
                names.push((index, before.name(), after.name()));
            }
            if instance.chain.is_none() {
                instance.chain = source_chain.and_then(|id| {
                    let mut residues = source.chain(id)?.residues();
                    let followed = residues.find_map(|residue| followed_residue(residue.index()));
                    let followed = followed.map(|residue| residue.chain().index());
                    // A chain the edit built anew has none of its atoms left.
                    followed
                        .or_else(|| published_chain(id).filter(|&id| edited.chain(id).is_some()))
                });
            }
        }
        // The names the edit gave each monomer's residues, which an added
        // residue may have as well as one the source's sequence states.
        let given = names
            .iter()
            .map(|names| names.iter().map(|&(.., after)| after).collect())
            .collect::<Vec<Vec<_>>>();
        for (index, instance) in entity.instances.iter_mut().enumerate() {
            let filled =
                place_added_residues(instance, &entity.monomers, &given, edited, &mut placed);
            for (place, name) in filled {
                // An added residue keeps its name in the sequence, as a
                // modelled residue that was not renamed does.
                names[place].push((index, name, name));
                names[place].sort_by_key(|&(instance, ..)| instance);
            }
        }
        let joined = |monomers: &[EntityMonomer]| {
            monomers
                .iter()
                .map(|monomer| monomer.code.as_str())
                .collect::<String>()
        };
        // Letters the monomers do not add up to cannot be told apart.
        let spelled = joined(&entity.monomers) == entity.sequence;
        let mut renamed = false;
        for (monomer, names) in entity.monomers.iter_mut().zip(&names) {
            if names.iter().all(|(_, before, after)| before == after) {
                continue;
            }
            renamed = true;
            let others = std::iter::once(monomer.component_id.as_str())
                .chain(monomer.alternatives.iter().map(String::as_str))
                .filter(|other| names.iter().all(|(_, before, _)| before != other));
            let mut components = Vec::<String>::new();
            for name in names.iter().map(|&(.., after)| after).chain(others) {
                if components.iter().all(|component| component != name) {
                    components.push(name.to_owned());
                }
            }
            let mut components = components.into_iter();
            let name = components.next().expect("a renamed monomer has a name");
            if name != monomer.component_id {
                let unknown = match &entity.polymer_type {
                    Some(kind) if kind.is_nucleic_acid() => "N",
                    None if sources.linking(&name) == Some(ComponentLinking::Nucleotide) => "N",
                    _ => "X",
                };
                monomer.code = sources
                    .code(&name, Some(unknown))
                    .expect("an unknown is supplied");
                monomer.component_id = name;
            }
            monomer.alternatives = components.collect();
        }
        if renamed && spelled {
            let sequence = joined(&entity.monomers);
            if sequence != entity.sequence {
                entity.sequence = sequence;
                entity.sequence_source = SequenceSource::Derived;
            }
        }
    }
    followed
}

/// Gives each position of `instance` that has no residue the residue of the
/// instance's chain in `edited` that an edit added there: the first in chain
/// order that has the label sequence number of the position's monomer, no
/// insertion code or the position's, and a name of that monomer, and that is
/// not among the `placed` residues of other positions. A monomer's names are
/// its component, its alternatives, and those the edit `given` its modelled
/// residues, by monomer. A position without author numbering takes the
/// residue's. Returns the index and the residue's name of each position
/// filled, in order.
fn place_added_residues<'a>(
    instance: &mut PolymerEntityInstance,
    monomers: &[EntityMonomer],
    given: &[Vec<&str>],
    edited: &'a Topology,
    placed: &mut HashSet<ResidueIndex>,
) -> Vec<(usize, &'a str)> {
    let mut filled = Vec::new();
    let chain = instance.chain.and_then(|id| edited.chain(id));
    let chain = chain.filter(|_| {
        let mut positions = instance.positions.iter();
        positions.any(|position| position.residue.is_none())
    });
    let Some(chain) = chain else {
        return filled;
    };
    let mut added = HashMap::<i32, Vec<_>>::new();
    for residue in chain.residues() {
        if let Some(number) = residue.label_seq_id() {
            if !placed.contains(&residue.index()) {
                added.entry(number).or_default().push(residue);
            }
        }
    }
    let positions = instance.positions.iter_mut().zip(monomers).enumerate();
    for (place, (position, monomer)) in positions {
        if position.residue.is_some() {
            continue;
        }
        let candidates = added.get(&monomer.number).map_or(&[][..], Vec::as_slice);
        let residue = candidates.iter().find(|residue| {
            let code = residue.insertion_code();
            let name = residue.name();
            code.is_none_or(|code| position.insertion_code.as_deref() == Some(code))
                && (monomer.component_id == name
                    || monomer.alternatives.iter().any(|other| other == name)
                    || given[place].contains(&name))
        });
        let Some(residue) = residue else {
            continue;
        };
        placed.insert(residue.index());
        position.residue = Some(residue.index());
        if position.author_seq_id.is_none() {
            position.author_seq_id = residue.author_seq_id().map(str::to_owned);
            position.insertion_code = residue.insertion_code().map(str::to_owned);
        }
        filled.push((place, residue.name()));
    }
    filled
}
