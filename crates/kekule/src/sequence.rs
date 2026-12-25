//! One-letter codes of residues and the sequences of polymer chains.
//!
//! A residue's code comes from its chemical component, the component its
//! hierarchy names (`label_comp_id`, else `auth_comp_id`, else its name):
//!
//! 1. the code a component library states for it
//!    ([`SequenceOptions::components`], then the bundled templates), else the
//!    Chemical Component Dictionary's, which Kekule bundles for every
//!    component that links into a polypeptide or a polynucleotide;
//! 2. without one, the codes of the components it derives from
//!    (`mon_nstd_parent_comp_id`), so a modified residue takes its parent's
//!    code;
//! 3. without either, the explicit unknown: `X` for a peptide-linking
//!    component or an amino acid, `N` for a nucleotide.
//!
//! Only monomers of a polymer have codes. A monomer is a residue whose
//! component links into a polypeptide or a polynucleotide, or an amino-acid or
//! nucleotide residue, that is part of a polymer:
//!
//! - its molecule holds another such residue, as when a peptide or
//!   phosphodiester bond links it to its neighbour;
//! - or the file numbers it in a polymer sequence (`label_seq_id`), as mmCIF
//!   does for a residue that chain breaks leave alone and for a one-residue
//!   polymer;
//! - or its atoms have no bonds at all, as in a Cα or phosphorus trace.
//!
//! Other residues have no code: water, ions, ligands, and free monomers such
//! as a lone `GDP` or an amino acid bound as a ligand, although the dictionary
//! states codes for their components. A PDB file numbers no residue in a
//! sequence, so a residue it leaves unbonded to its neighbours, such as a
//! terminal residue beyond bonding distance, has no code. Most codes are one
//! letter; a few components that stand for several monomers, such as the
//! chromophore of green fluorescent protein (`CRO`, `TYG`), have several.
//!
//! A code also names the components a modified monomer derives from, its
//! parents, such as `MET` for selenomethionine (`MSE`), so that a sequence
//! view can mark it ([`ResidueCode::parents`], [`ResidueCode::is_modified`]).
//!
//! A chain's sequence lists its monomers in chain order and joins their
//! codes. It is the sequence of the residues the topology holds;
//! the sequence a file states for a polymer entity, with the residues it does
//! not observe, comes with the mmCIF interpretation
//! ([`StructureProvenance::polymer_entities`](crate::macromolecular::StructureProvenance::polymer_entities)).
//!
//! [`align`] lines two chain sequences up monomer by monomer
//! ([`SequenceAlignment`]), scored by the chains' [`PolymerKind`].
//!
//! ```
//! use kekule::sequence::{self, CodeOrigin, SequenceOptions};
//!
//! let options = SequenceOptions::default();
//! let threonine = sequence::component_code("TPO", &options).expect("phosphothreonine");
//! assert_eq!(threonine.as_str(), "T");
//! assert_eq!(threonine.origin(), CodeOrigin::Component);
//! assert!(threonine.is_modified());
//! assert_eq!(threonine.parents().collect::<Vec<_>>(), ["THR"]);
//! assert!(sequence::component_code("HOH", &options).is_none());
//! ```

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::sync::Arc;

mod alignment;

pub(crate) use alignment::scores_alike;
pub use alignment::{align, SequenceAlignment, SequenceScoring};

use crate::ccd::{dictionary_code, ComponentLibrary, ComponentLinking, TemplateSources};
use crate::topology::{
    ChainId, InstanceView, MoleculeInstanceId, ResidueClass, ResidueId, ResidueView, Topology,
};

/// Where a residue's one-letter code comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum CodeOrigin {
    /// The code its component states.
    Component,
    /// The codes of the components it derives from, its parents.
    Parent,
    /// The canonical sequence of its polymer entity, as the file states it.
    /// Only monomers of an interpreted entity have it.
    Sequence,
    /// No code is known: `X` for a peptide, `N` for a nucleic acid.
    Unknown,
}

/// The one-letter code of a residue or monomer, usually one letter, and the
/// components it derives from.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct ResidueCode {
    pub(crate) code: Box<str>,
    pub(crate) origin: CodeOrigin,
    pub(crate) parents: Box<[Box<str>]>,
}

impl ResidueCode {
    /// A code without parents.
    pub(crate) fn new(code: impl Into<Box<str>>, origin: CodeOrigin) -> Self {
        Self {
            code: code.into(),
            origin,
            parents: Box::default(),
        }
    }

    /// The same component with `code` from `origin`.
    #[must_use]
    pub(crate) fn restated(&self, code: impl Into<Box<str>>, origin: CodeOrigin) -> Self {
        Self {
            code: code.into(),
            origin,
            parents: self.parents.clone(),
        }
    }

    /// The code, such as `A`, or `TYG` for a chromophore standing for three
    /// monomers.
    pub fn as_str(&self) -> &str {
        &self.code
    }

    /// Where the code comes from.
    pub const fn origin(&self) -> CodeOrigin {
        self.origin
    }

    /// Whether the code is the explicit unknown, `X` or `N`.
    pub fn is_unknown(&self) -> bool {
        self.origin == CodeOrigin::Unknown
    }

    /// The components the residue's component derives from
    /// (`mon_nstd_parent_comp_id`), such as `MET` for selenomethionine (`MSE`)
    /// or `THR`, `TYR` and `GLY` for the chromophore `CRO`. Empty for a
    /// standard component.
    pub fn parents(&self) -> impl ExactSizeIterator<Item = &str> + '_ {
        self.parents.iter().map(AsRef::as_ref)
    }

    /// Whether the residue's component derives from others, as a modified
    /// monomer such as `MSE` or `TPO` does.
    pub fn is_modified(&self) -> bool {
        !self.parents.is_empty()
    }
}

impl fmt::Display for ResidueCode {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.code)
    }
}

/// The component library that supplies codes.
#[derive(Debug, Clone, Default)]
pub struct SequenceOptions {
    components: Option<Arc<ComponentLibrary>>,
}

impl SequenceOptions {
    /// The caller's component library, consulted before the bundled templates
    /// and the dictionary's codes; `None` by default.
    pub fn components(&self) -> Option<&Arc<ComponentLibrary>> {
        self.components.as_ref()
    }

    /// Sets the caller's component library, such as
    /// [`ComponentLibrary::amber`] for structures with AMBER residue names.
    #[must_use]
    pub fn with_components(mut self, components: Option<Arc<ComponentLibrary>>) -> Self {
        self.components = components;
        self
    }
}

/// The code of the component `id` when it links into a polypeptide or a
/// polynucleotide: its own, else its parents', else the unknown. `None` for
/// any other component, or one no library knows. A residue of the component
/// has the code only as a monomer of a polymer ([`residue_code`]).
pub fn component_code(id: &str, options: &SequenceOptions) -> Option<ResidueCode> {
    CodeSources::new(
        None,
        TemplateSources::of_caller(options.components.as_deref()),
    )
    .code(id, None)
}

/// The code of a monomer of a polymer, from its component; an amino acid or
/// nucleotide whose component has no code takes the unknown, `X` or `N`.
/// `None` for other residues, such as ligands and free monomers.
pub fn residue_code(residue: ResidueView<'_>, options: &SequenceOptions) -> Option<ResidueCode> {
    let sources = CodeSources::new(
        None,
        TemplateSources::of_caller(options.components.as_deref()),
    );
    let code = candidate_code(&sources, residue)?;
    let in_polymer = residue.label_seq_id().is_some()
        || is_trace(residue)
        || molecules(residue).into_iter().any(|molecule| {
            molecule.residues().any(|other| {
                other.id() != residue.id() && candidate_code(&sources, other).is_some()
            })
        });
    in_polymer.then_some(code)
}

/// The kind of polymer a chain sequence is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PolymerKind {
    /// A polypeptide: every monomer links into peptides, or is an amino acid.
    Peptide,
    /// A polynucleotide: every monomer links into DNA or RNA, or is a
    /// nucleotide.
    NucleicAcid,
    /// A chain that holds monomers of both kinds.
    Mixed,
}

/// The residues of one chain that have codes, in chain order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChainSequence {
    chain: ChainId,
    kind: PolymerKind,
    monomers: Vec<ChainMonomer>,
    sequence: String,
}

impl ChainSequence {
    /// The chain.
    pub const fn chain(&self) -> ChainId {
        self.chain
    }

    /// Whether the chain is a peptide, a nucleic acid, or mixed.
    pub const fn kind(&self) -> PolymerKind {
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
    residue: ResidueId,
    code: ResidueCode,
    /// [`PolymerKind::Peptide`] or [`PolymerKind::NucleicAcid`].
    kind: PolymerKind,
}

impl ChainMonomer {
    /// The residue.
    pub const fn residue(&self) -> ResidueId {
        self.residue
    }

    /// Its code.
    pub const fn code(&self) -> &ResidueCode {
        &self.code
    }

    /// Whether its code is the unknown of its kind: `X` for a peptide, `N`
    /// for a nucleotide.
    fn is_unknown(&self) -> bool {
        self.code.as_str()
            == match self.kind {
                PolymerKind::NucleicAcid => "N",
                _ => "X",
            }
    }
}

/// The sequence of every chain with at least one monomer, in hierarchy order.
/// Water, ions, ligands and free monomers a chain holds are left out
/// ([`residue_code`]).
pub fn chain_sequences(topology: &Topology, options: &SequenceOptions) -> Vec<ChainSequence> {
    let sources = CodeSources::new(
        None,
        TemplateSources::of_caller(options.components.as_deref()),
    );
    let mut known =
        HashMap::<(&str, Option<&'static str>), Option<(ResidueCode, PolymerKind)>>::new();
    // The code, kind, and molecules of each residue whose component is a
    // monomer's, and how many such residues each molecule holds.
    let mut candidates = Vec::with_capacity(topology.residues().len());
    let mut per_molecule = HashMap::<MoleculeInstanceId, usize>::new();
    for residue in topology.residues() {
        let unknown = unknown_of_class(residue.class());
        let component = residue_component(residue);
        let code = known
            .entry((component, unknown))
            .or_insert_with(|| {
                let code = sources.code(component, unknown)?;
                let kind = monomer_kind(sources.linking(component), unknown)?;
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
            let kind = if monomers.iter().all(|monomer| monomer.kind == first.kind) {
                first.kind
            } else {
                PolymerKind::Mixed
            };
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

/// The code of a residue whose component is a monomer's, whether or not it is
/// part of a polymer.
fn candidate_code(sources: &CodeSources<'_>, residue: ResidueView<'_>) -> Option<ResidueCode> {
    sources.code(
        residue_component(residue),
        unknown_of_class(residue.class()),
    )
}

/// The molecules a residue's atoms belong to, usually one.
fn molecules(residue: ResidueView<'_>) -> Vec<InstanceView<'_>> {
    let mut molecules = Vec::<InstanceView<'_>>::new();
    for site in residue.atom_sites() {
        let molecule = site.atom().instance();
        if !molecules.iter().any(|known| known.id() == molecule.id()) {
            molecules.push(molecule);
        }
    }
    molecules
}

/// Whether no atom of a residue has a bond, as in a Cα trace, so that bonds
/// cannot show its linkage.
fn is_trace(residue: ResidueView<'_>) -> bool {
    residue
        .atom_sites()
        .all(|site| site.atom().bonds().next().is_none())
}

fn residue_component<'a>(residue: ResidueView<'a>) -> &'a str {
    residue
        .label_comp_id()
        .or(residue.author_comp_id())
        .unwrap_or_else(|| residue.name())
}

/// The kind of a monomer: its component's polymer linkage, else the kind
/// whose unknown its residue class supplies.
fn monomer_kind(
    linking: Option<ComponentLinking>,
    unknown: Option<&'static str>,
) -> Option<PolymerKind> {
    match (linking, unknown) {
        (Some(ComponentLinking::Peptide), _) => Some(PolymerKind::Peptide),
        (Some(ComponentLinking::Nucleotide), _) => Some(PolymerKind::NucleicAcid),
        (_, Some("X")) => Some(PolymerKind::Peptide),
        (_, Some("N")) => Some(PolymerKind::NucleicAcid),
        _ => None,
    }
}

const fn unknown_of_class(class: ResidueClass) -> Option<&'static str> {
    match class {
        ResidueClass::AminoAcid => Some("X"),
        ResidueClass::DnaNucleotide | ResidueClass::RnaNucleotide => Some("N"),
        _ => None,
    }
}

/// The unknown code of a component that links into a polymer.
pub(crate) const fn unknown_of_linking(linking: ComponentLinking) -> Option<&'static str> {
    match linking {
        ComponentLinking::Peptide => Some("X"),
        ComponentLinking::Nucleotide => Some("N"),
        _ => None,
    }
}

/// A component as a source file's own `_chem_comp` category states it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct StatedComponent {
    /// The linkage of its `type`, when stated.
    pub(crate) linking: Option<ComponentLinking>,
    pub(crate) code: Option<String>,
    pub(crate) parents: Vec<String>,
}

/// What one source states about a component.
#[derive(Default)]
struct Facts<'a> {
    code: Option<&'a str>,
    parents: Vec<&'a str>,
    linking: Option<ComponentLinking>,
}

/// The sources of codes in precedence order: a file's own components, the
/// caller's library, the bundled templates, those of the caller's component
/// dictionary, and the dictionary's codes.
pub(crate) struct CodeSources<'a> {
    stated: Option<&'a BTreeMap<String, StatedComponent>>,
    templates: TemplateSources<'a>,
}

/// How many generations of parents a code is looked up through.
const PARENT_DEPTH: usize = 4;

impl<'a> CodeSources<'a> {
    /// `stated` is keyed by upper-case component identifier.
    pub(crate) const fn new(
        stated: Option<&'a BTreeMap<String, StatedComponent>>,
        templates: TemplateSources<'a>,
    ) -> Self {
        Self { stated, templates }
    }

    /// The code of component `id`, or `unknown` when it has none and its
    /// linkage does not say which unknown applies. Only a monomer has a code:
    /// a component that links into a polypeptide or a polynucleotide, or one
    /// whose context supplies an unknown, such as an amino-acid residue or a
    /// monomer of a polymer entity. Ligands such as `GTP`, whose dictionary
    /// entries state codes, have none.
    pub(crate) fn code(&self, id: &str, unknown: Option<&'static str>) -> Option<ResidueCode> {
        let facts = self.facts(id);
        let linked = facts.linking.and_then(unknown_of_linking);
        if linked.is_none() && unknown.is_none() {
            return None;
        }
        let (code, origin) = if let Some(code) = facts.code {
            (code.into(), CodeOrigin::Component)
        } else if let Some(code) = self.parent_code(&facts.parents, PARENT_DEPTH) {
            (code.into(), CodeOrigin::Parent)
        } else {
            (linked.or(unknown)?.into(), CodeOrigin::Unknown)
        };
        Some(ResidueCode {
            code,
            origin,
            parents: facts.parents.iter().map(|&parent| parent.into()).collect(),
        })
    }

    /// The linkage the first source that knows `id` states.
    pub(crate) fn linking(&self, id: &str) -> Option<ComponentLinking> {
        self.facts(id).linking
    }

    fn parent_code(&self, parents: &[&str], depth: usize) -> Option<String> {
        if parents.is_empty() || depth == 0 {
            return None;
        }
        let mut code = String::new();
        for parent in parents {
            let facts = self.facts(parent);
            match facts.code {
                Some(own) => code.push_str(own),
                None => code.push_str(&self.parent_code(&facts.parents, depth - 1)?),
            }
        }
        Some(code)
    }

    /// Each fact from the first source that states it.
    fn facts(&self, id: &str) -> Facts<'a> {
        let mut facts = Facts::default();
        let mut add = |code: Option<&'a str>, parents: Vec<&'a str>, linking| {
            facts.code = facts.code.or(code);
            if facts.parents.is_empty() {
                facts.parents = parents;
            }
            facts.linking = facts.linking.or(linking);
        };
        let id = id.trim();
        if let Some(stated) = self
            .stated
            .and_then(|stated| stated.get(&id.to_ascii_uppercase()))
        {
            add(
                stated.code.as_deref(),
                stated.parents.iter().map(String::as_str).collect(),
                stated.linking,
            );
        }
        for library in self.templates.libraries() {
            if let Some(component) = library.get(id) {
                add(
                    component.one_letter_code(),
                    component.parent_ids().iter().map(String::as_str).collect(),
                    Some(component.linking()),
                );
            }
        }
        if let Some(entry) = dictionary_code(id) {
            add(entry.code, entry.parents().collect(), Some(entry.linking));
        }
        facts
    }
}

#[cfg(test)]
mod tests;
