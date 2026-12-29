//! One-letter codes of residues and the sources that state them.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use crate::ccd::{dictionary_code, ComponentLibrary, ComponentLinking, TemplateSources};
use crate::molecule::BondOrder;
use crate::topology::polymer::PolymerKind;
use crate::topology::{AtomIndex, ResidueView, Topology};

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
        || other_residues(residue)
            .into_iter()
            .any(|other| candidate_code(&sources, other).is_some());
    in_polymer.then_some(code)
}

/// The code of a residue whose component is a monomer's, whether or not it is
/// part of a polymer.
pub(super) fn candidate_code(
    sources: &CodeSources<'_>,
    residue: ResidueView<'_>,
) -> Option<ResidueCode> {
    sources.code(residue_component(residue), residue_unknown(residue))
}

/// The other residues a residue's atoms reach through bonds other than
/// dative ones, in order. A coordinated metal joins residues into one
/// molecule, but no polymer chains through it.
fn other_residues(residue: ResidueView<'_>) -> Vec<ResidueView<'_>> {
    let topology = residue.topology();
    let mut seen = residue.atoms().to_vec();
    let mut pending = seen.clone();
    while let Some(atom) = pending.pop() {
        for neighbour in covalent_neighbours(topology, atom) {
            if !seen.contains(&neighbour) {
                seen.push(neighbour);
                pending.push(neighbour);
            }
        }
    }
    let mut others = seen
        .into_iter()
        .filter_map(|atom| topology.residue_of(atom))
        .filter(|other| other.index() != residue.index())
        .map(|other| other.index())
        .collect::<Vec<_>>();
    others.sort_unstable();
    others.dedup();
    others
        .into_iter()
        .map(|other| topology.residue(other).expect("residues of the topology"))
        .collect()
}

/// The component of each atom, by atom index, in the graph without its
/// dative bonds ([`other_residues`]).
pub(super) fn covalent_components(topology: &Topology) -> Vec<usize> {
    let mut components = vec![usize::MAX; topology.atom_count()];
    let mut count = 0;
    for start in topology.atom_ids() {
        if components[start.index()] != usize::MAX {
            continue;
        }
        components[start.index()] = count;
        let mut pending = vec![start];
        while let Some(atom) = pending.pop() {
            for neighbour in covalent_neighbours(topology, atom) {
                if components[neighbour.index()] == usize::MAX {
                    components[neighbour.index()] = count;
                    pending.push(neighbour);
                }
            }
        }
        count += 1;
    }
    components
}

/// The positions of the components ([`covalent_components`]) a residue's
/// atoms belong to, usually one.
pub(super) fn residue_components(residue: ResidueView<'_>, components: &[usize]) -> Vec<usize> {
    let mut found = Vec::<usize>::new();
    for &atom in residue.atoms() {
        let component = components[atom.index()];
        if !found.contains(&component) {
            found.push(component);
        }
    }
    found
}

fn covalent_neighbours(
    topology: &Topology,
    atom: AtomIndex,
) -> impl Iterator<Item = AtomIndex> + '_ {
    topology
        .incident_bonds(atom)
        .expect("residue atoms are topology atoms")
        .filter(|(_, bond)| bond.order() != BondOrder::Dative)
        .map(move |(_, bond)| bond.other_atom(atom))
}

/// Whether no atom of a residue has a bond, as in a Cα trace, so that bonds
/// cannot show its linkage.
pub(super) fn is_trace(residue: ResidueView<'_>) -> bool {
    let topology = residue.topology();
    residue.atoms().iter().all(|&atom| {
        topology
            .incident_bonds(atom)
            .is_none_or(|mut bonds| bonds.next().is_none())
    })
}

pub(super) fn residue_component<'a>(residue: ResidueView<'a>) -> &'a str {
    residue
        .label_comp_id()
        .or(residue.author_comp_id())
        .unwrap_or_else(|| residue.name())
}

/// The explicit unknown code of a monomer of `kind`: `X` for a peptide, `N`
/// for a nucleic acid.
pub(super) const fn unknown_code(kind: PolymerKind) -> &'static str {
    match kind {
        PolymerKind::Peptide => "X",
        PolymerKind::NucleicAcid => "N",
    }
}

/// The kind of polymer a component of `linking` links into.
pub(super) const fn linking_kind(linking: ComponentLinking) -> Option<PolymerKind> {
    match linking {
        ComponentLinking::Peptide => Some(PolymerKind::Peptide),
        ComponentLinking::Nucleotide => Some(PolymerKind::NucleicAcid),
        _ => None,
    }
}

/// The unknown code of a residue of a monomer's kind, `X` or `N`.
pub(super) fn residue_unknown(residue: ResidueView<'_>) -> Option<&'static str> {
    residue.polymer_kind().map(unknown_code)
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
        let linked = facts.linking.and_then(linking_kind).map(unknown_code);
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
