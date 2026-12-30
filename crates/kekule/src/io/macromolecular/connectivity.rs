//! Resolves the bonds a macromolecular source does not state, from ranked
//! evidence: the source's own component bond table or connection records,
//! component templates, polymer and branch linkage, and, for residues nothing
//! else covers, covalent radii.
use crate::cif::{structure_error, MmcifBlock, MmcifCategory};
use crate::diagnostics::{Cancellation, DiagnosticKind, FormatError};
use std::collections::{BTreeMap, BTreeSet};

use crate::algorithms::localize_source_aromatic_bonds;
use crate::algorithms::within_bonding_distance;
use crate::algorithms::{
    implied_charges, incomplete_metal_valence, is_metal_donor, onium_hydrogens, ImpliedCharges,
    MetalBondReading,
};
use crate::bond_orders::{
    assign_sites, hydrogen_declaration, kept_valence, BondOrderError, BondOrderOptions, SiteAtom,
    SiteBond,
};
use crate::ccd::{
    Component, ComponentBond as TemplateBond, ComponentLinking, DictionaryCharges, LoadedTemplates,
    ResidueTemplate,
};
use crate::math::Point3;
use crate::molecule::valence_model::rdkit_valence_violation;
use crate::molecule::{BondOrder, Element, ImplicitHydrogens};
use crate::topology::AtomIndex;
use crate::topology::TopologyEditor;

use crate::io::macromolecular as raw;

use crate::io::residue_bonds::inference::{
    adjacent_residues, atom_evidence, leaves_out_hydrogen, match_template, polymer_sides,
    template_bond, undeclared_link, BondedAtom, DonorBonds, Mismatch, PolymerPlace, PolymerSides,
    TemplateMatch,
};
use crate::io::residue_bonds::{
    gives_order, hydrogen_sites, is_acid_hydroxyl, is_hydrogen, link_sides, overfull_atoms,
    reader_state, standard_link, template_bond_order, true_ends, AtomEvidence, HydrogenSite,
    PolymerLink, Protonation, ReaderState, ResidueEvidence, SourceBondOrder, StandardLink, Stated,
    UNREADABLE_DICTIONARY,
};

/// The atoms of a nucleotide's 5' phosphate; a residue without them all is a
/// 5'-hydroxyl terminus.
const FIVE_PRIME_PHOSPHATE: [&str; 6] = ["P", "OP1", "OP2", "OP3", "O1P", "O2P"];

/// One staged atom with the source fields connectivity resolution reads.
pub(super) struct StagedAtomProvenance<'a> {
    pub(super) atom: AtomIndex,
    pub(super) atom_name: &'a str,
    pub(super) component_id: &'a str,
    pub(super) asym_id: &'a str,
    /// The author chain when `asym_id` is in the label namespace.
    pub(super) author_asym_id: Option<&'a str>,
    pub(super) entity_id: Option<&'a str>,
    pub(super) label_sequence_id: Option<i32>,
    /// The residue's position along its polymer chain; residues adjacent in
    /// position are adjacent in sequence.
    pub(super) polymer_position: Option<i32>,
    pub(super) author_sequence_id: Option<&'a str>,
    pub(super) insertion_code: Option<&'a str>,
    pub(super) occurrence: Option<usize>,
    pub(super) element: Element,
    pub(super) point: Point3,
    pub(super) line: usize,
    pub(super) stated_charge: Option<i8>,
    pub(super) occupancy: Option<f64>,
    pub(super) alternate_location: Option<&'a str>,
}

/// The evidence of each staged bond, keyed by its ordered atom pair. The first
/// evidence recorded for a pair is kept.
pub(super) type BondEvidenceMap = BTreeMap<(AtomIndex, AtomIndex), raw::BondEvidence>;

/// A bond a connection record states between two atoms of one residue. It
/// is checked against the residue's template, and replaces distance
/// inference for residues without one.
#[derive(Debug, Clone)]
pub(super) struct ListedBond {
    pub(super) atoms: [AtomIndex; 2],
    pub(super) order: BondOrder,
    pub(super) order_source: OrderSource,
    pub(super) evidence: raw::BondEvidence,
    /// A single bond between a metal and a non-metal that the record states
    /// without a type; see [`Resolver::decide_metal_bonds`].
    pub(super) unstated_metal_bond: bool,
}

/// How a connection record gives the order of its bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum OrderSource {
    /// The record states the order, as PDB `SSBOND` records and mmCIF
    /// `_struct_conn` rows with `pdbx_value_order` do. A stated order
    /// outranks a template's, which the report notes.
    Stated,
    /// A listing convention gives the order: PDB `CONECT` records list a
    /// double bond twice, and a bond between a metal and a non-metal is
    /// coordination. A template's order outranks it.
    Convention,
    /// The record gives no order, and the bond is single.
    Unstated,
}

pub(super) fn record_evidence(
    evidence: &mut BondEvidenceMap,
    a: AtomIndex,
    b: AtomIndex,
    source: raw::BondEvidence,
) {
    evidence.entry((a.min(b), a.max(b))).or_insert(source);
}

/// Resolves the bonds of one staged instance in place. Bonds already
/// present, from connection records, must agree with every other source.
#[allow(clippy::too_many_arguments)]
pub(super) fn complete_editor_connectivity<'a>(
    catalog: &ConnectivityCatalog,
    editor: &mut TopologyEditor,
    atoms: impl IntoIterator<Item = StagedAtomProvenance<'a>>,
    listed: &[ListedBond],
    coordination: &BTreeMap<AtomIndex, usize>,
    model_id: &str,
    evidence: &mut BondEvidenceMap,
    issues: &mut Vec<raw::Finding>,
    cancellation: Option<&Cancellation>,
) -> Result<(), FormatError> {
    let mut source_aromatic_bonds = BTreeSet::new();
    let mut resolver = Resolver {
        catalog,
        graph: &mut *editor,
        source_aromatic_bonds: &mut source_aromatic_bonds,
        evidence,
        issues,
        coordination,
        model_id,
        cancellation,
        unstated_metal_bonds: Vec::new(),
        stated_orders: BTreeSet::new(),
    };
    let residues = residue_atoms(atoms, cancellation)?;
    resolver.resolve(residues, listed)?;
    raw::poll(cancellation)?;
    localize_source_aromatic_bonds(editor, &source_aromatic_bonds).map_err(interpret_error)
}

/// The bond of `candidate`, a template or one of its variants, between the
/// atoms of a stated bond of a residue read with `template`.
fn candidate_bond<'c>(
    template: &Component,
    candidate: &'c Component,
    bond: &StatedBond,
) -> Option<&'c TemplateBond> {
    let [a, b] = bond
        .template_atoms
        .map(|index| candidate.atom(template.atoms()[index].name()));
    let (Some((a, _)), Some((b, _))) = (a, b) else {
        return None;
    };
    template_bond(candidate, [a, b])
}

/// The atoms polymer links join: peptide `N` and `C`, nucleotide `P` and
/// `O3'`, also written `O3*`.
const LINKING_ATOMS: [&str; 5] = ["N", "C", "P", "O3'", "O3*"];

/// Whether a residue has an atom a polymer link joins.
fn has_linking_atom(residue: &ResidueAtoms) -> bool {
    LINKING_ATOMS
        .iter()
        .any(|name| residue.atoms.contains_key(*name))
}

#[derive(Debug, Clone)]
struct ComponentBond {
    atom_1: String,
    atom_2: String,
    order: SourceBondOrder,
    /// The row's `pdbx_metal_coordination_flag`, or `None` when the source
    /// does not state it, as wwPDB entry files do not.
    coordination: Option<bool>,
}

#[derive(Debug, Clone)]
struct BranchSchemeSite {
    entity_id: String,
    asym_id: String,
    number: i32,
    component_id: String,
    author_sequence_id: Option<String>,
}

#[derive(Debug, Clone)]
struct BranchLink {
    entity_id: String,
    number_1: i32,
    atom_1: String,
    number_2: i32,
    atom_2: String,
    order: SourceBondOrder,
}

/// Block-level connectivity evidence and the templates to resolve residues with.
#[derive(Debug, Default)]
pub(super) struct ConnectivityCatalog {
    component_bonds: BTreeMap<String, Vec<ComponentBond>>,
    /// The block's `_chem_comp_atom` charges by component and atom name;
    /// `None` where the block states the charge as unknown.
    component_charges: BTreeMap<String, BTreeMap<String, Option<i8>>>,
    polymer_types: BTreeMap<String, String>,
    branch_sites: Vec<BranchSchemeSite>,
    branch_links: Vec<BranchLink>,
    /// The number of monomers of each polymer entity, by entity ID, as
    /// `_entity_poly_seq` lists them.
    entity_lengths: BTreeMap<String, i32>,
    /// The number of monomers of each chain's sequence, by chain ID, as PDB
    /// `SEQRES` records state it for chains whose residues they place.
    chain_lengths: BTreeMap<String, i32>,
    templates: LoadedTemplates,
    infer_bonds_from_distance: bool,
    perceive_bond_orders: bool,
    coordination: raw::CoordinationReading,
}

impl ConnectivityCatalog {
    /// A catalog of templates alone, for sources without block-level evidence.
    pub(super) fn new(options: &raw::ConnectivityOptions, templates: LoadedTemplates) -> Self {
        Self {
            templates,
            infer_bonds_from_distance: options.infer_bonds_from_distance(),
            perceive_bond_orders: options.perceive_bond_orders(),
            coordination: options.coordination(),
            ..Self::default()
        }
    }

    pub(super) fn from_block(
        block: &MmcifBlock,
        options: &raw::ConnectivityOptions,
        templates: LoadedTemplates,
    ) -> Result<Self, FormatError> {
        let mut catalog = Self::new(options, templates);
        if let Some(table) = block.category("_chem_comp_bond")? {
            let table = &table;
            for row in 0..table.row_count() {
                let comp_id = required(table, row, "_chem_comp_bond.comp_id")?;
                let atom_1 = required(table, row, "_chem_comp_bond.atom_id_1")?;
                let atom_2 = required(table, row, "_chem_comp_bond.atom_id_2")?;
                let coordination =
                    optional(table, row, "_chem_comp_bond.pdbx_metal_coordination_flag")
                        .map(is_yes);
                let order = component_bond_order(
                    optional(table, row, "_chem_comp_bond.value_order").unwrap_or("sing"),
                    table,
                    row,
                )?;
                catalog
                    .component_bonds
                    .entry(normalized(comp_id))
                    .or_default()
                    .push(ComponentBond {
                        atom_1: atom_1.to_owned(),
                        atom_2: atom_2.to_owned(),
                        order,
                        coordination,
                    });
            }
        }
        if let Some(table) = block.category("_chem_comp_atom")? {
            let table = &table;
            for row in 0..table.row_count() {
                let comp_id = required(table, row, "_chem_comp_atom.comp_id")?;
                let atom = required(table, row, "_chem_comp_atom.atom_id")?;
                let Some(value) = table.value(row, "_chem_comp_atom.charge") else {
                    continue;
                };
                let charge = match value.optional_text() {
                    None => None,
                    Some(text) => Some(text.parse::<i8>().map_err(|_| {
                        row_error(
                            table,
                            row,
                            DiagnosticKind::InvalidValue,
                            format!("The component atom charge {text:?} is not a whole number."),
                        )
                    })?),
                };
                catalog
                    .component_charges
                    .entry(normalized(comp_id))
                    .or_default()
                    .insert(atom.to_owned(), charge);
            }
        }
        if let Some(table) = block.category("_entity_poly")? {
            let table = &table;
            for row in 0..table.row_count() {
                let entity = required(table, row, "_entity_poly.entity_id")?;
                let kind = required(table, row, "_entity_poly.type")?;
                catalog
                    .polymer_types
                    .insert(entity.to_owned(), kind.to_owned());
            }
        }
        if let Some(table) = block.category("_entity_poly_seq")? {
            let table = &table;
            for row in 0..table.row_count() {
                let entity = required(table, row, "_entity_poly_seq.entity_id")?;
                let number = required_i32(table, row, "_entity_poly_seq.num")?;
                let length = catalog
                    .entity_lengths
                    .entry(entity.to_owned())
                    .or_insert(number);
                *length = (*length).max(number);
            }
        }
        if let Some(table) = block.category("_pdbx_branch_scheme")? {
            let table = &table;
            for row in 0..table.row_count() {
                let entity_id = required(table, row, "_pdbx_branch_scheme.entity_id")?;
                let asym_id = required(table, row, "_pdbx_branch_scheme.asym_id")?;
                let number = required_i32(table, row, "_pdbx_branch_scheme.num")?;
                let component_id = required(table, row, "_pdbx_branch_scheme.mon_id")?;
                let author_sequence_id = optional(table, row, "_pdbx_branch_scheme.pdb_seq_num")
                    .or_else(|| optional(table, row, "_pdbx_branch_scheme.auth_seq_num"))
                    .map(str::to_owned);
                catalog.branch_sites.push(BranchSchemeSite {
                    entity_id: entity_id.to_owned(),
                    asym_id: asym_id.to_owned(),
                    number,
                    component_id: component_id.to_owned(),
                    author_sequence_id,
                });
            }
        }
        if let Some(table) = block.category("_pdbx_entity_branch_link")? {
            let table = &table;
            for row in 0..table.row_count() {
                let entity_id = required(table, row, "_pdbx_entity_branch_link.entity_id")?;
                let number_1 = required_i32(
                    table,
                    row,
                    "_pdbx_entity_branch_link.entity_branch_list_num_1",
                )?;
                let atom_1 = required(table, row, "_pdbx_entity_branch_link.atom_id_1")?;
                let number_2 = required_i32(
                    table,
                    row,
                    "_pdbx_entity_branch_link.entity_branch_list_num_2",
                )?;
                let atom_2 = required(table, row, "_pdbx_entity_branch_link.atom_id_2")?;
                let order = component_bond_order(
                    optional(table, row, "_pdbx_entity_branch_link.value_order").unwrap_or("sing"),
                    table,
                    row,
                )?;
                catalog.branch_links.push(BranchLink {
                    entity_id: entity_id.to_owned(),
                    number_1,
                    atom_1: atom_1.to_owned(),
                    number_2,
                    atom_2: atom_2.to_owned(),
                    order,
                });
            }
        }
        Ok(catalog)
    }

    /// States, by chain ID, the length of each chain's sequence, whose
    /// places its residues' polymer positions are.
    #[must_use]
    pub(super) fn with_chain_lengths(mut self, chain_lengths: BTreeMap<String, i32>) -> Self {
        self.chain_lengths = chain_lengths;
        self
    }

    /// The template of a component by its name, and its protonation variants
    /// (see [`TemplateSources::named`]).
    fn template(&self, component_id: &str) -> Option<(&Component, Vec<&Component>)> {
        self.templates.sources().named(component_id)
    }

    /// The template the caller's component dictionary has for a residue,
    /// whether or not it applies to the residue's atoms.
    fn dictionary_template(&self, residue: &ResidueAtoms) -> Option<&Component> {
        self.templates
            .sources()
            .dictionary_template(&normalized(&residue.key.component_id))
    }

    /// Whether bonds no evidence states are inferred from distances.
    pub(super) const fn infers_bonds_from_distance(&self) -> bool {
        self.infer_bonds_from_distance
    }

    /// How coordination between residues is read.
    pub(super) const fn coordination(&self) -> raw::CoordinationReading {
        self.coordination
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct ResidueKey {
    asym_id: String,
    author_asym_id: Option<String>,
    entity_id: Option<String>,
    label_sequence_id: Option<i32>,
    author_sequence_id: Option<String>,
    insertion_code: Option<String>,
    occurrence: Option<usize>,
    component_id: String,
    polymer_position: Option<i32>,
}

impl ResidueKey {
    /// Whether `atom` belongs to the residue this key names.
    fn matches(&self, atom: &StagedAtomProvenance<'_>) -> bool {
        self.label_sequence_id == atom.label_sequence_id
            && self.polymer_position == atom.polymer_position
            && self.occurrence == atom.occurrence
            && self.asym_id == atom.asym_id
            && self.component_id == atom.component_id
            && self.entity_id.as_deref() == atom.entity_id
            && self.author_sequence_id.as_deref() == atom.author_sequence_id
            && self.insertion_code.as_deref() == atom.insertion_code
    }

    fn id(&self, model_id: &str) -> raw::SourceResidueId {
        raw::SourceResidueId::new(
            model_id,
            &self.asym_id,
            self.author_asym_id.as_deref(),
            self.label_sequence_id,
            self.author_sequence_id.as_deref(),
            self.insertion_code.as_deref(),
            self.occurrence,
            &self.component_id,
        )
    }
}

#[derive(Debug, Clone)]
struct ResidueSite {
    name: String,
    atom: AtomIndex,
    element: Element,
    point: Point3,
    line: usize,
    stated_charge: Option<i8>,
    occupancy: Option<f64>,
    alternate_location: Option<String>,
}

#[derive(Debug, Clone)]
struct ResidueAtoms {
    key: ResidueKey,
    /// The atoms by name, except names several atoms share.
    atoms: BTreeMap<String, AtomIndex>,
    sites: Vec<ResidueSite>,
}

impl ResidueAtoms {
    fn site(&self, atom: AtomIndex) -> Option<&ResidueSite> {
        self.sites.iter().find(|site| site.atom == atom)
    }

    /// The heavy atom nearest to a hydrogen, within bonding distance.
    fn nearest_heavy(&self, hydrogen: &ResidueSite) -> Option<&ResidueSite> {
        let distance = |other: &ResidueSite| {
            (other.point.x - hydrogen.point.x).powi(2)
                + (other.point.y - hydrogen.point.y).powi(2)
                + (other.point.z - hydrogen.point.z).powi(2)
        };
        self.sites
            .iter()
            .filter(|other| !is_hydrogen(other.element))
            .filter(|other| {
                within_bonding_distance(
                    (hydrogen.element, hydrogen.point),
                    (other.element, other.point),
                )
            })
            .min_by(|a, b| distance(a).total_cmp(&distance(b)))
    }

    /// The name and element of each atom.
    fn names(&self) -> impl Iterator<Item = (&str, Element)> + Clone {
        self.sites
            .iter()
            .map(|site| (site.name.as_str(), site.element))
    }
}

/// A residue whose bonds came from a template; `matched` maps template atom
/// indices to staged atoms.
struct TemplatedResidue<'c> {
    key: ResidueKey,
    component: &'c Component,
    variants: Vec<&'c Component>,
    matched: BTreeMap<usize, AtomIndex>,
    /// Template bonds whose order a record states, checked against the
    /// template or variant the residue takes.
    stated: Vec<StatedBond>,
}

/// A template bond whose order a connection record states.
struct StatedBond {
    atoms: [AtomIndex; 2],
    /// The template atom indices.
    template_atoms: [usize; 2],
    names: [String; 2],
    order: BondOrder,
}

fn residue_atoms<'a>(
    atoms: impl IntoIterator<Item = StagedAtomProvenance<'a>>,
    cancellation: Option<&Cancellation>,
) -> Result<BTreeMap<ResidueKey, ResidueAtoms>, FormatError> {
    let mut residues = BTreeMap::new();
    // A residue's atoms usually follow each other, so the residue receiving
    // atoms is looked up once per run of them.
    let mut current: Option<ResidueAtoms> = None;
    for (step, atom) in atoms.into_iter().enumerate() {
        raw::poll_every(cancellation, step)?;
        let residue = match &mut current {
            Some(residue) if residue.key.matches(&atom) => residue,
            _ => {
                if let Some(residue) = current.take() {
                    residues.insert(residue.key.clone(), residue);
                }
                let key = ResidueKey {
                    asym_id: atom.asym_id.to_owned(),
                    author_asym_id: atom.author_asym_id.map(str::to_owned),
                    entity_id: atom.entity_id.map(str::to_owned),
                    label_sequence_id: atom.label_sequence_id,
                    author_sequence_id: atom.author_sequence_id.map(str::to_owned),
                    insertion_code: atom.insertion_code.map(str::to_owned),
                    occurrence: atom.occurrence,
                    component_id: atom.component_id.to_owned(),
                    polymer_position: atom.polymer_position,
                };
                current.insert(residues.remove(&key).unwrap_or(ResidueAtoms {
                    key,
                    atoms: BTreeMap::new(),
                    sites: Vec::new(),
                }))
            }
        };
        residue.atoms.insert(atom.atom_name.to_owned(), atom.atom);
        residue.sites.push(ResidueSite {
            name: atom.atom_name.to_owned(),
            atom: atom.atom,
            element: atom.element,
            point: atom.point,
            line: atom.line,
            stated_charge: atom.stated_charge,
            occupancy: atom.occupancy,
            alternate_location: atom.alternate_location.map(str::to_owned),
        });
    }
    if let Some(residue) = current {
        residues.insert(residue.key.clone(), residue);
    }
    raw::poll(cancellation)?;
    // A name that several atoms of a residue share picks none of them.
    for residue in residues.values_mut() {
        if residue.atoms.len() < residue.sites.len() {
            let mut seen = BTreeSet::new();
            let repeated = residue
                .sites
                .iter()
                .filter(|site| !seen.insert(site.name.as_str()))
                .map(|site| site.name.clone())
                .collect::<Vec<_>>();
            for name in repeated {
                residue.atoms.remove(&name);
            }
        }
    }
    Ok(residues)
}

/// Whether the two residue sites are a metal and a non-metal.
fn metal_bond(residue: &ResidueAtoms, atoms: [AtomIndex; 2]) -> bool {
    let [left, right] = atoms.map(|atom| {
        residue
            .site(atom)
            .is_some_and(|site| raw::is_metal(site.element))
    });
    left != right
}

/// The coordination flag `component` gives the bond between the two named
/// atoms of a component-table row, if it lists that bond and its atoms have
/// the source atoms' elements; templates match by name and element.
fn template_coordination(
    component: &Component,
    bond: &ComponentBond,
    elements: [Element; 2],
) -> Option<bool> {
    let (left, left_atom) = component.atom(&bond.atom_1)?;
    let (right, right_atom) = component.atom(&bond.atom_2)?;
    if [left_atom.element(), right_atom.element()] != elements {
        return None;
    }
    template_bond(component, [left, right]).map(TemplateBond::metal_coordination)
}

/// The atoms a terminal hydrogen's conventional name places it on, in order
/// of preference, for hydrogens no template names: `H1`-`H3` (PDB),
/// `HT1`-`HT3` (CHARMM), and `HN1`-`HN3` on a peptide's `N`; `HO5'` and
/// `H5T` (AMBER) on a nucleotide's `O5'`, and `H3T` on its `O3'`.
fn terminal_hydrogen_anchors(linking: ComponentLinking, name: &str) -> &'static [&'static str] {
    linking
        .terminal_hydrogens()
        .iter()
        .find(|(hydrogen, _)| *hydrogen == name)
        .map_or(&[], |(_, anchors)| anchors)
}

/// The templates a reader with `options` consults for the components `ids`.
pub(super) fn load_templates<'n>(
    options: &raw::ConnectivityOptions,
    ids: impl IntoIterator<Item = &'n str>,
) -> Result<LoadedTemplates, FormatError> {
    LoadedTemplates::load(options.components(), options.dictionary(), ids).map_err(|error| {
        structure_error(error.kind(), None, UNREADABLE_DICTIONARY).with_source(error)
    })
}

/// The dictionary charges of one residue, by atom, and the charges its
/// atoms' bonds cannot hold, by atom name (see
/// [`Resolver::dictionary_charges`]).
type DictionaryResidueCharges = (Option<BTreeMap<AtomIndex, Option<i8>>>, Vec<(String, i8)>);

/// Whether an atom with inferred hydrogens has an allowed valence with
/// `charge` at its bonds.
fn holds_charge(graph: &TopologyEditor, atom_id: AtomIndex, charge: i8) -> bool {
    graph.atom(atom_id).is_some_and(|atom| {
        let mut charged = atom.clone();
        charged.formal_charge = charge;
        rdkit_valence_violation(graph.graph(), atom_id, &charged).is_none()
    })
}

struct Resolver<'r, 'g> {
    catalog: &'r ConnectivityCatalog,
    graph: &'g mut TopologyEditor,
    source_aromatic_bonds: &'g mut BTreeSet<crate::topology::BondIndex>,
    evidence: &'g mut BondEvidenceMap,
    issues: &'g mut Vec<raw::Finding>,
    /// Metal coordination records between residues, counted per atom.
    coordination: &'r BTreeMap<AtomIndex, usize>,
    model_id: &'r str,
    cancellation: Option<&'r Cancellation>,
    /// Single bonds between a metal and a non-metal of one residue whose
    /// source states no type; see [`Self::decide_metal_bonds`].
    unstated_metal_bonds: Vec<[AtomIndex; 2]>,
    /// The bonds of residues without a template whose order a record gives,
    /// by statement or by a listing convention, each as its atoms in order.
    /// Perception from coordinates keeps them.
    stated_orders: BTreeSet<[AtomIndex; 2]>,
}

impl<'r> Resolver<'r, '_> {
    fn resolve(
        &mut self,
        residues: BTreeMap<ResidueKey, ResidueAtoms>,
        listed: &[ListedBond],
    ) -> Result<(), FormatError> {
        let mut residue_of = BTreeMap::new();
        for (step, residue) in residues.values().enumerate() {
            raw::poll_every(self.cancellation, step)?;
            for site in &residue.sites {
                residue_of.insert(site.atom, &residue.key);
            }
        }
        let mut listed_in = BTreeMap::<&ResidueKey, Vec<&ListedBond>>::new();
        let mut listed_across = Vec::new();
        for bond in listed {
            let [left, right] = bond.atoms;
            match (residue_of.get(&left), residue_of.get(&right)) {
                (Some(&left), Some(&right)) if left == right => {
                    listed_in.entry(left).or_default().push(bond);
                }
                _ => listed_across.push(bond),
            }
        }
        let mut templated = Vec::new();
        let mut stray_hydrogens = Vec::new();
        for residue in residues.values() {
            raw::poll(self.cancellation)?;
            let listed = listed_in.remove(&residue.key).unwrap_or_default();
            let component_id = normalized(&residue.key.component_id);
            let template = self.residue_template(residue);
            let force_field = template.as_ref().and_then(|template| template.force_field);
            if template.is_none() {
                self.report_dictionary_mismatch(residue);
            }
            let templated_before = templated.len();
            let hydrogens = || {
                residue
                    .sites
                    .iter()
                    .filter(|site| is_hydrogen(site.element))
                    .map(|site| (residue.key.clone(), site.atom))
            };
            if let Some(bonds) = self.catalog.component_bonds.get(&component_id) {
                // Stated orders come first, so that a table bond of another
                // order fails.
                let stated = listed
                    .iter()
                    .copied()
                    .filter(|bond| bond.order_source == OrderSource::Stated)
                    .collect::<Vec<_>>();
                self.add_listed_bonds(&stated)?;
                for bond in bonds {
                    let (Some(&left), Some(&right)) = (
                        residue.atoms.get(&bond.atom_1),
                        residue.atoms.get(&bond.atom_2),
                    ) else {
                        continue;
                    };
                    // A bond another record states, such as a `_struct_conn`
                    // row, keeps its type. A covalent row without an order
                    // states the type too.
                    let stated = self
                        .graph
                        .require_bond_between(left, right)
                        .map_err(interpret_error)?
                        .is_some()
                        || listed.iter().any(|listed| {
                            !listed.unstated_metal_bond
                                && (listed.atoms == [left, right] || listed.atoms == [right, left])
                        });
                    let order =
                        match self.is_coordination(bond, residue, template.as_ref(), [left, right])
                        {
                            Some(true) => SourceBondOrder::Localized(BondOrder::Dative),
                            Some(false) => bond.order,
                            None => {
                                if !stated
                                    && bond.order == SourceBondOrder::Localized(BondOrder::Single)
                                    && metal_bond(residue, [left, right])
                                {
                                    self.unstated_metal_bonds.push([left, right]);
                                }
                                bond.order
                            }
                        };
                    self.add_bond(left, right, order, raw::BondEvidence::ComponentTable)?;
                }
                self.add_listed_bonds(&listed)?;
                // Hydrogens the table leaves unbonded, such as N-terminal or
                // 5'-hydroxyl hydrogens of a polymer residue, are strays.
                stray_hydrogens.extend(hydrogens());
                // The block's own table supplies the bonds; a template whose
                // atoms the residue matches still supplies charges.
                if let Some(template) = template {
                    if let Some(TemplateMatch { matched, .. }) =
                        match_residue(residue, template.component, false)?
                    {
                        templated.push(TemplatedResidue {
                            key: residue.key.clone(),
                            component: template.component,
                            variants: template.variants,
                            matched,
                            stated: Vec::new(),
                        });
                    }
                }
            } else if let Some(template) = template {
                let component = template.component;
                // A residue whose atoms fit no template is read as its
                // records bond it when they bond every heavy atom, as
                // writers state every bond of one; otherwise it fails.
                let complete = !listed.is_empty()
                    && residue
                        .sites
                        .iter()
                        .filter(|site| !is_hydrogen(site.element))
                        .all(|site| listed.iter().any(|bond| bond.atoms.contains(&site.atom)));
                if let Some(TemplateMatch { matched, strays }) =
                    match_residue(residue, component, !complete)?
                {
                    let stated =
                        self.add_checked_listed_bonds(residue, component, &matched, &listed)?;
                    let far = self.add_template_bonds(residue, component, &matched)?;
                    // Listed bonds of atoms the template does not name, such
                    // as hydrogens, follow its own.
                    self.add_listed_bonds(&listed)?;
                    stray_hydrogens.extend(
                        strays
                            .into_iter()
                            .chain(far)
                            .map(|atom| (residue.key.clone(), atom)),
                    );
                    templated.push(TemplatedResidue {
                        key: residue.key.clone(),
                        component,
                        variants: template.variants,
                        matched,
                        stated,
                    });
                } else {
                    self.issues.push(raw::Finding::ResidueFitsNoTemplate {
                        residue: residue.key.id(self.model_id),
                        component_id: residue.key.component_id.clone(),
                    });
                    self.add_untemplated_listed_bonds(residue, &listed)?;
                    stray_hydrogens.extend(hydrogens());
                }
            } else if !listed.is_empty() {
                // The source lists this residue's bonds; inference would only
                // guess at them. Hydrogens the listing leaves out are strays.
                self.add_untemplated_listed_bonds(residue, &listed)?;
                stray_hydrogens.extend(hydrogens());
            } else if residue.sites.len() > 1 {
                self.infer_residue_bonds(residue)?;
            }
            // Reported only when the template is applied.
            if let Some(force_field) = force_field.filter(|_| templated.len() > templated_before) {
                self.issues.push(raw::Finding::ForceFieldTemplate {
                    residue: residue.key.id(self.model_id),
                    component_id: residue.key.component_id.clone(),
                    force_field: force_field.to_owned(),
                });
            }
        }
        raw::poll(self.cancellation)?;
        self.add_listed_bonds(&listed_across)?;
        raw::poll(self.cancellation)?;
        self.apply_branch_links(&residues)?;
        raw::poll(self.cancellation)?;
        self.apply_polymer_links(&residues)?;
        raw::poll(self.cancellation)?;
        self.attach_stray_hydrogens(&residues, stray_hydrogens)?;
        self.decide_metal_bonds(&residues, &residue_of)?;
        let sides = self.polymer_sides(&residues, &templated)?;
        let mut assumed = BTreeMap::new();
        for residue in &templated {
            raw::poll(self.cancellation)?;
            let sides = sides.get(&residue.key).copied().unwrap_or_default();
            self.assign_template_charges(residue, &residues[&residue.key], sides, &mut assumed)?;
        }
        self.report_assumed_protonation(assumed);
        let templated = templated
            .iter()
            .map(|residue| &residue.key)
            .collect::<BTreeSet<_>>();
        if self.catalog.perceive_bond_orders {
            let sites = residues
                .values()
                .flat_map(|residue| &residue.sites)
                .map(|site| (site.atom, (site.element, site.point)))
                .collect::<BTreeMap<_, _>>();
            for residue in residues.values() {
                raw::poll(self.cancellation)?;
                if !templated.contains(&residue.key) {
                    self.perceive_residue_bond_orders(residue, &sites)?;
                }
            }
        }
        for residue in residues.values() {
            raw::poll(self.cancellation)?;
            if !templated.contains(&residue.key) {
                self.assign_implied_charges(residue)?;
            }
        }
        raw::poll(self.cancellation)?;
        self.report_fragmented_residues(&residues);
        self.report_hydrogens_with_several_bonds(&residues)?;
        Ok(())
    }

    /// Reads the bond orders, charges and hydrogen counts of a residue whose
    /// orders nothing states from its coordinates, when the caller asks for
    /// it ([`raw::ConnectivityOptions::perceive_bond_orders`]). `sites` has
    /// the element and position of every atom, for the atoms of other
    /// residues that this one is bonded to: those bonds keep their order.
    fn perceive_residue_bond_orders(
        &mut self,
        residue: &ResidueAtoms,
        sites: &BTreeMap<AtomIndex, (Element, Point3)>,
    ) -> Result<(), FormatError> {
        let id = residue.key.id(self.model_id);
        let unstated = self.issues.iter().rposition(|issue| {
            matches!(
                issue,
                raw::Finding::ResidueBondsInferred { residue, .. }
                    | raw::Finding::ResidueBondOrdersUnstated { residue, .. }
                    if *residue == id
            )
        });
        let Some(unstated) = unstated else {
            return Ok(());
        };
        let mut index = BTreeMap::new();
        let mut ids = Vec::with_capacity(residue.sites.len());
        let mut atoms = Vec::with_capacity(residue.sites.len());
        for site in &residue.sites {
            let atom = self
                .graph
                .require_atom(site.atom)
                .map_err(interpret_error)?;
            index.insert(site.atom, atoms.len());
            ids.push(site.atom);
            atoms.push(SiteAtom {
                element: site.element,
                position: [site.point.x, site.point.y, site.point.z],
                in_scope: true,
                charge: atom.formal_charge,
                stated_charge: site.stated_charge,
            });
        }
        let mut bond_ids = Vec::new();
        let mut bonds = Vec::new();
        for site in &residue.sites {
            let incident = self
                .graph
                .incident_bonds(site.atom)
                .into_iter()
                .flatten()
                .map(|(bond, state)| (bond, state.other_atom(site.atom), state.order))
                .collect::<Vec<_>>();
            for (bond, other, order) in incident {
                if bond_ids.contains(&bond) {
                    continue;
                }
                let other_index = match index.get(&other) {
                    Some(&known) => known,
                    None => {
                        // An atom of another residue, or one without a site.
                        let Some(&(element, point)) = sites.get(&other) else {
                            continue;
                        };
                        index.insert(other, atoms.len());
                        ids.push(other);
                        atoms.push(SiteAtom {
                            element,
                            position: [point.x, point.y, point.z],
                            in_scope: false,
                            charge: 0,
                            stated_charge: None,
                        });
                        atoms.len() - 1
                    }
                };
                bond_ids.push(bond);
                bonds.push(SiteBond {
                    atoms: [index[&site.atom], other_index],
                    order,
                    // An order a record gives outranks the coordinates.
                    fixed: self
                        .stated_orders
                        .contains(&[site.atom.min(other), site.atom.max(other)]),
                });
            }
        }
        let assignment = assign_sites(&atoms, &bonds, &BondOrderOptions::default()).map_err(
            |error| match error {
                BondOrderError::SearchLimit(limit) => structure_error(
                    DiagnosticKind::Limit,
                    residue.sites.first().map(|site| site.line),
                    format!(
                        "Bond order perception of component {:?} exceeds its search limit.",
                        residue.key.component_id
                    ),
                )
                .exceeding(limit),
                other => interpret_error(other),
            },
        )?;
        let mut valence = vec![0_usize; atoms.len()];
        let mut multiple_bonds = 0;
        for (bond, site) in bonds.iter().enumerate() {
            let order = assignment.order(bond).unwrap_or(site.order);
            if assignment.order(bond).is_some() {
                self.graph
                    .set_bond_order(bond_ids[bond], order)
                    .map_err(interpret_error)?;
                multiple_bonds += usize::from(order != BondOrder::Single);
            }
            for atom in site.atoms {
                valence[atom] += usize::from(kept_valence(order));
            }
        }
        let mut charged_atoms = Vec::new();
        let mut unresolved_atoms = Vec::new();
        for (atom, site) in residue.sites.iter().enumerate() {
            if !assignment.is_assigned(atom) {
                continue;
            }
            let charge = assignment.charge(atom);
            let hydrogens = assignment.implicit_hydrogens(atom);
            let mut state = self
                .graph
                .require_atom_mut(site.atom)
                .map_err(interpret_error)?;
            let declaration = hydrogen_declaration(&state, charge, valence[atom], hydrogens);
            state.set_formal_charge(charge);
            state.set_hydrogens(declaration);
            if charge != 0 && site.stated_charge.is_none() {
                charged_atoms.push((site.name.clone(), charge));
            }
            if assignment.is_unresolved(atom) {
                unresolved_atoms.push(site.name.clone());
            }
        }
        self.issues.insert(
            unstated + 1,
            raw::Finding::ResidueBondOrdersPerceived {
                residue: id,
                component_id: residue.key.component_id.clone(),
                multiple_bonds,
                charged_atoms,
                unresolved_atoms,
                alternatives: assignment.alternative_count(),
            },
        );
        Ok(())
    }

    /// What lies beside each polymer residue in its chain (see
    /// [`polymer_sides`]). An entity's `_entity_poly_seq`, or the `SEQRES`
    /// records that place a PDB chain's residues, give the length of a
    /// chain's sequence. Entities whose polymer type has no standard linkage
    /// have none.
    fn polymer_sides<'k>(
        &self,
        residues: &'k BTreeMap<ResidueKey, ResidueAtoms>,
        templated: &[TemplatedResidue<'_>],
    ) -> Result<BTreeMap<&'k ResidueKey, PolymerSides>, FormatError> {
        let places = polymer_places(residues)
            .into_iter()
            .filter(|place| {
                let (_, entity) = place.chain;
                !entity
                    .and_then(|entity| self.catalog.polymer_types.get(entity))
                    .is_some_and(|kind| !is_polypeptide(kind) && !is_nucleic_acid(kind))
            })
            .collect::<Vec<_>>();
        let templated = templated
            .iter()
            .map(|residue| (&residue.key, residue))
            .collect::<BTreeMap<_, _>>();
        polymer_sides(
            &places,
            |(asym, entity)| {
                match entity {
                    Some(entity) => self.catalog.entity_lengths.get(entity),
                    None => self.catalog.chain_lengths.get(asym),
                }
                .copied()
            },
            |key| {
                let Some(residue) = templated.get(key) else {
                    return Ok(None);
                };
                let evidence = self.residue_evidence(residue, &residues[key])?;
                Ok(Some(true_ends(residue.component, &evidence)))
            },
        )
    }

    /// Adds residues that took the usual pH 7 state to the structure's one
    /// report of them.
    fn report_assumed_protonation(&mut self, assumed: BTreeMap<String, usize>) {
        if assumed.is_empty() {
            return;
        }
        let existing = self.issues.iter_mut().find_map(|issue| match issue {
            raw::Finding::ProtonationAssumed { components } => Some(components),
            _ => None,
        });
        let Some(components) = existing else {
            self.issues.push(raw::Finding::ProtonationAssumed {
                components: assumed.into_iter().collect(),
            });
            return;
        };
        let mut merged = components.drain(..).collect::<BTreeMap<_, _>>();
        for (component, residues) in assumed {
            *merged.entry(component).or_default() += residues;
        }
        components.extend(merged);
    }

    /// Charges the atoms of a residue that no template gives charges. Stated
    /// charges are kept, and the charges of the block's own component atom
    /// table apply, else those of the complete Chemical Component Dictionary
    /// ([`Self::dictionary_charges`]), whose neutral acid hydroxyls then take
    /// their pH 7 state where the bonds state orders; a `?` in either is
    /// reported. Otherwise charges follow from bonds ([`implied_charges`]).
    /// A source can state bond orders but no charges, as the component
    /// tables of wwPDB entry files do. A neutral atom with more bonds than its valence allows, such as
    /// the methylated N7 of 7-methylguanosine, takes the charge that makes
    /// its valence valid, +1 before -1, and an onium centre, such as a sulfur
    /// bonded to three carbons, takes +1 rather than a hydrogen. A singly
    /// bonded chalcogen or boron neighbor of either takes -1 with its +1, as
    /// the oxygen of DMSO drawn with a single bond. An onium centre without
    /// such a neighbor stays neutral when some of the residue's bonds have
    /// no stated order: they come from atom distances
    /// ([`raw::Finding::ResidueBondsInferred`]) or from
    /// records without orders
    /// ([`raw::Finding::ResidueBondOrdersUnstated`]), which
    /// then lists it. Metal donors ([`is_metal_donor`]) take no hydrogens. Stated
    /// charges are kept. Alkali, alkaline-earth, and p-block metals at a
    /// valence their element does not allow are reported.
    fn assign_implied_charges(&mut self, residue: &ResidueAtoms) -> Result<(), FormatError> {
        let id = residue.key.id(self.model_id);
        let component_id = normalized(&residue.key.component_id);
        let (dictionary, unheld) = self.dictionary_charges(residue, &id)?;
        let block = self.catalog.component_charges.get(&component_id);
        let stated = residue
            .sites
            .iter()
            .any(|site| site.stated_charge.is_some());
        let template_missing = block.is_none()
            && dictionary.is_none()
            && !stated
            && (residue.sites.len() == 1
                || residue.sites.iter().any(|site| raw::is_metal(site.element)));
        let unstated_orders = self.issues.iter().position(|issue| {
            matches!(
                issue,
                raw::Finding::ResidueBondsInferred { residue, .. }
                    | raw::Finding::ResidueBondOrdersUnstated { residue, .. }
                    if *residue == id
            )
        });
        let from_dictionary = |atom| {
            dictionary
                .as_ref()
                .and_then(|charges: &BTreeMap<AtomIndex, Option<i8>>| charges.get(&atom))
                .copied()
        };
        let may_charge = |atom| {
            residue.site(atom).is_some_and(|site| {
                site.stated_charge.is_none()
                    && !block.is_some_and(|atoms| atoms.contains_key(&site.name))
                    && from_dictionary(atom).is_none()
            })
        };
        let mut charged_atoms = Vec::new();
        let mut uncharged = Vec::new();
        let mut unknown = Vec::new();
        let mut dictionary_charged = Vec::new();
        for site in &residue.sites {
            if site.stated_charge.is_some() {
                continue;
            }
            let block_charge = block.and_then(|atoms| atoms.get(&site.name).copied());
            if let Some(charge) = block_charge.or_else(|| from_dictionary(site.atom)) {
                match charge {
                    Some(charge) => {
                        self.graph
                            .require_atom_mut(site.atom)
                            .map_err(interpret_error)?
                            .set_formal_charge(charge);
                        if block_charge.is_none() {
                            dictionary_charged.push((site.name.clone(), charge));
                        }
                    }
                    None => unknown.push(site.name.clone()),
                }
                continue;
            }
            let atom = self
                .graph
                .require_atom(site.atom)
                .map_err(interpret_error)?;
            let charges = match implied_charges(self.graph.graph(), site.atom, atom, may_charge) {
                None => continue,
                Some(ImpliedCharges::Onium) if unstated_orders.is_some() => {
                    let hydrogens =
                        onium_hydrogens(self.graph.graph(), site.atom, atom).unwrap_or(0);
                    uncharged.push((site.name.clone(), hydrogens));
                    continue;
                }
                Some(ImpliedCharges::Onium) => vec![(site.atom, 1)],
                Some(ImpliedCharges::OverBonded(charge)) => vec![(site.atom, charge)],
                Some(ImpliedCharges::Separated(partner)) => vec![(site.atom, 1), (partner, -1)],
            };
            for (atom, charge) in charges {
                self.graph
                    .require_atom_mut(atom)
                    .map_err(interpret_error)?
                    .set_formal_charge(charge);
                let name = &residue.site(atom).expect("charged atoms are sites").name;
                charged_atoms.push((name.clone(), charge));
            }
        }
        // The dictionary's state is stated, so only its neutral acid
        // hydroxyls take their pH 7 state, as in templated residues. Without
        // stated orders, a hydroxyl and a carbonyl look alike.
        let has_hydrogens = residue.sites.iter().any(|site| is_hydrogen(site.element));
        if dictionary.is_some() && !has_hydrogens && unstated_orders.is_none() {
            let mut deprotonated = false;
            for site in &residue.sites {
                if site.stated_charge.is_none()
                    && !block.is_some_and(|atoms| atoms.contains_key(&site.name))
                    && from_dictionary(site.atom).is_none()
                    && is_acid_hydroxyl(self.graph.graph(), site.atom)
                    && holds_charge(self.graph, site.atom, -1)
                {
                    self.graph
                        .require_atom_mut(site.atom)
                        .map_err(interpret_error)?
                        .set_formal_charge(-1);
                    deprotonated = true;
                }
            }
            if deprotonated {
                self.report_assumed_protonation(BTreeMap::from([(
                    residue.key.component_id.clone(),
                    1,
                )]));
            }
        }
        let component_id = &residue.key.component_id;
        let mut incomplete = false;
        let mut donors = Vec::new();
        for site in &residue.sites {
            let atom = self
                .graph
                .require_atom(site.atom)
                .map_err(interpret_error)?;
            if is_metal_donor(self.graph.graph(), site.atom, atom) {
                self.graph
                    .require_atom_mut(site.atom)
                    .map_err(interpret_error)?
                    .set_hydrogens(ImplicitHydrogens::Fixed(0));
                donors.push(site.name.clone());
            }
        }
        for site in &residue.sites {
            let atom = self
                .graph
                .require_atom(site.atom)
                .map_err(interpret_error)?;
            if let Some(valence) = incomplete_metal_valence(self.graph.graph(), site.atom, atom) {
                incomplete = true;
                self.issues.push(raw::Finding::MetalValenceIncomplete {
                    residue: id.clone(),
                    component_id: component_id.clone(),
                    atom_name: site.name.clone(),
                    valence,
                });
            }
        }
        // A metal whose valence is incomplete is reported as such.
        if template_missing && !incomplete {
            self.issues.push(raw::Finding::TemplateMissing {
                residue: id.clone(),
                component_id: component_id.clone(),
            });
        }
        if !dictionary_charged.is_empty() || !unheld.is_empty() {
            self.issues.push(raw::Finding::ChargesFromDictionary {
                residue: id.clone(),
                component_id: component_id.clone(),
                charged_atoms: dictionary_charged,
                unheld,
            });
        }
        if !unknown.is_empty() {
            self.issues.push(raw::Finding::TemplateChargeUnknown {
                residue: id.clone(),
                component_id: component_id.clone(),
                atoms: unknown,
            });
        }
        if !charged_atoms.is_empty() {
            self.issues.push(raw::Finding::ChargesFromBonds {
                residue: id.clone(),
                component_id: component_id.clone(),
                charged_atoms,
            });
        }
        if !donors.is_empty() {
            self.issues.push(raw::Finding::MetalDonors {
                residue: id.clone(),
                component_id: component_id.clone(),
                atom_names: donors,
            });
        }
        if let Some(index) = unstated_orders {
            match &mut self.issues[index] {
                raw::Finding::ResidueBondsInferred {
                    neutral_centres, ..
                }
                | raw::Finding::ResidueBondOrdersUnstated {
                    neutral_centres, ..
                } => *neutral_centres = uncharged,
                _ => unreachable!("the index finds an issue about unstated orders"),
            }
        }
        Ok(())
    }

    /// The template a residue is read with (see
    /// [`TemplateSources::for_residue`]).
    fn residue_template(&self, residue: &ResidueAtoms) -> Option<ResidueTemplate<'r>> {
        let catalog: &'r ConnectivityCatalog = self.catalog;
        catalog.templates.sources().for_residue(
            &normalized(&residue.key.component_id),
            residue.names(),
            |component| overfull_atoms(component, &self.placed_hydrogens(residue)).is_empty(),
        )
    }

    /// Whether `component` is the template of the caller's component
    /// dictionary.
    fn is_dictionary_template(&self, component: &Component) -> bool {
        self.catalog
            .templates
            .sources()
            .dictionary_template(&normalized(component.id()))
            .is_some_and(|template| std::ptr::eq(template, component))
    }

    /// Reports the atoms that keep a residue without a template from the one
    /// the caller's component dictionary has for its component, if any.
    fn report_dictionary_mismatch(&mut self, residue: &ResidueAtoms) {
        let Some(component) = self.catalog.dictionary_template(residue) else {
            return;
        };
        if component.fits(residue.names()) {
            let atoms = overfull_atoms(component, &self.placed_hydrogens(residue))
                .into_iter()
                .map(str::to_owned)
                .collect();
            self.issues
                .push(raw::Finding::DictionaryHydrogensUnmatched {
                    residue: residue.key.id(self.model_id),
                    component_id: residue.key.component_id.clone(),
                    atoms,
                });
            return;
        }
        let mut matched = BTreeSet::new();
        let atoms = residue
            .sites
            .iter()
            .filter(|site| match component.atom(&site.name) {
                Some((index, atom)) => atom.element() != site.element || !matched.insert(index),
                None => !is_hydrogen(site.element),
            })
            .map(|site| site.name.clone())
            .collect();
        self.issues.push(raw::Finding::DictionaryAtomsUnmatched {
            residue: residue.key.id(self.model_id),
            component_id: residue.key.component_id.clone(),
            atoms,
        });
    }

    /// The charges the complete Chemical Component Dictionary gives a
    /// residue of a component without a template ([`DictionaryCharges`]),
    /// by atom: atoms it charges, with `None` where it states the charge as
    /// unknown, and the charges, by atom name, that the atom's bonds cannot
    /// hold, which do not apply. They apply to atoms whose charge neither the
    /// source, its block's component atom table, nor a bonded hydrogen
    /// states. `None` when the residue's
    /// component has a template or no entry, or no atom takes a charge from
    /// it; also when the entry does not name each of the residue's atoms
    /// with its element, hydrogens aside, which is reported.
    fn dictionary_charges(
        &mut self,
        residue: &ResidueAtoms,
        id: &raw::SourceResidueId,
    ) -> Result<DictionaryResidueCharges, FormatError> {
        // A mismatch with the caller's dictionary is reported by now.
        if self.residue_template(residue).is_some()
            || self
                .catalog
                .dictionary_template(residue)
                .is_some_and(|component| !component.fits(residue.names()))
        {
            return Ok((None, Vec::new()));
        }
        let Some(entry) = DictionaryCharges::get(&residue.key.component_id) else {
            return Ok((None, Vec::new()));
        };
        let block = self
            .catalog
            .component_charges
            .get(&normalized(&residue.key.component_id));
        let mut open = Vec::new();
        for site in &residue.sites {
            if site.stated_charge.is_none()
                && !block.is_some_and(|atoms| atoms.contains_key(&site.name))
                && self.hydrogen_neighbours(site.atom)? == 0
            {
                open.push(site);
            }
        }
        if open.is_empty() {
            return Ok((None, Vec::new()));
        }
        let atoms = entry
            .atoms()
            .map(|atom| (atom.name(), atom))
            .collect::<BTreeMap<_, _>>();
        let unmatched = residue
            .sites
            .iter()
            .filter(|site| match atoms.get(site.name.as_str()) {
                Some(atom) => atom.element() != site.element,
                None => !is_hydrogen(site.element),
            })
            .map(|site| site.name.clone())
            .collect::<Vec<_>>();
        if !unmatched.is_empty() {
            self.issues.push(raw::Finding::DictionaryAtomsUnmatched {
                residue: id.clone(),
                component_id: residue.key.component_id.clone(),
                atoms: unmatched,
            });
            return Ok((None, Vec::new()));
        }
        let mut charges = BTreeMap::new();
        let mut unheld = Vec::new();
        for site in open {
            match atoms
                .get(site.name.as_str())
                .map(|atom| atom.formal_charge())
            {
                None | Some(Some(0)) => {}
                Some(Some(charge)) if !holds_charge(self.graph, site.atom, charge) => {
                    unheld.push((site.name.clone(), charge));
                }
                Some(charge) => {
                    charges.insert(site.atom, charge);
                }
            }
        }
        Ok((Some(charges), unheld))
    }

    fn add_bond(
        &mut self,
        left: AtomIndex,
        right: AtomIndex,
        order: SourceBondOrder,
        source: raw::BondEvidence,
    ) -> Result<(), FormatError> {
        add_bond_if_missing(self.graph, left, right, order, self.source_aromatic_bonds)?;
        record_evidence(self.evidence, left, right, source);
        Ok(())
    }

    /// Adds the bonds records state within a templated residue before the
    /// template's bonds. A bond between two template atoms that the template
    /// lacks is added and reported. A stated order that the template does not
    /// give is added too, and the stated template bonds are returned, to be
    /// checked against the template or variant the residue takes. The
    /// template gives the other bonds their orders.
    fn add_checked_listed_bonds(
        &mut self,
        residue: &ResidueAtoms,
        component: &Component,
        matched: &BTreeMap<usize, AtomIndex>,
        listed: &[&ListedBond],
    ) -> Result<Vec<StatedBond>, FormatError> {
        let index_of = matched
            .iter()
            .map(|(&index, &atom)| (atom, index))
            .collect::<BTreeMap<_, _>>();
        let mut stated = Vec::new();
        for bond in listed {
            let [left, right] = bond.atoms;
            let (Some(&a), Some(&b)) = (index_of.get(&left), index_of.get(&right)) else {
                continue;
            };
            if self
                .graph
                .require_bond_between(left, right)
                .map_err(interpret_error)?
                .is_some()
            {
                continue;
            }
            let template_bond = template_bond(component, [a, b]);
            let names = [left, right].map(|atom| {
                residue
                    .site(atom)
                    .expect("listed atoms are residue sites")
                    .name
                    .clone()
            });
            match template_bond {
                None => self.issues.push(raw::Finding::BondNotInTemplate {
                    residue: residue.key.id(self.model_id),
                    component_id: residue.key.component_id.clone(),
                    atoms: names,
                }),
                Some(_) if bond.order_source != OrderSource::Stated => continue,
                Some(template_bond) => {
                    let agrees = gives_order(template_bond, bond.order);
                    stated.push(StatedBond {
                        atoms: [left, right],
                        template_atoms: [a, b],
                        names,
                        order: bond.order,
                    });
                    if agrees {
                        continue;
                    }
                }
            }
            self.add_bond(
                left,
                right,
                SourceBondOrder::Localized(bond.order),
                bond.evidence.clone(),
            )?;
            if bond.unstated_metal_bond {
                self.unstated_metal_bonds.push([left, right]);
            }
        }
        Ok(stated)
    }

    /// Reports each stated order of a templated residue that `candidate`,
    /// its template or a variant, does not give.
    fn report_stated_orders(&mut self, templated: &TemplatedResidue<'_>, candidate: &Component) {
        for bond in &templated.stated {
            let Some(template_bond) = candidate_bond(templated.component, candidate, bond) else {
                continue;
            };
            if !gives_order(template_bond, bond.order) {
                self.issues
                    .push(raw::Finding::BondOrderDiffersFromTemplate {
                        residue: templated.key.id(self.model_id),
                        component_id: templated.key.component_id.clone(),
                        atoms: bond.names.clone(),
                        order: bond.order,
                        template_order: template_bond_order(template_bond),
                    });
            }
        }
    }

    /// Adds the listed bonds of a residue that no template or bond table
    /// covers, and reports the residue when records state no order for some
    /// of its bonds between heavy atoms.
    fn add_untemplated_listed_bonds(
        &mut self,
        residue: &ResidueAtoms,
        listed: &[&ListedBond],
    ) -> Result<(), FormatError> {
        let heavy = |atom| {
            residue
                .site(atom)
                .is_some_and(|site| !is_hydrogen(site.element))
        };
        let mut unstated = 0;
        for bond in listed {
            let [left, right] = bond.atoms;
            if self
                .graph
                .require_bond_between(left, right)
                .map_err(interpret_error)?
                .is_some()
            {
                continue;
            }
            self.add_bond(
                left,
                right,
                SourceBondOrder::Localized(bond.order),
                bond.evidence.clone(),
            )?;
            if bond.unstated_metal_bond {
                self.unstated_metal_bonds.push([left, right]);
            }
            if bond.order_source == OrderSource::Unstated {
                if heavy(left) && heavy(right) {
                    unstated += 1;
                }
            } else {
                self.stated_orders
                    .insert([left.min(right), left.max(right)]);
            }
        }
        if unstated > 0 {
            self.issues.push(raw::Finding::ResidueBondOrdersUnstated {
                residue: residue.key.id(self.model_id),
                component_id: residue.key.component_id.clone(),
                bonds: unstated,
                neutral_centres: Vec::new(),
            });
        }
        Ok(())
    }

    /// Adds listed bonds between atoms not yet bonded; an existing bond keeps
    /// its order.
    fn add_listed_bonds(&mut self, listed: &[&ListedBond]) -> Result<(), FormatError> {
        for bond in listed {
            let [left, right] = bond.atoms;
            if self
                .graph
                .require_bond_between(left, right)
                .map_err(interpret_error)?
                .is_some()
            {
                continue;
            }
            self.add_bond(
                left,
                right,
                SourceBondOrder::Localized(bond.order),
                bond.evidence.clone(),
            )?;
            if bond.unstated_metal_bond {
                self.unstated_metal_bonds.push([left, right]);
            }
        }
        Ok(())
    }

    /// Decides whether each single bond between a metal and a non-metal of
    /// one residue, which its source states without a type, is covalent or
    /// dative. A donor follows [`DonorBonds::reading`], unless aromatic
    /// bonds awaiting localization join it, as when a pyridine or
    /// cyclopentadienyl ring is given as `AROM` rows. Such donors take the
    /// reading under which the residue's aromatic bonds localize, all
    /// covalent or all dative. Bonds that no reading decides stay covalent,
    /// and the report counts them for each residue.
    fn decide_metal_bonds(
        &mut self,
        residues: &BTreeMap<ResidueKey, ResidueAtoms>,
        residue_of: &BTreeMap<AtomIndex, &ResidueKey>,
    ) -> Result<(), FormatError> {
        let bonds = std::mem::take(&mut self.unstated_metal_bonds)
            .into_iter()
            .map(|[left, right]| [left.min(right), left.max(right)])
            .collect::<BTreeSet<_>>();
        let mut by_residue = BTreeMap::<&ResidueKey, Vec<[AtomIndex; 2]>>::new();
        for pair in bonds {
            if let Some(&key) = residue_of.get(&pair[0]) {
                by_residue.entry(key).or_default().push(pair);
            }
        }
        for (key, pairs) in by_residue {
            raw::poll(self.cancellation)?;
            let residue = &residues[key];
            let hydrogens = residue.sites.iter().any(|site| is_hydrogen(site.element));
            let mut dative = Vec::new();
            let mut aromatic = Vec::new();
            let mut unstated = 0;
            for &pair in &pairs {
                let [left, right] = pair;
                let donor = if raw::is_metal(
                    residue
                        .site(left)
                        .expect("unstated metal bonds join residue sites")
                        .element,
                ) {
                    right
                } else {
                    left
                };
                let mut bonds = DonorBonds::default();
                for (id, bond) in self
                    .graph
                    .require_incident_bonds(donor)
                    .map_err(interpret_error)?
                {
                    let partner = bond.other_atom(donor);
                    if pairs.contains(&[donor.min(partner), donor.max(partner)]) {
                        bonds.add_undecided();
                    } else {
                        bonds.add(bond.order(), self.source_aromatic_bonds.contains(&id));
                    }
                }
                let atom = self.graph.require_atom(donor).map_err(interpret_error)?;
                match bonds.reading(atom, hydrogens) {
                    None => aromatic.push(pair),
                    Some(MetalBondReading::Covalent) => {}
                    Some(MetalBondReading::Dative) => dative.push(pair),
                    Some(MetalBondReading::Unstated) => unstated += 1,
                }
            }
            if !aromatic.is_empty() {
                match self.aromatic_metal_bonds_dative(residue, &aromatic)? {
                    Some(true) => dative.extend(aromatic),
                    Some(false) => {}
                    None => unstated += aromatic.len(),
                }
            }
            for [left, right] in dative {
                let bond = self
                    .graph
                    .require_bond_between(left, right)
                    .map_err(interpret_error)?
                    .expect("an unstated metal bond was added");
                self.graph
                    .set_bond_order(bond, BondOrder::Dative)
                    .map_err(interpret_error)?;
            }
            if unstated > 0 {
                self.issues.push(raw::Finding::MetalBondsUnstated {
                    residue: key.id(self.model_id),
                    bonds: unstated,
                });
            }
        }
        Ok(())
    }

    /// Whether the metal bonds of aromatic donors in `residue` are dative:
    /// `Some(false)` when only the covalent reading lets the residue's
    /// aromatic bonds localize, `Some(true)` when only the dative one does,
    /// and `None` when both or neither do.
    fn aromatic_metal_bonds_dative(
        &self,
        residue: &ResidueAtoms,
        pairs: &[[AtomIndex; 2]],
    ) -> Result<Option<bool>, FormatError> {
        let mut aromatic = BTreeSet::new();
        for &id in self.source_aromatic_bonds.iter() {
            let bond = self.graph.require_bond(id).map_err(interpret_error)?;
            if residue.site(bond.a).is_some() && residue.site(bond.b).is_some() {
                aromatic.insert(id);
            }
        }
        let localizes = |dative: bool| -> Result<bool, FormatError> {
            let mut trial = self.graph.clone();
            if dative {
                for &[left, right] in pairs {
                    let bond = trial
                        .require_bond_between(left, right)
                        .map_err(interpret_error)?
                        .expect("an unstated metal bond was added");
                    trial
                        .set_bond_order(bond, BondOrder::Dative)
                        .map_err(interpret_error)?;
                }
            }
            Ok(localize_source_aromatic_bonds(&mut trial, &aromatic).is_ok())
        };
        Ok(match (localizes(false)?, localizes(true)?) {
            (true, false) => Some(false),
            (false, true) => Some(true),
            _ => None,
        })
    }

    /// Adds the template bonds among matched atoms. Bonds the source states
    /// explicitly outrank the template. A bond to a hydrogen that
    /// [`leaves_out_hydrogen`] excludes is reported; the hydrogens it leaves
    /// without their template bond are returned, to be attached as strays.
    fn add_template_bonds(
        &mut self,
        residue: &ResidueAtoms,
        component: &Component,
        matched: &BTreeMap<usize, AtomIndex>,
    ) -> Result<Vec<AtomIndex>, FormatError> {
        let mut far = Vec::new();
        for bond in component.bonds() {
            let [a, b] = bond.atoms();
            let (Some(&left), Some(&right)) = (matched.get(&a), matched.get(&b)) else {
                continue;
            };
            let sites = [left, right].map(|atom| {
                residue
                    .site(atom)
                    .expect("matched template atoms are residue sites")
            });
            if let Some(index) = sites.iter().position(|site| is_hydrogen(site.element)) {
                let (hydrogen, anchor) = (sites[index], sites[1 - index]);
                let at = |site: &ResidueSite| (site.element, site.point);
                let others = residue
                    .sites
                    .iter()
                    .filter(|other| other.atom != anchor.atom)
                    .map(at);
                if leaves_out_hydrogen(at(hydrogen), at(anchor), others) {
                    self.issues.push(raw::Finding::HydrogenBeyondTemplateBond {
                        residue: residue.key.id(self.model_id),
                        atom_name: hydrogen.name.clone(),
                        anchor_name: anchor.name.clone(),
                    });
                    far.push(hydrogen.atom);
                    continue;
                }
            }
            if self
                .graph
                .require_bond_between(left, right)
                .map_err(interpret_error)?
                .is_some()
            {
                continue;
            }
            self.add_bond(
                left,
                right,
                SourceBondOrder::of_template(bond),
                raw::BondEvidence::Template {
                    component_id: component.id().to_owned(),
                    variant: None,
                },
            )?;
        }
        Ok(far)
    }

    /// Whether a bond of the block's own component table is metal
    /// coordination, which is dative whatever its stated order. A stated
    /// `pdbx_metal_coordination_flag` decides. Otherwise the flag comes from
    /// the component's template, or one of its variants, when it lists the
    /// bond, as charges do. Without one, `None`: the bond has its stated
    /// order, and [`Self::decide_metal_bonds`] decides a single bond between
    /// a metal and a non-metal, as for a PDB `CONECT` record within one
    /// residue. A source and its PDB rendering then give the same bonds.
    fn is_coordination(
        &self,
        bond: &ComponentBond,
        residue: &ResidueAtoms,
        template: Option<&ResidueTemplate<'_>>,
        atoms: [AtomIndex; 2],
    ) -> Option<bool> {
        if bond.coordination.is_some() {
            return bond.coordination;
        }
        let elements = atoms.map(|atom| {
            residue
                .site(atom)
                .expect("component-table atoms are residue sites")
                .element
        });
        template.and_then(|template| {
            std::iter::once(template.component)
                .chain(template.variants.iter().copied())
                .find_map(|component| template_coordination(component, bond, elements))
        })
    }

    /// Bonds every pair of a residue's atoms within covalent bonding
    /// distance, when the caller allows it.
    fn infer_residue_bonds(&mut self, residue: &ResidueAtoms) -> Result<(), FormatError> {
        if !self.catalog.infer_bonds_from_distance {
            return Err(structure_error(
                DiagnosticKind::Unsupported,
                residue.sites.first().map(|site| site.line),
                format!(
                    "Component {:?} has no template or bond table. Supply a template or turn on distance inference.",
                    residue.key.component_id
                ),
            ));
        }
        let mut bonds = 0;
        for (index, left) in residue.sites.iter().enumerate() {
            // The pair scan is quadratic in a residue's sites, so each row polls.
            raw::poll(self.cancellation)?;
            for right in &residue.sites[index + 1..] {
                if within_bonding_distance((left.element, left.point), (right.element, right.point))
                    && self
                        .graph
                        .require_bond_between(left.atom, right.atom)
                        .map_err(interpret_error)?
                        .is_none()
                {
                    self.add_bond(
                        left.atom,
                        right.atom,
                        SourceBondOrder::Localized(BondOrder::Single),
                        raw::BondEvidence::Distance,
                    )?;
                    bonds += 1;
                }
            }
        }
        self.issues.push(raw::Finding::ResidueBondsInferred {
            residue: residue.key.id(self.model_id),
            component_id: residue.key.component_id.clone(),
            bonds,
            neutral_centres: Vec::new(),
        });
        Ok(())
    }

    /// Links the residues of each copy of a branched entity as its
    /// `_pdbx_entity_branch_link` rows state: both ends lie in the same asym,
    /// which `_pdbx_branch_scheme` lists, and the linking atoms within bonding
    /// distance. A longer gap is a reported break, as between polymer
    /// residues.
    fn apply_branch_links(
        &mut self,
        residues: &BTreeMap<ResidueKey, ResidueAtoms>,
    ) -> Result<(), FormatError> {
        for link in &self.catalog.branch_links {
            raw::poll(self.cancellation)?;
            let asyms = self
                .catalog
                .branch_sites
                .iter()
                .filter(|site| site.entity_id == link.entity_id)
                .map(|site| site.asym_id.as_str())
                .collect::<BTreeSet<_>>();
            for asym_id in asyms {
                let resolve = |number| {
                    resolve_branch_residue(residues, self.catalog, &link.entity_id, asym_id, number)
                };
                let (Some(left), Some(right)) = (resolve(link.number_1), resolve(link.number_2))
                else {
                    continue;
                };
                let (Some(&left_atom), Some(&right_atom)) =
                    (left.atoms.get(&link.atom_1), right.atoms.get(&link.atom_2))
                else {
                    continue;
                };
                let (left_site, right_site) = (
                    left.site(left_atom)
                        .expect("linking atom is a residue site"),
                    right
                        .site(right_atom)
                        .expect("linking atom is a residue site"),
                );
                if within_bonding_distance(
                    (left_site.element, left_site.point),
                    (right_site.element, right_site.point),
                ) {
                    self.add_bond(
                        left_atom,
                        right_atom,
                        link.order,
                        raw::BondEvidence::BranchLink,
                    )?;
                } else {
                    self.issues.push(raw::Finding::ChainBreak {
                        residue: left.key.id(self.model_id),
                        next: right.key.id(self.model_id),
                    });
                }
            }
        }
        Ok(())
    }

    /// Links residues adjacent in sequence within one chain: peptide `C`-`N`
    /// or nucleotide `O3'`-`P`, accepted only within bonding distance. The
    /// polymer type comes from `_entity_poly`, or from the residues'
    /// templates when the source does not describe the entity. A link one of
    /// whose atoms a connection record bonds to an atom of another residue,
    /// as in an isopeptide, is not made, and the report names it. Neither is
    /// one whose atoms are missing; the report names it when each residue
    /// has a linking atom and no bond joins them, so that models without
    /// backbone atoms, such as CA-only or coarse-grained ones, and runs of
    /// waters and ions are not reported. Entities whose `_entity_poly`
    /// states a nonstandard linkage take the same rule: the flag does not
    /// say which links differ.
    fn apply_polymer_links(
        &mut self,
        residues: &BTreeMap<ResidueKey, ResidueAtoms>,
    ) -> Result<(), FormatError> {
        for (step, pair) in adjacent_residues(&polymer_places(residues))
            .into_iter()
            .enumerate()
        {
            raw::poll_every(self.cancellation, step)?;
            let [left, right] = pair.map(|key| &residues[key]);
            let declared = left
                .key
                .entity_id
                .as_ref()
                .and_then(|entity| self.catalog.polymer_types.get(entity));
            let link = match declared {
                Some(kind) if is_polypeptide(kind) => Some(PolymerLink::Peptide),
                Some(kind) if is_nucleic_acid(kind) => Some(PolymerLink::Nucleotide),
                Some(_) => None,
                None => undeclared_link(
                    self.catalog.templates.sources(),
                    [&left.key.component_id, &right.key.component_id],
                ),
            };
            let Some(link) = link else {
                continue;
            };
            let site = |atom| {
                left.site(atom)
                    .or_else(|| right.site(atom))
                    .expect("linking atom is a residue site")
            };
            let outcome = standard_link(
                link,
                |name| left.atoms.get(name).copied(),
                |name| right.atoms.get(name).copied(),
                |atom, partner| {
                    let residue = if left.site(atom).is_some() {
                        left
                    } else {
                        right
                    };
                    self.bonded_elsewhere(atom, residue, partner)
                },
                |left_atom, right_atom| {
                    let (left_site, right_site) = (site(left_atom), site(right_atom));
                    within_bonding_distance(
                        (left_site.element, left_site.point),
                        (right_site.element, right_site.point),
                    )
                },
            )?;
            let issue = match outcome {
                StandardLink::Linked([left_atom, right_atom]) => {
                    self.add_bond(
                        left_atom,
                        right_atom,
                        SourceBondOrder::Localized(BondOrder::Single),
                        raw::BondEvidence::PolymerLink,
                    )?;
                    continue;
                }
                StandardLink::Missing => {
                    if !has_linking_atom(left)
                        || !has_linking_atom(right)
                        || self.residues_bonded(left, right)?
                    {
                        continue;
                    }
                    raw::Finding::LinkingAtomMissing {
                        residue: left.key.id(self.model_id),
                        next: right.key.id(self.model_id),
                    }
                }
                StandardLink::Skipped => raw::Finding::PolymerLinkSkipped {
                    residue: left.key.id(self.model_id),
                    next: right.key.id(self.model_id),
                },
                StandardLink::TooFar => raw::Finding::ChainBreak {
                    residue: left.key.id(self.model_id),
                    next: right.key.id(self.model_id),
                },
            };
            self.issues.push(issue);
        }
        Ok(())
    }

    /// Whether a bond joins an atom of `left` to one of `right`.
    fn residues_bonded(
        &self,
        left: &ResidueAtoms,
        right: &ResidueAtoms,
    ) -> Result<bool, FormatError> {
        for site in &left.sites {
            if self
                .graph
                .require_neighbors(site.atom)
                .map_err(interpret_error)?
                .any(|neighbor| right.site(neighbor).is_some())
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether a bond joins `atom` of `residue` to an atom of another residue
    /// than `partner`. Metal coordination, a dative bond, leaves the atom
    /// free to link.
    fn bonded_elsewhere(
        &self,
        atom: AtomIndex,
        residue: &ResidueAtoms,
        partner: AtomIndex,
    ) -> Result<bool, FormatError> {
        Ok(self
            .graph
            .require_incident_bonds(atom)
            .map_err(interpret_error)?
            .filter(|(_, bond)| bond.order() != BondOrder::Dative)
            .map(|(_, bond)| bond.other_atom(atom))
            .any(|neighbor| neighbor != partner && residue.site(neighbor).is_none()))
    }

    /// Bonds each unbonded hydrogen that its template or listed bonds do not
    /// cover. A hydrogen that the template's variants name, or a terminal
    /// hydrogen by convention (see [`terminal_hydrogen_anchors`]), bonds to
    /// the atom its name places it on when that atom lies within bonding
    /// distance; any other bonds to the nearest heavy atom of its residue
    /// within bonding distance, which is reported.
    fn attach_stray_hydrogens(
        &mut self,
        residues: &BTreeMap<ResidueKey, ResidueAtoms>,
        stray_hydrogens: Vec<(ResidueKey, AtomIndex)>,
    ) -> Result<(), FormatError> {
        for (key, hydrogen) in stray_hydrogens {
            // Each hydrogen scans its residue's sites.
            raw::poll(self.cancellation)?;
            let residue = &residues[&key];
            let site = residue
                .site(hydrogen)
                .expect("stray hydrogen is a residue site");
            if self
                .graph
                .require_incident_bonds(hydrogen)
                .map_err(interpret_error)?
                .next()
                .is_some()
            {
                continue;
            }
            if let Some((anchor, evidence)) = self.named_anchor(residue, site) {
                self.add_bond(
                    hydrogen,
                    anchor,
                    SourceBondOrder::Localized(BondOrder::Single),
                    evidence,
                )?;
                continue;
            }
            let Some(heavy) = residue.nearest_heavy(site) else {
                continue;
            };
            self.add_bond(
                hydrogen,
                heavy.atom,
                SourceBondOrder::Localized(BondOrder::Single),
                raw::BondEvidence::HydrogenDistance,
            )?;
            self.issues.push(raw::Finding::HydrogenAttachedByDistance {
                residue: key.id(self.model_id),
                atom_name: site.name.clone(),
                heavy_atom_name: heavy.name.clone(),
            });
        }
        Ok(())
    }

    /// The atom a hydrogen's name places it on, with the evidence: the
    /// atom that every variant naming the hydrogen bonds it to, or a
    /// terminal hydrogen's atom. `None` when the name places it nowhere or
    /// that atom is absent or beyond bonding distance.
    fn named_anchor(
        &self,
        residue: &ResidueAtoms,
        hydrogen: &ResidueSite,
    ) -> Option<(AtomIndex, raw::BondEvidence)> {
        let (component, variants) = self
            .catalog
            .template(&normalized(&residue.key.component_id))?;
        let mut named = variants.iter().filter_map(|variant| {
            let (index, atom) = variant.atom(&hydrogen.name)?;
            if !is_hydrogen(atom.element()) {
                return None;
            }
            let bond = variant
                .bonds()
                .iter()
                .find(|bond| bond.atoms().contains(&index))?;
            let [a, b] = bond.atoms();
            let anchor = variant.atoms()[if a == index { b } else { a }].name();
            Some((anchor, variant.variant()))
        });
        let (anchors, evidence) = match named.next() {
            Some((anchor, variant)) => {
                if named.any(|(other, _)| other != anchor) {
                    return None;
                }
                (
                    vec![anchor],
                    raw::BondEvidence::Template {
                        component_id: component.id().to_owned(),
                        variant: variant.map(str::to_owned),
                    },
                )
            }
            None => (
                terminal_hydrogen_anchors(component.linking(), &hydrogen.name).to_vec(),
                raw::BondEvidence::HydrogenName,
            ),
        };
        let anchor = anchors
            .iter()
            .find_map(|name| residue.atoms.get(*name))
            .and_then(|&atom| residue.site(atom))?;
        within_bonding_distance(
            (hydrogen.element, hydrogen.point),
            (anchor.element, anchor.point),
        )
        .then_some((anchor.atom, evidence))
    }

    /// Sets the formal charges and fixed hydrogens of a templated residue
    /// from the protonation state its hydrogens, links, metal coordination,
    /// and stated charges fit (see [`crate::io::residue_bonds`]), and reports what the
    /// template alone does not give: missing atoms and hydrogens, unknown
    /// template charges, stated charges kept, moved to a resonance form, or
    /// rejected, links to residues the model lacks, and charges the
    /// hydrogens or coordination change. `ends` says whether the residue
    /// has residues before and after it in its polymer chain, `unmodelled`
    /// whether those are residues its sequence lists but the model lacks,
    /// and `assumed` counts the residues, by component, that take an
    /// assumed state for want of hydrogens.
    fn assign_template_charges(
        &mut self,
        templated: &TemplatedResidue<'_>,
        residue: &ResidueAtoms,
        PolymerSides { ends, unmodelled }: PolymerSides,
        assumed: &mut BTreeMap<String, usize>,
    ) -> Result<(), FormatError> {
        let component = templated.component;
        let named = templated
            .matched
            .iter()
            .map(|(&index, &atom)| (component.atoms()[index].name(), atom))
            .collect::<Vec<_>>();
        let evidence = self.residue_evidence(templated, residue)?;
        let has_hydrogens = evidence.has_hydrogens;
        let stated = templated
            .stated
            .iter()
            .map(|bond| {
                (
                    bond.template_atoms
                        .map(|index| component.atoms()[index].name()),
                    bond.order,
                )
            })
            .collect::<Vec<_>>();
        let (chosen, disagrees) = match reader_state(
            component,
            &templated.variants,
            &stated,
            evidence,
            ends,
        ) {
            ReaderState::OrdersExcludeAll => {
                // The stated orders stay, and charges follow from
                // valence. A residue without hydrogens has nothing they
                // disagree with.
                self.report_stated_orders(templated, component);
                if has_hydrogens {
                    self.report_disagreement(templated);
                }
                return self.assign_implied_charges(residue);
            }
            // A dictionary template never makes a residue unreadable.
            ReaderState::Unfit if self.is_dictionary_template(component) => {
                self.report_disagreement(templated);
                return self.assign_implied_charges(residue);
            }
            ReaderState::Unfit => {
                return Err(structure_error(
                        DiagnosticKind::Inconsistent,
                        residue.sites.first().map(|site| site.line),
                        format!(
                            "The hydrogens of a {:?} residue match neither its template nor a protonation variant.",
                            component.id()
                        ),
                    ));
            }
            ReaderState::Chosen { state, disagrees } => (state, disagrees),
        };
        let candidate = chosen.candidate;
        self.report_stated_orders(templated, candidate);
        if candidate.variant().is_some() || chosen.reorders() {
            let stated = templated
                .stated
                .iter()
                .map(|bond| bond.atoms)
                .collect::<Vec<_>>();
            self.apply_state_bonds(&chosen, &named, &stated)?;
        }
        // A candidate the stated orders exclude fits the hydrogens exactly:
        // the model's hydrogens are all the residue has.
        if disagrees {
            self.report_disagreement(templated);
        }
        let atom_of = |name: &str| {
            named
                .iter()
                .find(|(candidate, _)| *candidate == name)
                .map(|&(_, atom)| atom)
                .expect("states cover matched atoms")
        };
        let residue_id = templated.key.id(self.model_id);
        let component_id = component.id().to_owned();
        let mut from_links = Vec::new();
        let (mut from_hydrogens, mut missing, mut coordinated, mut unknown, mut resonance) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for state in &chosen.atoms {
            let atom = atom_of(&state.name);
            let site = residue.site(atom).expect("matched atom is a residue site");
            match state.stated {
                Some(Stated::Kept { derived }) => {
                    self.issues.push(raw::Finding::StatedChargeKept {
                        residue: residue_id.clone(),
                        component_id: component_id.clone(),
                        atom_name: site.name.clone(),
                        stated: state.charge,
                        derived,
                    });
                }
                Some(Stated::Rejected { stated }) => {
                    self.issues.push(raw::Finding::StatedChargeRejected {
                        residue: residue_id.clone(),
                        component_id: component_id.clone(),
                        atom_name: site.name.clone(),
                        stated,
                        kept: state.charge,
                    });
                }
                Some(Stated::Resonance) => {
                    resonance.push((site.name.clone(), state.charge));
                }
                None => {}
            }
            let explicit = self.hydrogen_neighbours(atom)?;
            let mut graph_atom = self.graph.require_atom_mut(atom).map_err(interpret_error)?;
            graph_atom.set_formal_charge(state.charge);
            if let Some(fixed) = state.fixed_hydrogens(explicit) {
                graph_atom.set_hydrogens(fixed);
            }
            if state.from_hydrogens != 0 && state.charge != 0 {
                from_hydrogens.push((site.name.clone(), state.charge));
            }
            if state.from_links != 0 && state.stated.is_none() {
                from_links.push((site.name.clone(), state.charge));
            }
            if state.missing > 0 {
                missing.push(site.name.clone());
            }
            if state.coordinated > 0 {
                coordinated.push(site.name.clone());
            }
            if state.charge_unknown && site.stated_charge.is_none() {
                unknown.push(site.name.clone());
            }
        }
        let changed = chosen
            .atoms
            .iter()
            .any(|state| state.from_hydrogens != 0 && state.stated.is_none());
        if !chosen.without_evidence && (candidate.variant().is_some() || changed) {
            self.issues.push(raw::Finding::ProtonationFromHydrogens {
                residue: residue_id.clone(),
                component_id: component_id.clone(),
                variant: candidate.variant().map(str::to_owned),
                charged_atoms: from_hydrogens,
            });
        }
        let opened_bonds = chosen
            .opened
            .iter()
            .map(|pair| pair.map(|index| candidate.atoms()[index].name().to_owned()))
            .collect::<Vec<_>>();
        if !from_links.is_empty() || !opened_bonds.is_empty() {
            self.issues.push(raw::Finding::LinksExceedTemplate {
                residue: residue_id.clone(),
                component_id: component_id.clone(),
                charged_atoms: from_links,
                opened_bonds,
            });
        }
        if chosen.assumed {
            *assumed.entry(component_id.clone()).or_default() += 1;
        }
        if !resonance.is_empty() {
            self.issues.push(raw::Finding::StatedChargeResonance {
                residue: residue_id.clone(),
                component_id: component_id.clone(),
                charged_atoms: resonance,
            });
        }
        if !missing.is_empty() {
            self.issues.push(raw::Finding::HydrogensMissing {
                residue: residue_id.clone(),
                component_id: component_id.clone(),
                atoms: missing,
            });
        }
        if !coordinated.is_empty() {
            self.issues
                .push(raw::Finding::HydrogenReplacedByCoordination {
                    residue: residue_id.clone(),
                    component_id: component_id.clone(),
                    atoms: coordinated,
                });
        }
        if !unknown.is_empty() {
            self.issues.push(raw::Finding::TemplateChargeUnknown {
                residue: residue_id.clone(),
                component_id: component_id.clone(),
                atoms: unknown,
            });
        }
        let sides = link_sides(component.linking());
        for state in chosen.atoms.iter().filter(|state| state.gap) {
            let name = state.name.as_str();
            let residue = residue_id.clone();
            let component_id = component_id.clone();
            let atom_name = name.to_owned();
            let lacked = sides
                .iter()
                .zip(unmodelled)
                .any(|(names, lacked)| lacked && names.contains(&name));
            self.issues.push(if lacked {
                raw::Finding::PolymerNeighbourUnmodelled {
                    residue,
                    component_id,
                    atom_name,
                }
            } else {
                raw::Finding::PolymerLinkMissing {
                    residue,
                    component_id,
                    atom_name,
                }
            });
        }
        self.report_missing_atoms(templated, &chosen);
        Ok(())
    }

    /// Reports a residue whose stated bond orders no candidate gives with
    /// its hydrogens.
    fn report_disagreement(&mut self, templated: &TemplatedResidue<'_>) {
        self.issues
            .push(raw::Finding::StatedOrdersDisagreeWithHydrogens {
                residue: templated.key.id(self.model_id),
                component_id: templated.component.id().to_owned(),
            });
    }

    /// Reports the template heavy atoms a residue lacks. A leaving atom
    /// that nothing replaces, such as the `OXT` of a C terminus, leaves its
    /// bonded atom without the hydrogen that valence would add, so the
    /// residue does not become another molecule; one whose bonded atom
    /// links across a gap is no terminal atom. A nucleotide without its
    /// whole 5' phosphate is a 5'-hydroxyl terminus, not a residue with
    /// missing atoms.
    fn report_missing_atoms(&mut self, templated: &TemplatedResidue<'_>, chosen: &Protonation<'_>) {
        let component = templated.component;
        let state = |name: &str| chosen.atoms.iter().find(|state| state.name == name);
        let has = |name: &str| state(name).is_some();
        let five_prime_hydroxyl = component.linking() == ComponentLinking::Nucleotide
            && component
                .atom("P")
                .is_some_and(|(_, atom)| !has(atom.name()));
        let mut missing = Vec::new();
        for (index, atom) in component.atoms().iter().enumerate() {
            if is_hydrogen(atom.element()) || templated.matched.contains_key(&index) {
                continue;
            }
            if five_prime_hydroxyl && FIVE_PRIME_PHOSPHATE.contains(&atom.name()) {
                continue;
            }
            if !atom.leaving() {
                missing.push(atom.name().to_owned());
                continue;
            }
            for bond in component.bonds() {
                let [a, b] = bond.atoms();
                let anchor = match (a == index, b == index) {
                    (true, _) => b,
                    (_, true) => a,
                    _ => continue,
                };
                let anchor_name = component.atoms()[anchor].name();
                let Some(anchor_state) = state(anchor_name) else {
                    continue;
                };
                if anchor_state.linked || anchor_state.gap {
                    continue;
                }
                self.issues.push(raw::Finding::TerminalAtomMissing {
                    residue: templated.key.id(self.model_id),
                    component_id: component.id().to_owned(),
                    atom_name: atom.name().to_owned(),
                    anchor: anchor_name.to_owned(),
                });
            }
        }
        if !missing.is_empty() {
            self.issues.push(raw::Finding::AtomsMissing {
                residue: templated.key.id(self.model_id),
                component_id: component.id().to_owned(),
                atoms: missing,
            });
        }
    }

    /// What the model shows about a templated residue's matched heavy
    /// atoms, with their stated charges.
    fn residue_evidence<'c>(
        &self,
        templated: &TemplatedResidue<'c>,
        residue: &ResidueAtoms,
    ) -> Result<ResidueEvidence<'c>, FormatError> {
        let component = templated.component;
        let mut heavy = BTreeMap::new();
        for (&index, &atom) in &templated.matched {
            let site = residue.site(atom).expect("matched atom is a residue site");
            if is_hydrogen(site.element) {
                continue;
            }
            let evidence = self.atom_evidence(site, residue)?;
            heavy.insert(component.atoms()[index].name(), evidence);
        }
        Ok(ResidueEvidence::new(
            component,
            heavy,
            residue.sites.iter().any(|site| is_hydrogen(site.element)),
            templated.key.polymer_position.is_some(),
        ))
    }

    /// What the model shows about one matched heavy atom (see
    /// [`atom_evidence`]).
    fn atom_evidence(
        &self,
        site: &ResidueSite,
        residue: &ResidueAtoms,
    ) -> Result<AtomEvidence, FormatError> {
        let bonded = self
            .graph
            .require_incident_bonds(site.atom)
            .map_err(interpret_error)?
            .map(|(_, bond)| {
                let neighbor = bond.other_atom(site.atom);
                let inside = residue.site(neighbor);
                let hydrogen = inside
                    .filter(|site| is_hydrogen(site.element))
                    .map(|site| self.hydrogen_site(site));
                BondedAtom::new(inside.is_some(), bond.order(), hydrogen)
            });
        let coordination = self.coordination.get(&site.atom).copied().unwrap_or(0);
        Ok(atom_evidence(bonded, coordination, site.stated_charge))
    }

    /// The hydrogens of each heavy atom of a residue, by name: those nearest
    /// to it within bonding distance.
    fn placed_hydrogens<'s>(&self, residue: &'s ResidueAtoms) -> BTreeMap<&'s str, usize> {
        let mut placed = residue
            .sites
            .iter()
            .filter(|site| !is_hydrogen(site.element))
            .map(|site| (site.name.as_str(), Vec::new()))
            .collect::<BTreeMap<_, _>>();
        for site in residue
            .sites
            .iter()
            .filter(|site| is_hydrogen(site.element))
        {
            if let Some(heavy) = residue.nearest_heavy(site) {
                let hydrogens = placed.get_mut(heavy.name.as_str()).expect("a heavy atom");
                hydrogens.push(self.hydrogen_site(site));
            }
        }
        placed
            .into_iter()
            .map(|(name, hydrogens)| (name, hydrogen_sites(hydrogens)))
            .collect()
    }

    fn hydrogen_site<'s>(&self, site: &'s ResidueSite) -> HydrogenSite<'s> {
        let deuterium = self
            .graph
            .atom(site.atom)
            .and_then(|atom| atom.isotope)
            .is_some_and(|isotope| isotope.get() == 2);
        (
            deuterium,
            site.occupancy,
            site.alternate_location.as_deref(),
            Some(site.point),
        )
    }

    /// The hydrogens bonded to an atom.
    fn hydrogen_neighbours(&self, atom: AtomIndex) -> Result<usize, FormatError> {
        Ok(self
            .graph
            .require_neighbors(atom)
            .map_err(interpret_error)?
            .filter(|&neighbor| {
                self.graph
                    .atom(neighbor)
                    .is_some_and(|neighbor| is_hydrogen(neighbor.element))
            })
            .count())
    }

    /// Replaces template bond orders with those of the chosen state, a
    /// variant's and the resonance forms stated charges give, except the
    /// orders records state between the `stated` atom pairs and the bonds
    /// a source states as aromatic, which localization orders from the
    /// charges and hydrogens of the state.
    fn apply_state_bonds(
        &mut self,
        chosen: &Protonation<'_>,
        named: &[(&str, AtomIndex)],
        stated: &[[AtomIndex; 2]],
    ) -> Result<(), FormatError> {
        let variant = chosen.candidate;
        let atom_of = |index: usize| {
            let name = variant.atoms()[index].name();
            named
                .iter()
                .find(|(candidate, _)| *candidate == name)
                .map(|&(_, atom)| atom)
        };
        for bond in variant.bonds() {
            let [a, b] = bond.atoms();
            let (Some(left), Some(right)) = (atom_of(a), atom_of(b)) else {
                continue;
            };
            if stated.contains(&[left, right]) || stated.contains(&[right, left]) {
                continue;
            }
            let Some(existing) = self
                .graph
                .require_bond_between(left, right)
                .map_err(interpret_error)?
            else {
                continue;
            };
            if self.source_aromatic_bonds.contains(&existing) {
                continue;
            }
            let order = chosen
                .bond_order(bond)
                .unwrap_or_else(|| SourceBondOrder::of_template(bond).staged_order());
            self.graph
                .set_order_unsettled(existing, order)
                .map_err(interpret_error)?;
            self.evidence.insert(
                (left.min(right), left.max(right)),
                raw::BondEvidence::Template {
                    component_id: variant.id().to_owned(),
                    variant: variant.variant().map(str::to_owned),
                },
            );
        }
        Ok(())
    }

    /// Reports each hydrogen that has more than one bond.
    fn report_hydrogens_with_several_bonds(
        &mut self,
        residues: &BTreeMap<ResidueKey, ResidueAtoms>,
    ) -> Result<(), FormatError> {
        for residue in residues.values() {
            for site in residue
                .sites
                .iter()
                .filter(|site| is_hydrogen(site.element))
            {
                let bonds = self
                    .graph
                    .require_incident_bonds(site.atom)
                    .map_err(interpret_error)?
                    .count();
                if bonds > 1 {
                    self.issues.push(raw::Finding::HydrogenWithSeveralBonds {
                        residue: residue.key.id(self.model_id),
                        atom_name: site.name.clone(),
                        bonds,
                    });
                }
            }
        }
        Ok(())
    }

    fn report_fragmented_residues(&mut self, residues: &BTreeMap<ResidueKey, ResidueAtoms>) {
        let components = self.graph.connected_components();
        let mut component_of = vec![None; self.graph.atom_slot_count()];
        for (index, component) in components.iter().enumerate() {
            for atom in component {
                component_of[atom.index()] = Some(index);
            }
        }
        for residue in residues.values() {
            let fragments = residue
                .sites
                .iter()
                .filter_map(|site| component_of.get(site.atom.index()).copied().flatten())
                .collect::<BTreeSet<_>>()
                .len();
            if fragments > 1 {
                self.issues.push(raw::Finding::ResidueFragmented {
                    residue: residue.key.id(self.model_id),
                    fragments,
                });
            }
        }
    }
}

/// The residues with a position along a polymer chain, a chain being an
/// asym's part of one entity.
fn polymer_places(
    residues: &BTreeMap<ResidueKey, ResidueAtoms>,
) -> Vec<PolymerPlace<(&str, Option<&str>), &ResidueKey>> {
    residues
        .keys()
        .filter_map(|key| {
            Some(PolymerPlace {
                chain: (key.asym_id.as_str(), key.entity_id.as_deref()),
                position: key.polymer_position?,
                residue: key,
            })
        })
        .collect()
}

/// Matches a residue's atoms to a template's (see [`match_template`]). A
/// strict match fails on an atom that does not fit; a lenient one returns
/// `None`.
fn match_residue(
    residue: &ResidueAtoms,
    component: &Component,
    strict: bool,
) -> Result<Option<TemplateMatch<AtomIndex>>, FormatError> {
    let atoms = residue
        .sites
        .iter()
        .map(|site| (site.name.as_str(), site.element, site));
    let (site, mismatch) = match match_template(component, atoms) {
        Ok(TemplateMatch { matched, strays }) => {
            return Ok(Some(TemplateMatch {
                matched: matched
                    .into_iter()
                    .map(|(index, site)| (index, site.atom))
                    .collect(),
                strays: strays.into_iter().map(|site| site.atom).collect(),
            }))
        }
        Err(_) if !strict => return Ok(None),
        Err(failure) => failure,
    };
    let message = match mismatch {
        Mismatch::Element(index) => format!(
            "Atom {:?} of component {:?} is {} in the model but {} in its template.",
            site.name,
            component.id(),
            site.element.symbol(),
            component.atoms()[index].element().symbol()
        ),
        Mismatch::Repeated(index) => format!(
            "Two atoms of one {:?} residue match template atom {:?}.",
            component.id(),
            component.atoms()[index].name()
        ),
        Mismatch::Unnamed => format!(
            "Atom {:?} is not in component {:?}.",
            site.name,
            component.id()
        ),
    };
    Err(structure_error(
        DiagnosticKind::Inconsistent,
        Some(site.line),
        message,
    ))
}

/// The residue of one asym that a branch scheme row numbers, if modelled.
fn resolve_branch_residue<'a>(
    residues: &'a BTreeMap<ResidueKey, ResidueAtoms>,
    catalog: &ConnectivityCatalog,
    entity_id: &str,
    asym_id: &str,
    number: i32,
) -> Option<&'a ResidueAtoms> {
    catalog
        .branch_sites
        .iter()
        .filter(|site| {
            site.entity_id == entity_id && site.asym_id == asym_id && site.number == number
        })
        .find_map(|site| {
            residues.values().find(|residue| {
                residue.key.asym_id == site.asym_id
                    && residue.key.entity_id.as_deref() == Some(site.entity_id.as_str())
                    && normalized(&residue.key.component_id) == normalized(&site.component_id)
                    && site.author_sequence_id.as_deref().is_none_or(|expected| {
                        residue.key.author_sequence_id.as_deref() == Some(expected)
                    })
            })
        })
}

fn add_bond_if_missing(
    graph: &mut TopologyEditor,
    left: AtomIndex,
    right: AtomIndex,
    source_order: SourceBondOrder,
    source_aromatic_bonds: &mut BTreeSet<crate::topology::BondIndex>,
) -> Result<(), FormatError> {
    let existing = graph
        .require_bond_between(left, right)
        .map_err(interpret_error)?;
    let Some(existing) = existing else {
        let bond = graph
            .add_bond(left, right, source_order.staged_order())
            .map_err(interpret_error)?;
        if source_order == SourceBondOrder::Aromatic {
            source_aromatic_bonds.insert(bond);
        }
        return Ok(());
    };
    let existing_order = graph.require_bond(existing).map_err(interpret_error)?.order;
    let consistent = match source_order {
        SourceBondOrder::Aromatic => source_aromatic_bonds.contains(&existing),
        SourceBondOrder::Localized(order) => {
            !source_aromatic_bonds.contains(&existing) && existing_order == order
        }
    };
    if !consistent {
        let source_order = match source_order {
            SourceBondOrder::Localized(order) => order.to_string(),
            SourceBondOrder::Aromatic => "aromatic".to_owned(),
        };
        return Err(chemistry_error(format!(
            "The bond records give one atom pair two orders: {existing_order} and {source_order}."
        )));
    }
    Ok(())
}

fn component_bond_order(
    value: &str,
    table: &MmcifCategory<'_>,
    row: usize,
) -> Result<SourceBondOrder, FormatError> {
    match value.to_ascii_lowercase().as_str() {
        "sing" | "poly" => Ok(SourceBondOrder::Localized(BondOrder::Single)),
        "doub" | "pi" => Ok(SourceBondOrder::Localized(BondOrder::Double)),
        "trip" => Ok(SourceBondOrder::Localized(BondOrder::Triple)),
        "quad" => Ok(SourceBondOrder::Localized(BondOrder::Quadruple)),
        "arom" | "delo" => Ok(SourceBondOrder::Aromatic),
        other => Err(row_error(
            table,
            row,
            DiagnosticKind::Unsupported,
            format!("The component bond order {other:?} is not supported."),
        )),
    }
}

fn is_yes(value: &str) -> bool {
    matches!(value.to_ascii_lowercase().as_str(), "y" | "yes")
}

fn is_polypeptide(value: &str) -> bool {
    value.to_ascii_lowercase().contains("polypeptide")
}

fn is_nucleic_acid(value: &str) -> bool {
    let value = value.to_ascii_lowercase();
    value.contains("polyribonucleotide") || value.contains("polydeoxyribonucleotide")
}

fn normalized(value: &str) -> String {
    value.to_ascii_uppercase()
}

fn required<'a>(
    table: &'a MmcifCategory<'_>,
    row: usize,
    tag: &str,
) -> Result<&'a str, FormatError> {
    let value = table.value(row, tag).ok_or_else(|| {
        row_error(
            table,
            row,
            DiagnosticKind::InvalidValue,
            format!("The required {tag} is missing."),
        )
    })?;
    value.optional_text().ok_or_else(|| {
        row_error(
            table,
            row,
            DiagnosticKind::InvalidValue,
            format!("The required {tag} is missing."),
        )
    })
}

fn required_i32(table: &MmcifCategory<'_>, row: usize, tag: &str) -> Result<i32, FormatError> {
    required(table, row, tag)?.parse::<i32>().map_err(|_| {
        row_error(
            table,
            row,
            DiagnosticKind::InvalidValue,
            format!("The {tag} value is not a whole number."),
        )
    })
}

fn optional<'a>(table: &'a MmcifCategory<'_>, row: usize, tag: &str) -> Option<&'a str> {
    table
        .value(row, tag)
        .and_then(|value| value.optional_text())
}

fn row_error(
    table: &MmcifCategory<'_>,
    row: usize,
    kind: DiagnosticKind,
    message: impl Into<String>,
) -> FormatError {
    structure_error(kind, table.row_line(row), message)
}

/// Molecule construction failed with `source` as the cause.
fn interpret_error(source: impl std::error::Error + Send + Sync + 'static) -> FormatError {
    chemistry_error("Cannot build the molecule.").with_source(source)
}

fn chemistry_error(message: impl Into<String>) -> FormatError {
    structure_error(DiagnosticKind::Chemistry, None, message)
}

#[cfg(test)]
mod tests;
