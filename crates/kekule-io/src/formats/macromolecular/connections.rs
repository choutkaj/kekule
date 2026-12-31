//! Connection records are typed once per source and resolve against the atoms
//! of each selected coordinate model.
use std::cell::OnceCell;
use std::collections::{BTreeSet, HashMap};
use std::ops::Range;

use kekule_chem::perception::valence::is_metal;
use kekule_core::crystal::{Crystal, SymmetryCopy};
use kekule_core::diagnostics::{Cancellation, FormatError};
use kekule_core::math::DisjointSets;
use kekule_core::molecule::BondOrder;

use super::atom_site::AtomRow;
use super::connectivity::OrderSource;
use super::crystal::{resolve_symmetry_link, DeclaredSymmetryLink};
use super::types::{
    poll, poll_every, BondEvidence, ConnectionResolutionReason, CoordinationReading, Finding,
    StructureInterpretationReport,
};
use super::SourceResidueId;
use crate::formats::residue_bonds::inference::is_coordination;
use crate::formats::residue_bonds::{find_disulfides, DisulfideAtom};

/// A covalent connection record of a source, before a coordinate model is
/// chosen, and the selectors of its two partners.
#[derive(Debug, Clone)]
pub(super) struct DeclaredBond {
    pub(super) connection_id: Option<String>,
    pub(super) connection_type: String,
    pub(super) line: Option<usize>,
    pub(super) order: DeclaredOrder,
    pub(super) partners: [PartnerSpec; 2],
    /// Whether the record lists connectivity only, as PDB `CONECT` does: a
    /// bond an earlier record declares is skipped.
    pub(super) connectivity_only: bool,
    /// The coordinate model whose own records state the bond, as files that
    /// repeat `CONECT` records in every model do; `None` for every model.
    pub(super) model: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum DeclaredOrder {
    /// The order the record states.
    Stated(BondOrder),
    /// A record without a bond type, as PDB `LINK` and `CONECT` records are:
    /// a bond between a metal and a non-metal of different residues is
    /// coordination, and dative; connectivity decides whether a single one
    /// within one residue is dative. Any other bond has the order a listing
    /// convention gives, as `CONECT` records list a double bond twice, or is
    /// single of unknown order.
    ByElements(Option<BondOrder>),
    /// A covalent record that states no order, as an mmCIF `_struct_conn`
    /// row without `pdbx_value_order`: single, of unknown order.
    Unstated,
}

/// The selector of one partner, or why the record cannot identify it.
pub(super) type PartnerSpec = Result<ConnectionPartnerSelector, ConnectionResolutionReason>;

/// A connection resolved to two atoms of the selected model.
#[derive(Debug, Clone)]
pub(super) struct DeclaredConnection {
    /// The partners' source rows, as [`AtomRow::row_index`].
    pub(super) rows: [usize; 2],
    /// The instance of the left atom; both atoms end up in one instance.
    pub(super) instance_key: String,
    pub(super) order: BondOrder,
    /// How the record gives the order.
    pub(super) order_source: OrderSource,
    /// What states the bond: a connection record, or a disulfide no record
    /// states.
    pub(super) evidence: BondEvidence,
    /// Whether both atoms lie in one residue, whose template the bond is
    /// checked against.
    pub(super) within_residue: bool,
    /// A single bond between a metal and a non-metal of one residue that the
    /// record states without a type, covalent or dative.
    pub(super) unstated_metal_bond: bool,
}

/// The resolved records of one coordinate model.
#[derive(Debug, Default)]
pub(super) struct ResolvedConnections {
    pub(super) bonds: Vec<DeclaredConnection>,
    /// The partners of metal coordination records between residues, as
    /// source rows ([`AtomRow::row_index`]) in record order, when they are
    /// read as records ([`CoordinationReading::Record`]): connection
    /// metadata, never bonds, so they do not join molecules.
    pub(super) coordination: Vec<[usize; 2]>,
    /// Records between atoms of two symmetry copies, which are no bonds.
    pub(super) symmetry_links: Vec<DeclaredSymmetryLink>,
}

/// Resolves every record against the selected rows of one coordinate model,
/// uniting the instances that resolved bonds join. A record between two
/// symmetry copies of `crystal` is a link, not a bond.
#[allow(clippy::too_many_arguments)]
pub(super) fn resolve_connections(
    records: &[DeclaredBond],
    rows: &[&AtomRow],
    all_rows: &[AtomRow],
    selected_model: &str,
    crystal: Option<&Crystal>,
    coordination: CoordinationReading,
    union: &mut InstanceUnion,
    report: &mut StructureInterpretationReport,
    cancellation: Option<&Cancellation>,
) -> Result<ResolvedConnections, FormatError> {
    let sites = records
        .iter()
        .any(|bond| (bond.partners.iter().flatten()).any(|selector| selector.site_id.is_some()))
        .then(|| SiteIndex::new(rows, all_rows, selected_model));
    let names = NameIndex::new(rows);
    let mut resolved = ResolvedConnections::default();
    let mut declared = BTreeSet::new();
    // Pairs that coordination records name, recorded once each; and, read as
    // dative bonds, each record's bond with the record.
    let mut recorded = BTreeSet::new();
    let mut coordinating = Vec::new();
    for bond in records {
        // Resolving a partner can scan every row of the model.
        poll(cancellation)?;
        if bond
            .model
            .as_deref()
            .is_some_and(|model| model != selected_model)
        {
            continue;
        }
        let mut resolve = |partner: u8| {
            let resolution = match &bond.partners[usize::from(partner - 1)] {
                Ok(selector) => resolve_partner(
                    selector,
                    rows,
                    all_rows,
                    selected_model,
                    sites.as_ref(),
                    &names,
                ),
                Err(reason) => ConnectionPartnerResolution::Unresolved(reason.clone()),
            };
            report_connection_partner_resolution(resolution, bond, partner, report)
        };
        let left = resolve(1);
        let right = resolve(2);
        let (Some(left), Some(right)) = (left, right) else {
            continue;
        };
        let copies = [0, 1].map(|partner| {
            bond.partners[partner]
                .as_ref()
                .ok()
                .and_then(|selector| selector.copy)
        });
        if copies[0] != copies[1] {
            let link = resolve_symmetry_link(crystal, bond, copies, [left, right], report);
            resolved.symmetry_links.extend(link);
            continue;
        }
        // Partners resolve to selected rows, one per atom, so a row names an
        // atom even where its residue repeats the atom's name.
        let rows = [left.row_index, right.row_index];
        let pair = (rows[0].min(rows[1]), rows[0].max(rows[1]));
        if !declared.insert(pair) && bond.connectivity_only {
            continue;
        }
        let same_residue = left.asym_id == right.asym_id
            && left.residue_key == right.residue_key
            && left.comp_id == right.comp_id;
        let metal_bond = is_metal(left.element) != is_metal(right.element);
        let (order, order_source) = match bond.order {
            DeclaredOrder::Stated(order) => (order, OrderSource::Stated),
            DeclaredOrder::ByElements(_) if metal_bond && !same_residue => {
                (BondOrder::Dative, OrderSource::Convention)
            }
            DeclaredOrder::ByElements(Some(order)) => (order, OrderSource::Convention),
            DeclaredOrder::ByElements(None) | DeclaredOrder::Unstated => {
                (BondOrder::Single, OrderSource::Unstated)
            }
        };
        report.applied_connections += 1;
        // Coordination between residues is recorded rather than bonded
        // unless the caller reads it as dative bonds.
        let coordinates = is_coordination(order) && !same_residue;
        if coordinates && coordination == CoordinationReading::Record {
            if recorded.insert(pair) {
                resolved.coordination.push(rows);
            }
            continue;
        }
        if coordinates {
            coordinating.push((resolved.bonds.len(), bond));
        }
        let unstated_metal_bond = same_residue
            && matches!(bond.order, DeclaredOrder::ByElements(_))
            && order == BondOrder::Single
            && metal_bond;
        if !same_residue {
            union.union(&left.instance_key, &right.instance_key);
        }
        resolved.bonds.push(DeclaredConnection {
            rows,
            instance_key: left.instance_key.clone(),
            order,
            order_source,
            evidence: BondEvidence::Connection {
                connection_id: bond.connection_id.clone(),
                connection_type: bond.connection_type.clone(),
            },
            within_residue: same_residue,
            unstated_metal_bond,
        });
    }
    // A record that bonds a coordinated pair covalently outranks the
    // coordination.
    let pair_of = |connection: &DeclaredConnection| {
        let [a, b] = connection.rows;
        (a.min(b), a.max(b))
    };
    let covalent = (resolved.bonds.iter())
        .filter(|connection| !is_coordination(connection.order))
        .map(pair_of)
        .collect::<BTreeSet<_>>();
    let mut superseded = BTreeSet::new();
    for (index, record) in coordinating {
        if covalent.contains(&pair_of(&resolved.bonds[index])) {
            superseded.insert(index);
            report.findings.push(Finding::CoordinationSuperseded {
                connection_id: record.connection_id.clone(),
                connection_type: record.connection_type.clone(),
                source_line: record.line,
            });
        }
    }
    if !superseded.is_empty() {
        let mut index = 0;
        resolved.bonds.retain(|_| {
            index += 1;
            !superseded.contains(&(index - 1))
        });
    }
    Ok(resolved)
}

fn report_connection_partner_resolution<'a>(
    resolution: ConnectionPartnerResolution<'a>,
    bond: &DeclaredBond,
    partner: u8,
    report: &mut StructureInterpretationReport,
) -> Option<&'a AtomRow> {
    match resolution {
        ConnectionPartnerResolution::Resolved(atom) => Some(atom),
        ConnectionPartnerResolution::Unresolved(reason) => {
            report.findings.push(Finding::ConnectionUnresolved {
                connection_id: bond.connection_id.clone(),
                connection_type: bond.connection_type.clone(),
                partner,
                source_line: bond.line,
                reason,
            });
            None
        }
        ConnectionPartnerResolution::Ambiguous { candidates, reason } => {
            report.findings.push(Finding::ConnectionAmbiguous {
                connection_id: bond.connection_id.clone(),
                connection_type: bond.connection_type.clone(),
                partner,
                source_line: bond.line,
                candidates,
                reason,
            });
            None
        }
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct LabelConnectionSelector {
    pub(super) asym_id: Option<String>,
    pub(super) component_id: Option<String>,
    pub(super) sequence_id: Option<i32>,
    pub(super) atom_id: Option<String>,
    pub(super) alternate_location: Option<String>,
}

impl LabelConnectionSelector {
    fn is_empty(&self) -> bool {
        self.asym_id.is_none()
            && self.component_id.is_none()
            && self.sequence_id.is_none()
            && self.atom_id.is_none()
            && self.alternate_location.is_none()
    }

    fn matches(&self, candidate: &AtomRow) -> bool {
        self.asym_id
            .as_deref()
            .is_none_or(|expected| candidate.label_asym_id.as_deref() == Some(expected))
            && self
                .component_id
                .as_deref()
                .is_none_or(|expected| candidate.label_comp_id.as_deref() == Some(expected))
            && self
                .sequence_id
                .is_none_or(|expected| candidate.label_seq_id == Some(expected))
            && self
                .atom_id
                .as_deref()
                .is_none_or(|expected| candidate.label_atom_name.as_deref() == Some(expected))
            && self
                .alternate_location
                .as_deref()
                .is_none_or(|expected| candidate.alt_id.as_deref() == Some(expected))
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct AuthorConnectionSelector {
    pub(super) asym_id: Option<String>,
    pub(super) component_id: Option<String>,
    pub(super) sequence_id: Option<String>,
    pub(super) atom_id: Option<String>,
    pub(super) insertion_code: Option<String>,
    pub(super) alternate_location: Option<String>,
}

impl AuthorConnectionSelector {
    fn is_empty(&self) -> bool {
        self.asym_id.is_none()
            && self.component_id.is_none()
            && self.sequence_id.is_none()
            && self.atom_id.is_none()
            && self.insertion_code.is_none()
            && self.alternate_location.is_none()
    }

    fn matches(&self, candidate: &AtomRow) -> bool {
        self.asym_id
            .as_deref()
            .is_none_or(|expected| candidate.auth_asym_id.as_deref() == Some(expected))
            && self
                .component_id
                .as_deref()
                .is_none_or(|expected| candidate.auth_comp_id.as_deref() == Some(expected))
            && self
                .sequence_id
                .as_deref()
                .is_none_or(|expected| candidate.auth_seq_id.as_deref() == Some(expected))
            && self
                .atom_id
                .as_deref()
                .is_none_or(|expected| candidate.auth_atom_name.as_deref() == Some(expected))
            && self
                .insertion_code
                .as_deref()
                .is_none_or(|expected| candidate.insertion_code.as_deref() == Some(expected))
            && self
                .alternate_location
                .as_deref()
                .is_none_or(|expected| candidate.alt_id.as_deref() == Some(expected))
    }
}

/// Selects one atom by label and author identity, or by its source record
/// identifier (a PDB atom serial number).
#[derive(Debug, Clone, Default)]
pub(super) struct ConnectionPartnerSelector {
    pub(super) label: LabelConnectionSelector,
    pub(super) author: AuthorConnectionSelector,
    pub(super) site_id: Option<String>,
    /// The symmetry copy the record states for the partner, other than the
    /// model itself.
    pub(super) copy: Option<SymmetryCopy>,
}

impl ConnectionPartnerSelector {
    pub(super) fn is_empty(&self) -> bool {
        self.label.is_empty() && self.author.is_empty() && self.site_id.is_none()
    }

    fn matches(&self, candidate: &AtomRow) -> bool {
        self.label.matches(candidate)
            && self.author.matches(candidate)
            && self
                .site_id
                .as_deref()
                .is_none_or(|expected| candidate.atom_site_id.as_deref() == Some(expected))
    }

    fn explicit_alternate_location(&self) -> Option<&str> {
        self.label
            .alternate_location
            .as_deref()
            .or(self.author.alternate_location.as_deref())
    }
}

#[derive(Debug)]
enum ConnectionPartnerResolution<'a> {
    Resolved(&'a AtomRow),
    Unresolved(ConnectionResolutionReason),
    Ambiguous {
        candidates: usize,
        reason: ConnectionResolutionReason,
    },
}

/// Rows of the selected model by record identifier, for selectors that name
/// one record, such as PDB `CONECT` serial numbers.
struct SiteIndex<'a> {
    selected: HashMap<&'a str, Vec<&'a AtomRow>>,
    model: HashMap<&'a str, Vec<&'a AtomRow>>,
}

impl<'a> SiteIndex<'a> {
    fn new(selected_rows: &[&'a AtomRow], all_rows: &'a [AtomRow], selected_model: &str) -> Self {
        let index = |rows: &mut dyn Iterator<Item = &'a AtomRow>| {
            let mut index = HashMap::<&str, Vec<&AtomRow>>::new();
            for row in rows {
                if let Some(site) = row.atom_site_id.as_deref() {
                    index.entry(site).or_default().push(row);
                }
            }
            index
        };
        Self {
            selected: index(&mut selected_rows.iter().copied()),
            model: index(&mut all_rows.iter().filter(|row| row.model_id == selected_model)),
        }
    }
}

/// Rows by asym and atom name.
type Named<'a> = HashMap<(&'a str, &'a str), Vec<&'a AtomRow>>;

/// Runs of consecutive rows, as ranges of a row list, by key.
type Runs<K> = HashMap<K, Vec<Range<usize>>>;

/// Rows of the selected model by residue and by asym and atom name, under
/// label and under author identity, so that resolving a selector reads only
/// the rows that can match it. Each lookup is built on first use.
struct NameIndex<'a> {
    rows: Vec<&'a AtomRow>,
    label: OnceCell<Named<'a>>,
    author: OnceCell<Named<'a>>,
    /// Runs of rows, as ranges of `rows`, by label asym and sequence number.
    label_residues: OnceCell<Runs<(&'a str, i32)>>,
    /// Runs of rows by author asym and sequence number.
    author_residues: OnceCell<Runs<(&'a str, &'a str)>>,
}

impl<'a> NameIndex<'a> {
    fn new(rows: &[&'a AtomRow]) -> Self {
        Self {
            rows: rows.to_vec(),
            label: OnceCell::new(),
            author: OnceCell::new(),
            label_residues: OnceCell::new(),
            author_residues: OnceCell::new(),
        }
    }

    /// The rows, in source order, among which every row matching `selector`
    /// is, or `None` for a selector stating no asym with a residue or an
    /// atom name. A residue, stated under either identity, narrows the most.
    fn candidates(&self, selector: &ConnectionPartnerSelector) -> Option<Vec<&'a AtomRow>> {
        let (label, author) = (&selector.label, &selector.author);
        if label.sequence_id.is_none() && author.sequence_id.is_some() {
            self.author_rows(author).or_else(|| self.label_rows(label))
        } else {
            self.label_rows(label).or_else(|| self.author_rows(author))
        }
    }

    /// The rows, in source order, among which every row matching `label` is:
    /// its residue's rows, or its atom name's rows within its asym. `None`
    /// for a selector stating neither.
    fn label_rows(&self, label: &LabelConnectionSelector) -> Option<Vec<&'a AtomRow>> {
        let asym = label.asym_id.as_deref()?;
        match (label.sequence_id, label.atom_id.as_deref()) {
            (Some(sequence), _) => {
                let residues = self.label_residues.get_or_init(|| {
                    runs(&self.rows, |row| {
                        row.label_asym_id.as_deref().zip(row.label_seq_id)
                    })
                });
                Some(self.residue_rows(residues.get(&(asym, sequence))))
            }
            (None, Some(atom)) => {
                let names = self.label.get_or_init(|| {
                    names(&self.rows, |row| {
                        row.label_asym_id
                            .as_deref()
                            .zip(row.label_atom_name.as_deref())
                    })
                });
                Some(names.get(&(asym, atom)).cloned().unwrap_or_default())
            }
            (None, None) => None,
        }
    }

    /// [`Self::label_rows`] for an author selector.
    fn author_rows(&self, author: &AuthorConnectionSelector) -> Option<Vec<&'a AtomRow>> {
        let asym = author.asym_id.as_deref()?;
        match (author.sequence_id.as_deref(), author.atom_id.as_deref()) {
            (Some(sequence), _) => {
                let residues = self.author_residues.get_or_init(|| {
                    runs(&self.rows, |row| {
                        row.auth_asym_id.as_deref().zip(row.auth_seq_id.as_deref())
                    })
                });
                Some(self.residue_rows(residues.get(&(asym, sequence))))
            }
            (None, Some(atom)) => {
                let names = self.author.get_or_init(|| {
                    names(&self.rows, |row| {
                        row.auth_asym_id
                            .as_deref()
                            .zip(row.auth_atom_name.as_deref())
                    })
                });
                Some(names.get(&(asym, atom)).cloned().unwrap_or_default())
            }
            (None, None) => None,
        }
    }

    /// The rows of a residue's runs, in source order.
    fn residue_rows(&self, runs: Option<&Vec<Range<usize>>>) -> Vec<&'a AtomRow> {
        runs.into_iter()
            .flatten()
            .flat_map(|run| &self.rows[run.clone()])
            .copied()
            .collect()
    }
}

/// The rows with each key, in source order.
fn names<'a>(
    rows: &[&'a AtomRow],
    key: impl Fn(&'a AtomRow) -> Option<(&'a str, &'a str)>,
) -> Named<'a> {
    let mut names = HashMap::<_, Vec<_>>::new();
    for &row in rows {
        if let Some(key) = key(row) {
            names.entry(key).or_default().push(row);
        }
    }
    names
}

/// The runs of consecutive rows with one key, as ranges of `rows`, by key.
fn runs<'a, K: std::hash::Hash + Eq + Copy>(
    rows: &[&'a AtomRow],
    key: impl Fn(&'a AtomRow) -> Option<K>,
) -> Runs<K> {
    let mut runs = Runs::<K>::new();
    let mut current: Option<(K, usize)> = None;
    for (position, &row) in rows.iter().enumerate() {
        let row_key = key(row);
        if let Some((key, start)) = current {
            if row_key == Some(key) {
                continue;
            }
            runs.entry(key).or_default().push(start..position);
        }
        current = row_key.map(|key| (key, position));
    }
    if let Some((key, start)) = current {
        runs.entry(key).or_default().push(start..rows.len());
    }
    runs
}

fn resolve_partner<'a>(
    selector: &ConnectionPartnerSelector,
    selected_rows: &[&'a AtomRow],
    all_rows: &[AtomRow],
    selected_model: &str,
    sites: Option<&SiteIndex<'a>>,
    names: &NameIndex<'a>,
) -> ConnectionPartnerResolution<'a> {
    let candidates = match (selector.site_id.as_deref(), sites) {
        (Some(site), Some(sites)) => sites
            .selected
            .get(site)
            .into_iter()
            .flatten()
            .copied()
            .filter(|candidate| selector.matches(candidate))
            .collect::<Vec<_>>(),
        _ => match names.candidates(selector) {
            Some(rows) => rows
                .into_iter()
                .filter(|candidate| selector.matches(candidate))
                .collect(),
            None => selected_rows
                .iter()
                .copied()
                .filter(|candidate| selector.matches(candidate))
                .collect(),
        },
    };
    match candidates.as_slice() {
        [candidate] => ConnectionPartnerResolution::Resolved(candidate),
        [] => {
            let omitted = |alternate_location: &str| {
                ConnectionPartnerResolution::Unresolved(
                    ConnectionResolutionReason::AlternateLocationOmitted {
                        alternate_location: alternate_location.to_owned(),
                    },
                )
            };
            if let Some(alternate_location) = selector.explicit_alternate_location() {
                if all_rows.iter().any(|candidate| {
                    candidate.model_id == selected_model && selector.matches(candidate)
                }) {
                    return omitted(alternate_location);
                }
            }
            // A record identifier names one source row, and so its alternate
            // location, without stating it.
            if let (Some(site), Some(sites)) = (selector.site_id.as_deref(), sites) {
                if let Some(alternate_location) = sites
                    .model
                    .get(site)
                    .into_iter()
                    .flatten()
                    .filter(|candidate| selector.matches(candidate))
                    .find_map(|candidate| candidate.alt_id.as_deref())
                {
                    return omitted(alternate_location);
                }
            }
            // Whether any selected row matches, reading only the rows an
            // index narrows the search to where it can.
            let any = |narrowed: Option<Vec<&AtomRow>>, matches: &dyn Fn(&AtomRow) -> bool| {
                match narrowed {
                    Some(rows) => rows.into_iter().any(matches),
                    None => selected_rows.iter().any(|candidate| matches(candidate)),
                }
            };
            if !selector.label.is_empty()
                && !selector.author.is_empty()
                && any(names.label_rows(&selector.label), &|candidate| {
                    selector.label.matches(candidate)
                })
                && any(names.author_rows(&selector.author), &|candidate| {
                    selector.author.matches(candidate)
                })
            {
                return ConnectionPartnerResolution::Unresolved(
                    ConnectionResolutionReason::ConflictingLabelAndAuthorSelectors,
                );
            }
            ConnectionPartnerResolution::Unresolved(ConnectionResolutionReason::NoMatchingAtom)
        }
        candidates => ConnectionPartnerResolution::Ambiguous {
            candidates: candidates.len(),
            reason: ConnectionResolutionReason::MultipleMatchingAtoms,
        },
    }
}

#[derive(Debug)]
/// Instance keys united into molecules; each set's root is its smallest
/// key.
pub(super) struct InstanceUnion {
    indices: HashMap<String, usize>,
    keys: Vec<String>,
    sets: DisjointSets,
}

impl InstanceUnion {
    pub(super) fn new<'a>(keys: impl IntoIterator<Item = &'a str>) -> Self {
        let mut union = Self {
            indices: HashMap::new(),
            keys: Vec::new(),
            sets: DisjointSets::default(),
        };
        for key in keys {
            union.index(key);
        }
        union
    }

    fn index(&mut self, key: &str) -> usize {
        if let Some(&index) = self.indices.get(key) {
            return index;
        }
        let index = self.sets.add();
        self.indices.insert(key.to_owned(), index);
        self.keys.push(key.to_owned());
        index
    }

    fn root(&mut self, key: &str) -> usize {
        let index = self.index(key);
        self.sets.find(index)
    }

    /// The root key of `key`'s set.
    pub(super) fn find(&mut self, key: &str) -> &str {
        let root = self.root(key);
        &self.keys[root]
    }

    pub(super) fn union(&mut self, left: &str, right: &str) {
        let left_root = self.root(left);
        let right_root = self.root(right);
        if self.keys[left_root] < self.keys[right_root] {
            self.sets.union_into(left_root, right_root);
        } else {
            self.sets.union_into(right_root, left_root);
        }
    }
}

/// Bonds the `SG` atoms of two cysteines that lie within bonding distance,
/// when no record bonds either atom to another residue and neither carries a
/// hydrogen. Each `SG` takes its nearest partner, closest pairs first. The
/// bonds join the cysteines' instances and are reported.
pub(super) fn infer_disulfides(
    rows: &[&AtomRow],
    bonds: &mut Vec<DeclaredConnection>,
    coordination: &[[usize; 2]],
    union: &mut InstanceUnion,
    report: &mut StructureInterpretationReport,
    cancellation: Option<&Cancellation>,
) -> Result<(), FormatError> {
    // An SG that a record links or coordinates outside its residue already
    // has its partner.
    let residue_of = rows
        .iter()
        .map(|&row| (row.row_index, (&row.asym_id, &row.residue_key)))
        .collect::<HashMap<_, _>>();
    let linked = bonds
        .iter()
        .filter(|bond| {
            let [left, right] = bond.rows.map(|row| residue_of.get(&row));
            left.is_none() || left != right
        })
        .flat_map(|bond| bond.rows)
        .collect::<BTreeSet<_>>();
    let coordinated = coordination.iter().flatten().collect::<BTreeSet<_>>();
    let atoms = rows.iter().filter_map(|&row| {
        Some(DisulfideAtom {
            residue: (row.asym_id.as_str(), row.residue_key.as_str()),
            component: &row.comp_id,
            name: &row.atom_name,
            element: row.element,
            order: row.row_index,
            point: row.point?,
        })
    });
    let mut step = 0;
    let pairs = find_disulfides(
        atoms,
        |row| linked.contains(&row) || coordinated.contains(&row),
        || {
            step += 1;
            poll_every(cancellation, step)
        },
    )?;
    if pairs.is_empty() {
        return Ok(());
    }
    let row_of = rows
        .iter()
        .map(|&row| (row.row_index, row))
        .collect::<HashMap<_, _>>();
    for [left, right] in pairs {
        let (left, right) = (row_of[&left], row_of[&right]);
        union.union(&left.instance_key, &right.instance_key);
        bonds.push(DeclaredConnection {
            rows: [left.row_index, right.row_index],
            instance_key: left.instance_key.clone(),
            order: BondOrder::Single,
            order_source: OrderSource::Stated,
            evidence: BondEvidence::Disulfide,
            within_residue: false,
            unstated_metal_bond: false,
        });
        report.findings.push(Finding::DisulfideInferred {
            residues: [SourceResidueId::of(left), SourceResidueId::of(right)],
        });
    }
    Ok(())
}
