//! Builds molecules, provenance, and the topology hierarchy from the selected
//! atom rows of one coordinate model.
use super::types::{poll, poll_every};
use crate::mmcif::cif::structure_error;
use crate::provenance::{AtomProvenance, EntityKind};
use kekule_chem::bond_orders::{
    covalent_bonding_radius, COVALENT_BOND_TOLERANCE_ANGSTROM, MIN_COVALENT_BOND_DISTANCE_ANGSTROM,
};
use kekule_core::diagnostics::{Cancellation, DiagnosticKind, FormatError};
use kekule_core::topology::ResidueLabels;
use std::collections::{BTreeMap, HashMap};

use kekule_chem::normalization::{canonicalize_molecule_for_publication, finish_draft};
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::math::{bounding_box, Point3, PointGrid};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};
use kekule_core::units::LengthUnit;
use kekule_core::{
    molecule::{Atom, Element},
    stereo::StereoElement,
};

use super::atom_site::AtomRow;
use super::connections::{DeclaredConnection, InstanceUnion};
use super::connectivity::{record_evidence, BondEvidenceMap, ListedBond, OrderSource};
use super::types::{BondEvidence, BondProvenance, StructureInterpretationReport};
use crate::components::structure_element_symbol;
use crate::formats::staged_coordinates::{missing_position, StagedCoordinates};

#[derive(Debug)]
pub(super) struct MoleculeGroup {
    /// The instance union root shared by every row.
    root: String,
    /// The group's rows, as indices into the selected rows.
    rows: Vec<usize>,
}

impl MoleculeGroup {
    pub(super) fn root(&self) -> &str {
        &self.root
    }
}

pub(super) fn group_rows(
    rows: &[AtomRow],
    union: &mut InstanceUnion,
    polymer_asym_order: &BTreeMap<String, usize>,
    cancellation: Option<&Cancellation>,
) -> Result<Vec<MoleculeGroup>, FormatError> {
    let mut group_indices = BTreeMap::<String, usize>::new();
    let mut groups = Vec::new();
    // Rows of one instance usually follow each other, so its group is looked
    // up once per run of them.
    let mut last: Option<(String, usize)> = None;
    for (step, row) in rows.iter().enumerate() {
        poll_every(cancellation, step)?;
        let index = match &last {
            Some((key, index)) if *key == row.instance_key => *index,
            _ => {
                let root = union.find(&row.instance_key);
                let index = match group_indices.get(root) {
                    Some(&index) => index,
                    None => {
                        group_indices.insert(root.to_owned(), groups.len());
                        groups.push(MoleculeGroup {
                            root: root.to_owned(),
                            rows: Vec::new(),
                        });
                        groups.len() - 1
                    }
                };
                last = Some((row.instance_key.clone(), index));
                index
            }
        };
        groups[index].rows.push(step);
    }
    for group in &mut groups {
        poll(cancellation)?;
        group.rows.sort_by_cached_key(|&row| {
            polymer_asym_order
                .get(&rows[row].asym_id)
                .copied()
                .unwrap_or(usize::MAX)
        });
    }
    groups.sort_by_cached_key(|group| {
        group
            .rows
            .iter()
            .filter_map(|&row| polymer_asym_order.get(&rows[row].asym_id).copied())
            .min()
            .unwrap_or(usize::MAX)
    });
    Ok(groups)
}

pub(super) struct BuiltMolecule {
    pub(super) editor: TopologyEditor,
    pub(super) coordinates: StagedCoordinates,
    pub(super) provenance: BuiltMoleculeProvenance,
    evidence: BondEvidenceMap,
    /// Bonds connection records state within one residue, which the
    /// connectivity resolver checks against the residue's template.
    listed: Vec<ListedBond>,
}

#[derive(Clone)]
pub(super) struct BuiltMoleculeProvenance {
    coordinate_model_id: String,
    atoms: Vec<BuiltAtomProvenance>,
}

#[derive(Clone)]
struct BuiltAtomProvenance {
    atom: AtomIndex,
    element: Element,
    point: Point3,
    stated_charge: Option<i8>,
    type_symbol: String,
    source_line: usize,
    source_order: usize,
    atom_site_id: Option<String>,
    label_atom_name: Option<String>,
    atom_name: String,
    auth_atom_name: Option<String>,
    label_component_id: Option<String>,
    component_id: String,
    auth_component_id: Option<String>,
    label_asym_id: Option<String>,
    asym_id: String,
    auth_asym_id: Option<String>,
    entity_id: Option<String>,
    entity_kind: EntityKind,
    residue_key: String,
    label_sequence_id: Option<i32>,
    polymer_position: Option<i32>,
    author_sequence_id: Option<String>,
    insertion_code: Option<String>,
    occurrence: Option<usize>,
    selected_alternate_location: Option<String>,
    occupancy: Option<f64>,
    b_factor: Option<f64>,
}

impl BuiltAtomProvenance {
    fn into_provenance(self) -> AtomProvenance {
        AtomProvenance {
            type_symbol: self.type_symbol,
            source_line: self.source_line,
            source_order: self.source_order,
            atom_site_id: self.atom_site_id,
            atom_name: self.atom_name,
            label_component_id: self.label_component_id,
            component_id: self.component_id,
            auth_component_id: self.auth_component_id,
            label_asym_id: self.label_asym_id,
            asym_id: self.asym_id,
            auth_asym_id: self.auth_asym_id,
            entity_id: self.entity_id,
            entity_kind: self.entity_kind,
            residue_key: self.residue_key,
            label_sequence_id: self.label_sequence_id,
            author_sequence_id: self.author_sequence_id,
            insertion_code: self.insertion_code,
            occurrence: self.occurrence,
            selected_alternate_location: self.selected_alternate_location,
        }
    }
}

impl BuiltMolecule {
    pub(super) fn complete_connectivity(
        &mut self,
        catalog: &super::connectivity::ConnectivityCatalog,
        coordinated: &HashMap<usize, usize>,
        report: &mut StructureInterpretationReport,
        cancellation: Option<&Cancellation>,
    ) -> Result<(), FormatError> {
        let Self {
            editor,
            provenance,
            evidence,
            listed,
            ..
        } = self;
        // Metal coordination records between residues, by the source order of
        // the atoms they name.
        let coordination = if coordinated.is_empty() {
            BTreeMap::new()
        } else {
            provenance
                .atoms
                .iter()
                .filter_map(|atom| {
                    coordinated
                        .get(&atom.source_order)
                        .map(|&records| (atom.atom, records))
                })
                .collect::<BTreeMap<_, _>>()
        };
        let atoms = provenance
            .atoms
            .iter()
            .map(|atom| super::connectivity::StagedAtomProvenance {
                atom: atom.atom,
                atom_name: &atom.atom_name,
                component_id: &atom.component_id,
                asym_id: &atom.asym_id,
                author_asym_id: super::altloc::SourceResidueId::naming_chain(
                    atom.label_asym_id.as_deref(),
                    atom.label_sequence_id,
                    atom.auth_asym_id.as_deref(),
                ),
                entity_id: atom.entity_id.as_deref(),
                label_sequence_id: atom.label_sequence_id,
                polymer_position: atom.polymer_position,
                author_sequence_id: atom.author_sequence_id.as_deref(),
                insertion_code: atom.insertion_code.as_deref(),
                occurrence: atom.occurrence,
                element: atom.element,
                point: atom.point,
                line: atom.source_line,
                stated_charge: atom.stated_charge,
                occupancy: atom.occupancy,
                alternate_location: atom.selected_alternate_location.as_deref(),
            });
        super::connectivity::complete_editor_connectivity(
            catalog,
            editor,
            atoms,
            listed,
            &coordination,
            &provenance.coordinate_model_id,
            evidence,
            &mut report.findings,
            cancellation,
        )?;
        poll(cancellation)?;
        // Close contacts that no evidence bonds, counted once every bond is known.
        let sites = provenance
            .atoms
            .iter()
            .map(|atom| (atom.atom, atom.element, atom.point, atom.source_line))
            .collect::<Vec<_>>();
        let candidates = count_bond_candidates(editor, &sites, cancellation)?;
        report.connectivity_candidates += candidates;
        Ok(())
    }

    /// Canonicalizes the group's chemistry for publication and pairs each of
    /// its bonds with its evidence.
    pub(super) fn finish(
        self,
        cancellation: Option<&Cancellation>,
    ) -> Result<FinishedMolecule, FormatError> {
        let Self {
            mut editor,
            coordinates,
            provenance,
            evidence,
            ..
        } = self;
        if editor.is_empty() {
            return Err(structure_error(
                DiagnosticKind::Chemistry,
                None,
                "A molecule group has no atoms.",
            ));
        }
        canonicalize_molecule_for_publication(&mut editor, Some(&coordinates), &[])
            .map_err(graph_error)?;
        poll(cancellation)?;
        let mut bonds = Vec::with_capacity(editor.bond_count());
        for (step, (_, bond)) in editor.bonds().enumerate() {
            poll_every(cancellation, step)?;
            let (left, right) = bond.endpoints();
            let found = evidence
                .get(&(left.min(right), left.max(right)))
                .cloned()
                .ok_or_else(|| {
                    structure_error(
                        DiagnosticKind::Chemistry,
                        None,
                        "A bond has no source record.",
                    )
                })?;
            bonds.push(found);
        }
        Ok(FinishedMolecule {
            editor,
            coordinates,
            atoms: provenance.atoms,
            bonds,
        })
    }
}

/// One molecule group whose chemistry is complete: its draft, coordinates,
/// atoms' provenance, and the evidence of each of its bonds in bond order.
pub(super) struct FinishedMolecule {
    editor: TopologyEditor,
    coordinates: StagedCoordinates,
    atoms: Vec<BuiltAtomProvenance>,
    bonds: Vec<BondEvidence>,
}

/// The topology of one coordinate model and what its atoms carry besides.
pub(super) struct AssembledTopology {
    pub(super) topology: Topology,
    /// The positions in angstroms, in atom order.
    pub(super) positions: Vec<Point3>,
    pub(super) atoms: Vec<Option<AtomProvenance>>,
    pub(super) bonds: Vec<BondProvenance>,
    pub(super) occupancies: Vec<Option<f64>>,
    pub(super) b_factors: Vec<Option<f64>>,
}

/// Joins the finished groups into one topology whose atoms follow their
/// source order, so coordinate files in the source's row order address the
/// same atoms, with the chains and residues the atoms' provenance names.
/// Polymer chains come first, in `polymer_asym_order`; other chains follow in
/// the order of their first atoms, and residues in the order of theirs.
pub(super) fn assemble_topology(
    groups: Vec<FinishedMolecule>,
    polymer_asym_order: &BTreeMap<String, usize>,
    cancellation: Option<&Cancellation>,
) -> Result<AssembledTopology, FormatError> {
    // Every group atom by its source order.
    let mut order = groups
        .iter()
        .enumerate()
        .flat_map(|(group, finished)| {
            finished
                .atoms
                .iter()
                .enumerate()
                .map(move |(slot, atom)| (atom.source_order, group, slot))
        })
        .collect::<Vec<_>>();
    poll(cancellation)?;
    order.sort_unstable();
    let mut editor = TopologyEditor::new();
    // Each group's draft atoms as atoms of the joined draft.
    let mut placed = groups
        .iter()
        .map(|finished| vec![None; finished.editor.atom_count()])
        .collect::<Vec<Vec<Option<AtomIndex>>>>();
    let mut positions = Vec::with_capacity(order.len());
    let mut occupancies = Vec::with_capacity(order.len());
    let mut b_factors = Vec::with_capacity(order.len());
    for (step, &(_, group, slot)) in order.iter().enumerate() {
        poll_every(cancellation, step)?;
        let finished = &groups[group];
        let local = finished.atoms[slot].atom;
        let atom = finished.editor.require_atom(local).map_err(graph_error)?;
        placed[group][local.index()] = Some(editor.add_atom(atom.clone()).map_err(graph_error)?);
        let point = finished
            .coordinates
            .position(local)
            .ok_or_else(|| graph_error(missing_position(local)))?;
        positions.push(point);
        occupancies.push(finished.atoms[slot].occupancy);
        b_factors.push(finished.atoms[slot].b_factor);
    }
    let mut bonds = Vec::new();
    for (finished, placed) in groups.iter().zip(&placed) {
        poll(cancellation)?;
        let atom = |local: AtomIndex| {
            placed[local.index()].ok_or_else(|| {
                structure_error(
                    DiagnosticKind::Chemistry,
                    None,
                    "A bond joins an atom without a source row.",
                )
            })
        };
        let mut bond_ids = vec![None; finished.editor.bond_count()];
        for (step, ((id, bond), evidence)) in
            finished.editor.bonds().zip(&finished.bonds).enumerate()
        {
            poll_every(cancellation, step)?;
            let atoms = [atom(bond.a())?, atom(bond.b())?];
            bond_ids[id.index()] = Some(
                editor
                    .add_bond(atoms[0], atoms[1], bond.order())
                    .map_err(graph_error)?,
            );
            bonds.push(BondProvenance {
                atoms,
                evidence: evidence.clone(),
            });
        }
        let mut elements = BTreeMap::new();
        for (id, element) in finished.editor.stereo_elements() {
            let mut element = StereoElement::new(element.kind.clone());
            element.map_references(
                |atom| placed[atom.index()].expect("stereo names atoms with source rows"),
                |bond| bond_ids[bond.index()].expect("stereo names live bonds"),
            );
            elements.insert(id, editor.add_stereo_element(element).map_err(graph_error)?);
        }
        for (_, group) in finished.editor.stereo_groups() {
            let mut group = group.clone();
            for member in &mut group.members {
                *member = elements[member];
            }
            editor.add_stereo_group(group).map_err(graph_error)?;
        }
    }
    drop(placed);
    let mut atoms = Vec::with_capacity(order.len());
    let mut groups = groups
        .into_iter()
        .map(|finished| finished.atoms.into_iter().map(Some).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for (step, &(_, group, slot)) in order.iter().enumerate() {
        poll_every(cancellation, step)?;
        atoms.push(
            groups[group][slot]
                .take()
                .expect("each atom is placed once"),
        );
    }
    drop(groups);
    build_hierarchy(&mut editor, &atoms, polymer_asym_order, cancellation)?;
    poll(cancellation)?;
    // No atom is deleted, so atom `i` of the draft is atom `i` published.
    let (topology, _) = finish_draft(editor).map_err(graph_error)?;
    Ok(AssembledTopology {
        topology,
        positions,
        atoms: atoms
            .into_iter()
            .map(|atom| Some(atom.into_provenance()))
            .collect(),
        bonds,
        occupancies,
        b_factors,
    })
}

/// Builds the molecule of `group`, whose rows' text moves out of `selected`.
pub(super) fn build_molecule(
    group: MoleculeGroup,
    selected: &mut [AtomRow],
    connections: &[&DeclaredConnection],
    cancellation: Option<&Cancellation>,
) -> Result<BuiltMolecule, FormatError> {
    let MoleculeGroup { rows: indices, .. } = group;
    let rows = RowsOf {
        rows: selected,
        indices: &indices,
    };
    // The rows are the selected ones of one coordinate model, one per atom,
    // even where a residue names several atoms alike; `endpoints` maps the
    // connections' source rows to their atoms.
    let mut endpoints = connections
        .iter()
        .flat_map(|connection| connection.rows)
        .map(|row| (row, None))
        .collect::<HashMap<usize, Option<usize>>>();
    for (step, row) in rows.iter().enumerate() {
        if let Some(atom) = endpoints.get_mut(&row.row_index) {
            *atom = Some(step);
        }
    }
    let mut editor = TopologyEditor::new();
    let mut atoms = Vec::with_capacity(rows.len());
    for (step, row) in rows.iter().enumerate() {
        poll_every(cancellation, step)?;
        let mut atom = Atom::new(row.element);
        atom = atom.with_isotope(row.isotope.and_then(std::num::NonZeroU16::new));
        atom = atom.with_formal_charge(row.formal_charge.unwrap_or_default());
        atoms.push(editor.add_atom(atom).map_err(graph_error)?);
    }
    let model_id = rows
        .first()
        .map(|row| row.model_id.clone())
        .ok_or_else(|| {
            structure_error(
                DiagnosticKind::Chemistry,
                None,
                "A molecule group has no atoms.",
            )
        })?;
    let mut coordinates = StagedCoordinates::with_atom_capacity(atoms.len(), LengthUnit::Angstrom)
        .map_err(graph_error)?;
    for (step, (row, &atom)) in rows.iter().zip(&atoms).enumerate() {
        poll_every(cancellation, step)?;
        let point = row.point.ok_or_else(|| {
            structure_error(
                DiagnosticKind::InvalidValue,
                Some(row.line),
                format!(
                    "Atom {:?} has no position in the selected model.",
                    row.atom_name
                ),
            )
        })?;
        coordinates.set_position(atom, point).map_err(graph_error)?;
    }
    let mut evidence = BondEvidenceMap::new();
    let mut listed = Vec::<ListedBond>::new();
    let mut listed_pairs = BTreeMap::new();
    for (step, connection) in connections.iter().enumerate() {
        poll_every(cancellation, step)?;
        let [Some(left), Some(right)] = connection.rows.map(|row| endpoints[&row]) else {
            continue;
        };
        let (left, right) = (atoms[left], atoms[right]);
        let source = connection.evidence.clone();
        if connection.within_residue {
            let bond = ListedBond {
                atoms: [left, right],
                order: connection.order,
                order_source: connection.order_source,
                evidence: source,
                unstated_metal_bond: connection.unstated_metal_bond,
            };
            // One bond per pair: a stated order outranks the others, and two
            // stated orders must agree.
            let stated = |bond: &ListedBond| bond.order_source == OrderSource::Stated;
            match listed_pairs.entry((left.min(right), left.max(right))) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(listed.len());
                    listed.push(bond);
                }
                std::collections::btree_map::Entry::Occupied(entry) => {
                    let earlier = &mut listed[*entry.get()];
                    if stated(earlier) && stated(&bond) && earlier.order != bond.order {
                        return Err(structure_error(
                            DiagnosticKind::Inconsistent,
                            None,
                            "Two connection records give one bond different orders.",
                        ));
                    }
                    if stated(&bond) && !stated(earlier) {
                        *earlier = bond;
                    }
                }
            }
            continue;
        }
        record_evidence(&mut evidence, left, right, source);
        if editor
            .require_bond_between(left, right)
            .map_err(graph_error)?
            .is_none()
        {
            editor
                .add_bond(left, right, connection.order)
                .map_err(graph_error)?;
        } else {
            let existing = editor
                .require_bond_between(left, right)
                .map_err(graph_error)?
                .expect("existing bond was found");
            if editor.require_bond(existing).map_err(graph_error)?.order() != connection.order {
                return Err(structure_error(
                    DiagnosticKind::Inconsistent,
                    None,
                    "Two connection records give one bond different orders.",
                ));
            }
        }
    }
    poll(cancellation)?;
    // Each row is its atom's only one, so its text moves into provenance.
    let atom_provenance = atoms
        .iter()
        .enumerate()
        .map(|(index, &atom)| {
            poll_every(cancellation, index)?;
            let row = &mut rows.rows[rows.indices[index]];
            Ok(BuiltAtomProvenance {
                atom,
                element: row.element,
                point: row
                    .point
                    .expect("selected mmCIF atom rows have complete positions"),
                stated_charge: row.formal_charge,
                type_symbol: structure_element_symbol(row.element, row.isotope)
                    .expect("read element symbols name their isotope")
                    .to_owned(),
                source_line: row.line,
                source_order: row.site_order,
                atom_site_id: row.atom_site_id.take(),
                label_atom_name: row.label_atom_name.take(),
                atom_name: std::mem::take(&mut row.atom_name),
                auth_atom_name: row.auth_atom_name.take(),
                label_component_id: row.label_comp_id.take(),
                component_id: std::mem::take(&mut row.comp_id),
                auth_component_id: row.auth_comp_id.take(),
                label_asym_id: row.label_asym_id.take(),
                asym_id: std::mem::take(&mut row.asym_id),
                auth_asym_id: row.auth_asym_id.take(),
                entity_id: row.entity_id.take(),
                entity_kind: row.kind.clone(),
                residue_key: std::mem::take(&mut row.residue_key),
                label_sequence_id: row.label_seq_id,
                polymer_position: row.polymer_position,
                author_sequence_id: row.auth_seq_id.take(),
                insertion_code: row.insertion_code.take(),
                occurrence: row.occurrence,
                selected_alternate_location: row.alt_id.take(),
                occupancy: row.occupancy,
                b_factor: row.b_factor,
            })
        })
        .collect::<Result<_, FormatError>>()?;
    let provenance = BuiltMoleculeProvenance {
        coordinate_model_id: model_id,
        atoms: atom_provenance,
    };
    Ok(BuiltMolecule {
        editor,
        coordinates,
        provenance,
        evidence,
        listed,
    })
}

/// A group's rows within the selected rows, indexable in group order.
struct RowsOf<'a> {
    rows: &'a mut [AtomRow],
    indices: &'a [usize],
}

impl RowsOf<'_> {
    fn first(&self) -> Option<&AtomRow> {
        self.indices.first().map(|&index| &self.rows[index])
    }

    fn len(&self) -> usize {
        self.indices.len()
    }

    fn iter(&self) -> impl Iterator<Item = &AtomRow> {
        self.indices.iter().map(|&index| &self.rows[index])
    }
}

impl std::ops::Index<usize> for RowsOf<'_> {
    type Output = AtomRow;

    fn index(&self, index: usize) -> &AtomRow {
        &self.rows[self.indices[index]]
    }
}

/// The grid cell edge of the bond-candidate search, and the largest cutoff.
const COVALENT_BOND_CELL_ANGSTROM: f64 = 2.1;

/// Counts atom pairs within covalent bonding distance that are not bonded.
fn count_bond_candidates(
    graph: &TopologyEditor,
    sites: &[(AtomIndex, Element, Point3, usize)],
    cancellation: Option<&Cancellation>,
) -> Result<usize, FormatError> {
    // Coordinates too large to search for bonds fail first, in site order.
    for (step, &(_, _, point, line)) in sites.iter().enumerate() {
        poll_every(cancellation, step)?;
        covalent_bond_cell(point, line)?;
    }
    // No cutoff exceeds the cell edge, so a pair within bonding distance lies
    // in one cell or in two adjacent ones.
    let mut grid = PointGrid::default();
    grid.build(
        sites.iter().map(|site| site.2).zip(0..),
        bounding_box(sites.iter().map(|site| site.2)),
        COVALENT_BOND_CELL_ANGSTROM,
        sites.len(),
    );
    let mut candidates = 0usize;
    let mut count = |left: usize, right: usize| -> Result<(), FormatError> {
        let (left, left_element, left_point, _) = sites[left];
        let (right, right_element, right_point, _) = sites[right];
        let distance_squared = point_distance_squared(left_point, right_point);
        if distance_squared <= MIN_COVALENT_BOND_DISTANCE_ANGSTROM.powi(2) {
            return Ok(());
        }
        let left_radius = covalent_bonding_radius(left_element).0;
        let right_radius = covalent_bonding_radius(right_element).0;
        let cutoff = (left_radius + right_radius + COVALENT_BOND_TOLERANCE_ANGSTROM)
            .min(COVALENT_BOND_CELL_ANGSTROM);
        if distance_squared <= cutoff * cutoff
            && graph
                .require_bond_between(left, right)
                .map_err(graph_error)?
                .is_none()
        {
            candidates += 1;
        }
        Ok(())
    };
    // Each pair is counted once, from its earlier site; pair scans poll once
    // per atom whose partners they visit, since one dense cell can hold many
    // atoms.
    let mut partners = Vec::new();
    for (left, &(_, _, point, _)) in sites.iter().enumerate() {
        poll_every(cancellation, left)?;
        partners.clear();
        grid.for_each_near(&point, |_, right| {
            if right > left {
                partners.push(right);
            }
        });
        for &right in &partners {
            count(left, right)?;
        }
    }
    Ok(candidates)
}

fn covalent_bond_cell(point: Point3, line: usize) -> Result<[i64; 3], FormatError> {
    Ok([
        covalent_bond_cell_axis(point.x, "x", line)?,
        covalent_bond_cell_axis(point.y, "y", line)?,
        covalent_bond_cell_axis(point.z, "z", line)?,
    ])
}

fn covalent_bond_cell_axis(coordinate: f64, axis: &str, line: usize) -> Result<i64, FormatError> {
    let cell = (coordinate / COVALENT_BOND_CELL_ANGSTROM).floor();
    if !cell.is_finite() || cell <= i64::MIN as f64 || cell >= i64::MAX as f64 {
        return Err(structure_error(DiagnosticKind::Limit,
            Some(line),
            format!(
                "The _atom_site.Cartn_{axis} coordinate {coordinate} Å is too large to search for bonds."
            ),
        ));
    }
    Ok(cell as i64)
}

fn point_distance_squared(left: Point3, right: Point3) -> f64 {
    let dx = left.x - right.x;
    let dy = left.y - right.y;
    let dz = left.z - right.z;
    dx * dx + dy * dy + dz * dz
}

/// Places the atoms of `editor`, whose provenance `atoms` holds in atom
/// order, in chains and residues by their source identity, and names them.
fn build_hierarchy(
    editor: &mut TopologyEditor,
    atoms: &[BuiltAtomProvenance],
    polymer_asym_order: &BTreeMap<String, usize>,
    cancellation: Option<&Cancellation>,
) -> Result<(), FormatError> {
    #[derive(Clone)]
    struct ResidueMetadata {
        component_id: String,
        label_component_id: Option<String>,
        author_component_id: Option<String>,
        label_sequence_id: Option<i32>,
        author_sequence_id: Option<String>,
        insertion_code: Option<String>,
        occurrence: Option<usize>,
    }

    // Chains' author identities and residues' metadata, each with its index
    // by key; atoms of one residue mostly follow each other.
    let mut chain_authors = Vec::<Option<String>>::new();
    let mut chain_indices = BTreeMap::<&str, usize>::new();
    let mut residue_metadata = Vec::<ResidueMetadata>::new();
    let mut residue_indices = BTreeMap::<(&str, &str), usize>::new();
    // Each atom's residue, and each residue's chain, as indices.
    let mut atom_residues = Vec::with_capacity(atoms.len());
    let mut residue_chains = Vec::new();
    for (step, atom) in atoms.iter().enumerate() {
        poll_every(cancellation, step)?;
        let key = (atom.asym_id.as_str(), atom.residue_key.as_str());
        let known = match atom_residues.last() {
            Some(&last)
                if {
                    let previous = &atoms[step - 1];
                    previous.asym_id == atom.asym_id && previous.residue_key == atom.residue_key
                } =>
            {
                Some(last)
            }
            _ => residue_indices.get(&key).copied(),
        };
        let chain = match known {
            Some(residue) => residue_chains[residue],
            None => *chain_indices.entry(key.0).or_insert_with(|| {
                chain_authors.push(None);
                chain_authors.len() - 1
            }),
        };
        merge_optional_source_value(
            &mut chain_authors[chain],
            atom.auth_asym_id.as_ref(),
            "auth_asym_id",
            &atom.asym_id,
            atom.source_line,
        )?;
        if let Some(residue) = known {
            atom_residues.push(residue);
            let metadata = &mut residue_metadata[residue];
            if metadata.component_id != atom.component_id
                || metadata.label_sequence_id != atom.label_sequence_id
                || metadata.insertion_code != atom.insertion_code
                || metadata.occurrence != atom.occurrence
            {
                return Err(inconsistent_residue_metadata(
                    atom,
                    "component, sequence number or insertion code",
                ));
            }
            merge_optional_source_value(
                &mut metadata.label_component_id,
                atom.label_component_id.as_ref(),
                "label_comp_id",
                &atom.residue_key,
                atom.source_line,
            )?;
            merge_optional_source_value(
                &mut metadata.author_component_id,
                atom.auth_component_id.as_ref(),
                "auth_comp_id",
                &atom.residue_key,
                atom.source_line,
            )?;
            merge_optional_source_value(
                &mut metadata.author_sequence_id,
                atom.author_sequence_id.as_ref(),
                "auth_seq_id",
                &atom.residue_key,
                atom.source_line,
            )?;
        } else {
            residue_indices.insert(key, residue_metadata.len());
            atom_residues.push(residue_metadata.len());
            residue_chains.push(chain);
            residue_metadata.push(ResidueMetadata {
                component_id: atom.component_id.clone(),
                label_component_id: atom.label_component_id.clone(),
                author_component_id: atom.auth_component_id.clone(),
                label_sequence_id: atom.label_sequence_id,
                author_sequence_id: atom.author_sequence_id.clone(),
                insertion_code: atom.insertion_code.clone(),
                occurrence: atom.occurrence,
            });
        }
    }
    drop(residue_indices);
    let mut chains = vec![None; chain_authors.len()];
    let mut residues = vec![None; residue_metadata.len()];
    let mut ordered_polymer_chains = polymer_asym_order.iter().collect::<Vec<_>>();
    ordered_polymer_chains.sort_by_key(|(_, order)| **order);
    for (asym_id, _) in ordered_polymer_chains {
        poll(cancellation)?;
        // Every chain with atoms has an author entry.
        let Some(&index) = chain_indices.get(asym_id.as_str()) else {
            continue;
        };
        let chain = editor
            .add_chain(asym_id.clone(), chain_authors[index].clone())
            .map_err(hierarchy_error)?;
        chains[index] = Some(chain);
    }
    for (step, (atom, &index)) in atoms.iter().zip(&atom_residues).enumerate() {
        poll_every(cancellation, step)?;
        let residue = if let Some(residue) = residues[index] {
            residue
        } else {
            let chain = match chains[residue_chains[index]] {
                Some(chain) => chain,
                None => {
                    let chain = editor
                        .add_chain(
                            atom.asym_id.clone(),
                            chain_authors[residue_chains[index]].clone(),
                        )
                        .map_err(hierarchy_error)?;
                    chains[residue_chains[index]] = Some(chain);
                    chain
                }
            };
            let metadata = &residue_metadata[index];
            let residue = editor
                .add_residue(
                    chain,
                    ResidueLabels {
                        label_seq_id: metadata.label_sequence_id,
                        author_seq_id: metadata.author_sequence_id.clone().map(Into::into),
                        insertion_code: metadata.insertion_code.clone().map(Into::into),
                        ..ResidueLabels::new(metadata.component_id.clone())
                    },
                )
                .map_err(hierarchy_error)?;
            editor
                .set_residue_component_ids(
                    residue,
                    metadata.label_component_id.clone(),
                    metadata.author_component_id.clone(),
                )
                .map_err(hierarchy_error)?;
            residues[index] = Some(residue);
            residue
        };
        let id = AtomIndex::from_index(step);
        editor
            .set_atom_residue(id, Some(residue))
            .map_err(hierarchy_error)?;
        editor
            .set_label_atom_name(id, atom.label_atom_name.as_deref())
            .map_err(hierarchy_error)?;
        editor
            .set_author_atom_name(id, atom.auth_atom_name.as_deref())
            .map_err(hierarchy_error)?;
    }
    Ok(())
}

fn merge_optional_source_value(
    current: &mut Option<String>,
    incoming: Option<&String>,
    field: &'static str,
    identity: &str,
    source_line: usize,
) -> Result<(), FormatError> {
    let Some(incoming) = incoming else {
        return Ok(());
    };
    if let Some(current) = current {
        if current != incoming {
            return Err(structure_error(DiagnosticKind::Inconsistent,
                Some(source_line),
                format!(
                    "The atom sites of {identity:?} have two _atom_site.{field} values: {current:?} and {incoming:?}."
                ),
            ));
        }
    } else {
        *current = Some(incoming.clone());
    }
    Ok(())
}

fn inconsistent_residue_metadata(atom: &BuiltAtomProvenance, field: &'static str) -> FormatError {
    structure_error(
        DiagnosticKind::Inconsistent,
        Some(atom.source_line),
        format!(
            "Residue {:?} of structural instance {:?} has different {field} values.",
            atom.residue_key, atom.asym_id
        ),
    )
}

/// Molecule construction failed with `source` as the cause.
pub(super) fn graph_error(source: impl std::error::Error + Send + Sync + 'static) -> FormatError {
    structure_error(
        DiagnosticKind::Chemistry,
        None,
        "Cannot build the molecule.",
    )
    .with_source(source)
}

fn hierarchy_error(source: impl std::error::Error + Send + Sync + 'static) -> FormatError {
    structure_error(
        DiagnosticKind::Inconsistent,
        None,
        "Cannot build the chains and residues.",
    )
    .with_source(source)
}

#[cfg(test)]
mod tests;
