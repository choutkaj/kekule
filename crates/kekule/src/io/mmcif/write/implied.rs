//! Bonds an mmCIF reader derives without `_struct_conn` records: the bonds
//! of residues their default template, bundled or force-field, rebuilds
//! exactly, the bonds of components no template covers, which the block's
//! own `_chem_comp_bond` table states, and the peptide and phosphodiester
//! links between residues adjacent in sequence.
//!
//! Each test asks the reader's own rules
//! ([`crate::io::macromolecular::connectivity`]), so a bond is left unstated
//! only when reading the block gives it back with its order.
use super::prepare::{AtomRow, ConnectionRow, Implied};
use crate::algorithms::is_metal;
use crate::algorithms::within_bonding_distance;
use crate::ccd::{Component, ResidueTemplate, TemplateSources};
use crate::io::macromolecular::connectivity::inference::{
    adjacent_residues, atom_evidence, is_coordination, leaves_out_hydrogen, match_template,
    polymer_sides, template_bond, undeclared_link, unobserved_hydrogens, BondedAtom, PolymerPlace,
    TemplateMatch,
};
use crate::io::macromolecular::connectivity::{
    overfull_atoms, reader_protonation, reader_state, standard_link, true_ends, Protonation,
    ReaderState, ResidueEvidence, StandardLink,
};
use crate::io::macromolecular::disulfides::{find_disulfides, DisulfideAtom};
use crate::math::Point3;
use crate::molecule::{BondOrder, Element, ImplicitHydrogens};
use crate::topology::InstanceAtomId;
use std::collections::{BTreeMap, BTreeSet};
use std::convert::Infallible;

/// The reader's identity of a residue: rows that share it are one residue.
pub(super) type ResidueKey<'a> = (
    &'a str,
    &'a str,
    Option<i32>,
    Option<&'a str>,
    Option<&'a str>,
    &'a str,
);

pub(super) fn residue_key(row: &AtomRow) -> ResidueKey<'_> {
    (
        &row.asym_id,
        &row.entity_id,
        row.label_seq_id,
        row.auth_seq_id.as_deref(),
        row.insertion_code.as_deref(),
        &row.label_comp_id,
    )
}

/// What a reader makes of one residue of the block: the rows of its
/// template atoms, and the protonation state it gives the residue, or
/// `None` when the residue takes no template or its hydrogens fit none.
pub(super) struct ReadResidue<'c> {
    members: Vec<usize>,
    /// The template the reader applies, if any.
    component: Option<&'c Component>,
    /// Rows by template atom name; `None` when the residue's atoms do not
    /// fit the template, so that the reader adds none of its bonds.
    matched: Option<BTreeMap<&'c str, usize>>,
    /// Whether the residue has hydrogens the template does not name.
    strays: bool,
    state: Option<Protonation<'c>>,
    /// What the state follows from: the template's variants, the
    /// evidence, and the residue's chain ends.
    inputs: Option<(Vec<&'c Component>, ResidueEvidence<'c>, [bool; 2])>,
}

/// A residue's rows matched to its template's, and what they show about it.
struct Matched<'c> {
    template: ResidueTemplate<'c>,
    /// Rows by template atom name.
    rows: BTreeMap<&'c str, usize>,
    strays: bool,
    evidence: ResidueEvidence<'c>,
}

/// The block's rows and connections as a reader sees them: residues,
/// neighbours, and coordination.
pub(super) struct ReadBlock<'c> {
    /// The templates readers consult.
    templates: TemplateSources<'c>,
    residues: Vec<ReadResidue<'c>>,
    residue_of: Vec<usize>,
    /// Each row's partners, with the connection's index or `None` for
    /// the provenance's coordination.
    neighbours: Vec<Vec<(usize, Option<usize>)>>,
    /// The rows of hydrogens the reader drops.
    unobserved: Vec<bool>,
}

impl<'c> ReadBlock<'c> {
    /// Asks the reader's rules for the templates and protonation states of
    /// the rows, given their elements in row order, the connections, and the provenance's
    /// metal coordination, which the block states as `metalc` rows, with
    /// coordinates written to `precision` decimal places and polymer
    /// entities of `lengths` monomers, by entity ID. `templates` are
    /// those readers consult.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn new(
        templates: TemplateSources<'c>,
        rows: &[AtomRow],
        elements: &[Element],
        connections: &[ConnectionRow],
        coordination: &[[InstanceAtomId; 2]],
        row_of: &BTreeMap<InstanceAtomId, usize>,
        precision: usize,
        lengths: &BTreeMap<String, i32>,
    ) -> Self {
        let mut grouped = BTreeMap::<ResidueKey<'_>, Vec<usize>>::new();
        for (index, row) in rows.iter().enumerate() {
            grouped.entry(residue_key(row)).or_default().push(index);
        }
        let grouped = grouped.into_values().collect::<Vec<_>>();
        let mut residue_of = vec![0; rows.len()];
        for (residue, members) in grouped.iter().enumerate() {
            for &row in members {
                residue_of[row] = residue;
            }
        }
        let mut neighbours = vec![Vec::new(); rows.len()];
        for (index, connection) in connections.iter().enumerate() {
            let (left, right) = (row_of[&connection.left], row_of[&connection.right]);
            neighbours[left].push((right, Some(index)));
            neighbours[right].push((left, Some(index)));
        }
        for [left, right] in coordination {
            let (left, right) = (row_of[left], row_of[right]);
            neighbours[left].push((right, None));
            neighbours[right].push((left, None));
        }
        let hydrogen = |row: usize| elements[row].atomic_number() == 1;
        let unobserved = unobserved_hydrogens(
            (0..rows.len()).map(|row| (residue_of[row], elements[row], rows[row].occupancy)),
        );
        let evidence_of = |row: usize| {
            let coordination = neighbours[row]
                .iter()
                .filter(|(_, connection)| connection.is_none())
                .count();
            let bonded = neighbours[row]
                .iter()
                .filter(|&&(other, _)| !unobserved[other])
                .filter_map(|&(other, connection)| {
                    let order = connections[connection?].order;
                    let site = hydrogen(other).then(|| {
                        (
                            rows[other].type_symbol == "D",
                            rows[other].occupancy,
                            rows[other].label_alt_id.as_deref(),
                            Some(written(rows[other].position, precision)),
                        )
                    });
                    Some(BondedAtom::new(
                        residue_of[other] == residue_of[row],
                        order,
                        site,
                    ))
                });
            atom_evidence(bonded, coordination, Some(rows[row].formal_charge))
        };
        let matches = grouped
            .iter()
            .map(|members| {
                let id = &rows[members[0]].label_comp_id;
                let atoms = members
                    .iter()
                    .map(|&row| (rows[row].label_atom_id.as_str(), elements[row]));
                let template = templates.for_residue(id, atoms.clone(), |component| {
                    let hydrogens = members
                        .iter()
                        .filter(|&&row| !hydrogen(row))
                        .map(|&row| (rows[row].label_atom_id.as_str(), evidence_of(row).hydrogens))
                        .collect();
                    overfull_atoms(component, &hydrogens).is_empty()
                })?;
                let component = template.component;
                let atoms = atoms
                    .zip(members)
                    .map(|((name, element), &row)| (name, element, row));
                let Ok(TemplateMatch { matched, strays }) = match_template(component, atoms) else {
                    return Some((component, None));
                };
                let matched = matched
                    .into_iter()
                    .map(|(index, row)| (component.atoms()[index].name(), row))
                    .collect::<BTreeMap<_, _>>();
                let heavy = matched
                    .iter()
                    .filter(|&(_, &row)| !hydrogen(row))
                    .map(|(&name, &row)| (name, evidence_of(row)))
                    .collect();
                let evidence = ResidueEvidence::new(
                    component,
                    heavy,
                    members.iter().any(|&row| hydrogen(row) && !unobserved[row]),
                    rows[members[0]].label_seq_id.is_some(),
                );
                Some((
                    component,
                    Some(Matched {
                        template,
                        rows: matched,
                        strays: !strays.is_empty(),
                        evidence,
                    }),
                ))
            })
            .collect::<Vec<_>>();
        let Ok(sides) = polymer_sides(
            &polymer_places(rows, grouped.iter().map(Vec::as_slice)),
            |(_, entity)| lengths.get(entity).copied(),
            |residue: usize| {
                Ok::<_, Infallible>(match &matches[residue] {
                    Some((component, Some(matched))) => {
                        Some(true_ends(component, &matched.evidence))
                    }
                    _ => None,
                })
            },
        );
        let residues = grouped
            .into_iter()
            .zip(matches)
            .enumerate()
            .map(|(residue, (members, found))| {
                let mut read = ReadResidue {
                    members,
                    component: found.as_ref().map(|&(component, _)| component),
                    matched: None,
                    strays: false,
                    state: None,
                    inputs: None,
                };
                if let Some((component, Some(matched))) = found {
                    let ends = sides.get(&residue).copied().unwrap_or_default().ends;
                    read.state = reader_protonation(
                        component,
                        matched.template.variants.iter().copied(),
                        matched.evidence.clone(),
                        ends,
                    );
                    read.matched = Some(matched.rows);
                    read.strays = matched.strays;
                    read.inputs = Some((matched.template.variants, matched.evidence, ends));
                }
                read
            })
            .collect();
        Self {
            templates,
            residues,
            residue_of,
            neighbours,
            unobserved,
        }
    }

    /// The fixed implicit hydrogen count a reader gives each row, by row
    /// index: atoms that bond across a gap or anchor a leaving atom their
    /// residue lacks, in residues it reads with their template.
    pub(super) fn fixed_hydrogens(
        &self,
        elements: &[Element],
    ) -> BTreeMap<usize, ImplicitHydrogens> {
        let mut fixed = BTreeMap::new();
        for residue in &self.residues {
            let (Some(matched), Some(state)) = (&residue.matched, &residue.state) else {
                continue;
            };
            for atom in &state.atoms {
                let Some(&row) = matched.get(atom.name.as_str()) else {
                    continue;
                };
                let explicit = self.neighbours[row]
                    .iter()
                    .filter(|&&(other, connection)| {
                        connection.is_some()
                            && elements[other].atomic_number() == 1
                            && !self.unobserved[other]
                    })
                    .count();
                if let Some(count) = atom.fixed_hydrogens(explicit) {
                    fixed.insert(row, count);
                }
            }
        }
        fixed
    }

    /// Whether a reader applies no template to the residue of row `row`.
    pub(super) fn reads_without_template(&self, row: usize) -> bool {
        self.residues[self.residue_of[row]].matched.is_none()
    }

    /// The rows whose charge a reader derives differently, with that
    /// charge, in row order: atoms of residues it reads with their template,
    /// given the bond orders `connections` the block states
    /// ([`reader_state`]).
    pub(super) fn unread_charges(
        &self,
        rows: &[AtomRow],
        connections: &[ConnectionRow],
    ) -> BTreeMap<usize, i8> {
        let mut unread = BTreeMap::new();
        for (index, residue) in self.residues.iter().enumerate() {
            let (Some(component), Some(matched), Some((variants, evidence, ends))) =
                (residue.component, &residue.matched, &residue.inputs)
            else {
                continue;
            };
            let name_of = matched
                .iter()
                .map(|(&name, &row)| (row, name))
                .collect::<BTreeMap<_, _>>();
            let mut stated = Vec::new();
            for &row in &residue.members {
                for &(other, connection) in &self.neighbours[row] {
                    let Some(connection) = connection else {
                        continue;
                    };
                    if other <= row
                        || self.residue_of[other] != index
                        || connections[connection].implied.is_some()
                    {
                        continue;
                    }
                    let (Some(&a), Some(&b)) = (name_of.get(&row), name_of.get(&other)) else {
                        continue;
                    };
                    let in_template = component
                        .atom(a)
                        .zip(component.atom(b))
                        .is_some_and(|((a, _), (b, _))| template_bond(component, [a, b]).is_some());
                    if in_template {
                        stated.push(([a, b], connections[connection].order));
                    }
                }
            }
            let chosen;
            let state = if stated.is_empty() {
                residue.state.as_ref()
            } else {
                chosen = reader_state(component, variants, &stated, evidence.clone(), *ends);
                match &chosen {
                    ReaderState::Chosen { state, .. } => Some(state),
                    // Readers keep the stated charges, or reject the
                    // residue.
                    ReaderState::OrdersExcludeAll | ReaderState::Unfit => None,
                }
            };
            let Some(state) = state else {
                continue;
            };
            for atom in &state.atoms {
                let Some(&row) = matched.get(atom.name.as_str()) else {
                    continue;
                };
                if rows[row].formal_charge != atom.charge {
                    unread.insert(row, atom.charge);
                }
            }
        }
        unread
    }

    /// Whether reading the residue with its template gives it exactly its
    /// bonds: every atom matches a template atom by name and element, and
    /// its bonds are the template's among those atoms that the reader adds,
    /// with the localized orders of the protonation state it chooses.
    /// `place` gives a row's element and position as written.
    fn rebuilt(
        &self,
        residue: &ReadResidue<'_>,
        connections: &[ConnectionRow],
        place: impl Fn(usize) -> (Element, Point3) + Copy,
    ) -> bool {
        let (Some(matched), Some(state)) = (&residue.matched, &residue.state) else {
            return false;
        };
        if residue.strays {
            return false;
        }
        let left_out = |hydrogen: usize, anchor: usize| {
            let others = residue.members.iter().filter(|&&row| row != anchor);
            place(hydrogen).0.atomic_number() == 1
                && leaves_out_hydrogen(
                    place(hydrogen),
                    place(anchor),
                    others.map(|&row| place(row)),
                )
        };
        let candidate = state.candidate;
        let row_of = |index: usize| matched.get(candidate.atoms()[index].name()).copied();
        let mut expected = BTreeMap::new();
        for bond in candidate.bonds() {
            let [a, b] = bond.atoms();
            let (Some(left), Some(right)) = (row_of(a), row_of(b)) else {
                continue;
            };
            if left_out(left, right) || left_out(right, left) {
                return false;
            }
            let Some(order) = state.bond_order(bond) else {
                return false;
            };
            expected.insert((left.min(right), left.max(right)), order);
        }
        let in_residue = residue.members.iter().copied().collect::<BTreeSet<_>>();
        let mut actual = BTreeMap::new();
        for &row in &residue.members {
            for &(other, connection) in &self.neighbours[row] {
                if let Some(connection) = connection {
                    if row < other && in_residue.contains(&other) {
                        actual.insert((row, other), connections[connection].order);
                    }
                }
            }
        }
        actual == expected
    }
}

/// The `residues`, by place, that have a number along the chain of their
/// asym's entity.
fn polymer_places<'a>(
    rows: &'a [AtomRow],
    residues: impl Iterator<Item = &'a [usize]>,
) -> Vec<PolymerPlace<(&'a str, &'a str), usize>> {
    residues
        .enumerate()
        .filter_map(|(residue, members)| {
            let row = &rows[members[0]];
            Some(PolymerPlace {
                chain: (row.asym_id.as_str(), row.entity_id.as_str()),
                position: row.label_seq_id?,
                residue,
            })
        })
        .collect()
}

/// The `_chem_comp` row and `_chem_comp_bond` rows of one component.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ComponentTable {
    pub(super) id: String,
    /// `_chem_comp.type`: `non-polymer`, or unknown for a component of a
    /// polymer, whose linking no template states.
    pub(super) polymer: bool,
    pub(super) bonds: Vec<ComponentTableBond>,
}

/// One `_chem_comp_bond` row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ComponentTableBond {
    pub(super) atoms: [String; 2],
    /// Dative for metal coordination.
    pub(super) order: BondOrder,
    pub(super) aromatic: Option<bool>,
}

/// What [`mark_implied`] finds beyond the connections the reader derives.
pub(super) struct Implications {
    /// The component tables the block states.
    pub(super) tables: Vec<ComponentTable>,
    /// For each residue whose template the reader applies but whose atoms
    /// lack one of its bonds between heavy atoms, the rows of the first such
    /// pair: the reader adds the bond, so no `_struct_conn` row can keep it
    /// out.
    pub(super) missing: Vec<[usize; 2]>,
    /// The rows of the polymer links the reader makes that no connection
    /// states: bonds the structure lacks.
    pub(super) unstated_links: Vec<[usize; 2]>,
    /// The connections of another order than the single link the reader makes
    /// between their atoms, which it rejects. They are marked as derived.
    pub(super) misordered_links: Vec<usize>,
}

/// Marks each connection the reader derives, given the rows' elements in
/// row order and coordinates written to `precision` decimal places.
/// `polymer` tells the rows of polymer entities.
pub(super) fn mark_implied(
    block: &ReadBlock<'_>,
    rows: &[AtomRow],
    elements: &[Element],
    connections: &mut [ConnectionRow],
    precision: usize,
    polymer: impl Fn(&AtomRow) -> bool,
) -> Implications {
    let residue_of = &block.residue_of;
    // The reader keys component tables by upper-case identifier.
    let mut untemplated = BTreeMap::<String, Vec<usize>>::new();
    let mut templated = BTreeSet::new();
    let mut missing = Vec::new();
    for (index, residue) in block.residues.iter().enumerate() {
        let id = rows[residue.members[0]].label_comp_id.to_ascii_uppercase();
        if residue.component.is_none() {
            untemplated.entry(id).or_default().push(index);
            continue;
        }
        templated.insert(id);
        if !block.rebuilt(residue, connections, |row| {
            (elements[row], written(rows[row].position, precision))
        }) {
            if let Some(component) = residue.component.filter(|_| residue.matched.is_some()) {
                missing.extend(missing_template_bond(
                    component,
                    &residue.members,
                    rows,
                    &block.neighbours,
                ));
            }
            continue;
        }
        for &row in &residue.members {
            for &(other, connection) in &block.neighbours[row] {
                if let Some(connection) = connection {
                    if residue_of[other] == residue_of[row] {
                        connections[connection].implied = Some(Implied::Template);
                    }
                }
            }
        }
    }
    let residues = block
        .residues
        .iter()
        .map(|residue| residue.members.as_slice())
        .collect::<Vec<_>>();

    let mut tables = Vec::new();
    for (id, of_component) in untemplated {
        // A template covers some residues of the component.
        if templated.contains(&id) {
            continue;
        }
        let Some(table) = component_table(
            &of_component,
            &residues,
            residue_of,
            rows,
            elements,
            connections,
            &block.neighbours,
        ) else {
            continue;
        };
        for &residue in &of_component {
            for &row in residues[residue] {
                for &(other, connection) in &block.neighbours[row] {
                    if let (Some(connection), true) = (connection, residue_of[other] == residue) {
                        connections[connection].implied = Some(Implied::ComponentTable);
                    }
                }
            }
        }
        tables.push(ComponentTable {
            id: rows[residues[of_component[0]][0]].label_comp_id.clone(),
            polymer: of_component
                .iter()
                .any(|&residue| polymer(&rows[residues[residue][0]])),
            bonds: table,
        });
    }

    // A connection between the atoms the reader links is derived; a link
    // no connection states is a bond the structure lacks.
    let mut unstated_links = Vec::new();
    let mut misordered_links = Vec::new();
    for [left, right] in polymer_links(block, rows, elements, connections, precision, polymer) {
        let stated = block.neighbours[left]
            .iter()
            .find_map(|&(other, connection)| connection.filter(|_| other == right));
        match stated {
            Some(index) => {
                connections[index].implied = Some(Implied::PolymerLink);
                if connections[index].order != BondOrder::Single {
                    misordered_links.push(index);
                }
            }
            None => unstated_links.push([left, right]),
        }
    }
    Implications {
        tables,
        missing,
        unstated_links,
        misordered_links,
    }
}

/// The rows the reader links between residues at consecutive positions
/// along the chain of a polymer entity, the earlier residue's
/// first, by the reader's own rule: a linking atom bonded to another
/// residue keeps the link out, and the atoms lie within bonding distance at
/// coordinates written to `precision` decimal places.
fn polymer_links(
    block: &ReadBlock<'_>,
    rows: &[AtomRow],
    elements: &[Element],
    connections: &[ConnectionRow],
    precision: usize,
    polymer: impl Fn(&AtomRow) -> bool,
) -> Vec<[usize; 2]> {
    let residues = block
        .residues
        .iter()
        .map(|residue| residue.members.as_slice())
        .collect::<Vec<_>>();
    let named = |residue: usize| {
        let members = residues[residue];
        move |name: &str| {
            members
                .iter()
                .copied()
                .find(|&row| rows[row].label_atom_id == name)
        }
    };
    let residue_of = &block.residue_of;
    let mut links = Vec::new();
    for [earlier, later] in adjacent_residues(&polymer_places(rows, residues.iter().copied())) {
        let (left_row, right_row) = (&rows[residues[earlier][0]], &rows[residues[later][0]]);
        if !polymer(left_row) {
            continue;
        }
        let Some(link) = undeclared_link(
            block.templates,
            [&left_row.label_comp_id, &right_row.label_comp_id],
        ) else {
            continue;
        };
        let outcome = standard_link(
            link,
            named(earlier),
            named(later),
            |atom: usize, partner: usize| {
                Ok::<_, Infallible>(block.neighbours[atom].iter().any(|&(other, connection)| {
                    other != partner
                        && residue_of[other] != residue_of[atom]
                        && connection.is_some_and(|connection| {
                            !is_coordination(connections[connection].order)
                        })
                }))
            },
            |left, right| {
                within_bonding_distance(
                    (elements[left], written(rows[left].position, precision)),
                    (elements[right], written(rows[right].position, precision)),
                )
            },
        );
        if let Ok(StandardLink::Linked(pair)) = outcome {
            links.push(pair);
        }
    }
    links
}

/// The rows of the disulfides the reader infers that no connection
/// states: between cysteine `SG` atoms that no `_struct_conn` or `metalc`
/// row joins to another residue and no hydrogen of their residue lies
/// within bonding distance of, at coordinates written to `precision`
/// decimal places.
pub(super) fn unstated_disulfides(
    block: &ReadBlock<'_>,
    rows: &[AtomRow],
    elements: &[Element],
    connections: &[ConnectionRow],
    precision: usize,
) -> Vec<[usize; 2]> {
    let residue_of = &block.residue_of;
    let joined = |row: usize| {
        block.neighbours[row].iter().any(|&(other, connection)| {
            residue_of[other] != residue_of[row]
                && connection.is_none_or(|connection| connections[connection].implied.is_none())
        })
    };
    let atoms = rows
        .iter()
        .enumerate()
        .filter(|&(index, _)| !block.unobserved[index])
        .map(|(index, row)| DisulfideAtom {
            residue: residue_of[index],
            component: &row.label_comp_id,
            name: &row.label_atom_id,
            element: elements[index],
            order: index,
            point: written(row.position, precision),
        });
    let Ok(pairs) = find_disulfides(atoms, joined, || Ok::<_, Infallible>(()));
    pairs
        .into_iter()
        .filter(|&[left, right]| {
            !block.neighbours[left]
                .iter()
                .any(|&(other, connection)| other == right && connection.is_some())
        })
        .collect()
}

/// The `_chem_comp_bond` rows that give every residue of one component its
/// bonds, or `None` when no table can: residues that bond two names
/// differently, or one that leaves unbonded two names another bonds,
/// alternate locations, which repeat names, or a dative bond without a
/// metal, which the coordination flag cannot state. A component without
/// internal bonds needs no table.
fn component_table(
    of_component: &[usize],
    residues: &[&[usize]],
    residue_of: &[usize],
    rows: &[AtomRow],
    elements: &[Element],
    connections: &[ConnectionRow],
    neighbours: &[Vec<(usize, Option<usize>)>],
) -> Option<Vec<ComponentTableBond>> {
    let mut table = BTreeMap::<[&str; 2], (BondOrder, Option<bool>)>::new();
    for &residue in of_component {
        let mut names = BTreeSet::new();
        for &row in residues[residue] {
            if rows[row].label_alt_id.is_some() || !names.insert(&rows[row].label_atom_id) {
                return None;
            }
            for &(other, connection) in &neighbours[row] {
                let Some(connection) = connection else {
                    continue;
                };
                if residue_of[other] != residue || other < row {
                    continue;
                }
                let mut pair = [
                    rows[row].label_atom_id.as_str(),
                    rows[other].label_atom_id.as_str(),
                ];
                pair.sort_unstable();
                let connection = &connections[connection];
                if connection.order == BondOrder::Dative
                    && !is_metal(elements[row])
                    && !is_metal(elements[other])
                {
                    return None;
                }
                let bond = (connection.order, connection.aromatic);
                if *table.entry(pair).or_insert(bond) != bond {
                    return None;
                }
            }
        }
    }
    for &residue in of_component {
        let named = residues[residue]
            .iter()
            .map(|&row| (rows[row].label_atom_id.as_str(), row))
            .collect::<BTreeMap<_, _>>();
        for [left, right] in table.keys() {
            let (Some(&left), Some(&right)) = (named.get(left), named.get(right)) else {
                continue;
            };
            if !neighbours[left]
                .iter()
                .any(|&(other, connection)| other == right && connection.is_some())
            {
                return None;
            }
        }
    }
    (!table.is_empty()).then(|| {
        table
            .into_iter()
            .map(|([left, right], (order, aromatic))| ComponentTableBond {
                atoms: [left.to_owned(), right.to_owned()],
                order,
                aromatic,
            })
            .collect()
    })
}

/// The rows of the first bond between two heavy atoms of `component`, whose
/// atoms the residue fits, that the residue lacks.
fn missing_template_bond(
    component: &Component,
    members: &[usize],
    rows: &[AtomRow],
    neighbours: &[Vec<(usize, Option<usize>)>],
) -> Option<[usize; 2]> {
    let row_of = |name: &str| {
        members
            .iter()
            .copied()
            .find(|&row| rows[row].label_atom_id == name)
    };
    component.bonds().iter().find_map(|bond| {
        let [a, b] = bond.atoms().map(|atom| &component.atoms()[atom]);
        if a.element().atomic_number() == 1 || b.element().atomic_number() == 1 {
            return None;
        }
        let (left, right) = (row_of(a.name())?, row_of(b.name())?);
        (!neighbours[left]
            .iter()
            .any(|&(other, connection)| other == right && connection.is_some()))
        .then_some([left, right])
    })
}

/// A position as the block writes it, to `precision` decimal places.
fn written(position: Point3, precision: usize) -> Point3 {
    let round = |value: f64| {
        format!("{value:.precision$}")
            .parse()
            .expect("formatted coordinates parse")
    };
    Point3::new(round(position.x), round(position.y), round(position.z))
}
