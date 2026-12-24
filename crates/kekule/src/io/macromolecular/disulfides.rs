//! Disulfides that no record states, found from the positions of cysteine
//! `SG` atoms.
use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::diagnostics::{Cancellation, FormatError};
use crate::math::Point3;
use crate::molecule::{BondOrder, Element};

use super::atom_site::AtomRow;
use super::connections::{DeclaredConnection, DeclaredCoordination, InstanceUnion};
use super::connectivity::{
    covalent_bonding_radius, within_bonding_distance, OrderSource, COVALENT_BOND_TOLERANCE_ANGSTROM,
};
use super::{
    poll_every, BondEvidence, SourceResidueId, StructureInterpretIssue,
    StructureInterpretationReport,
};

/// The residue names of cysteines that can form a disulfide: the dictionary's
/// and the AMBER name of a cysteine in one. A thiolate, such as AMBER `CYM`,
/// is not one.
pub(super) const CYSTEINES: [&str; 2] = ["CYS", "CYX"];

/// Whether a residue named `component` is a cysteine that can form a
/// disulfide ([`CYSTEINES`]), in any case.
pub(super) fn is_cysteine(component: &str) -> bool {
    CYSTEINES
        .iter()
        .any(|name| component.eq_ignore_ascii_case(name))
}

/// A cysteine `SG` atom that no record links or coordinates outside its
/// residue and no hydrogen of its residue lies within bonding distance of.
#[derive(Debug, Clone, Copy)]
struct Sulfur<R> {
    /// Its residue.
    residue: R,
    /// Its place in source order.
    order: usize,
    /// Its position in ångströms.
    point: Point3,
}

/// An atom as readers look for disulfides.
#[derive(Debug, Clone, Copy)]
pub(crate) struct DisulfideAtom<'a, R> {
    pub(crate) residue: R,
    /// Its residue's name.
    pub(crate) component: &'a str,
    pub(crate) name: &'a str,
    pub(crate) element: Element,
    /// Its place in source order.
    pub(crate) order: usize,
    /// Its position in ångströms.
    pub(crate) point: Point3,
}

/// The disulfides readers infer among `atoms`, as pairs of their
/// [`DisulfideAtom::order`]s (see [`pair_sulfurs`]): between cysteine `SG`
/// atoms that no record links or coordinates outside their residue, as
/// `joined` tells by order, and no hydrogen of their residue lies within
/// bonding distance of. Writers ask it which disulfides a reader adds.
/// `poll` runs once per atom and once per sulfur.
pub(crate) fn find_disulfides<'a, R: Ord + Copy, E>(
    atoms: impl IntoIterator<Item = DisulfideAtom<'a, R>>,
    joined: impl Fn(usize) -> bool,
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<Vec<[usize; 2]>, E> {
    let mut sulfurs = Vec::new();
    let mut hydrogens = BTreeMap::<R, Vec<Point3>>::new();
    for atom in atoms {
        poll()?;
        if !is_cysteine(atom.component) {
            continue;
        }
        if atom.element.atomic_number() == 1 {
            hydrogens.entry(atom.residue).or_default().push(atom.point);
        } else if atom.name == "SG" && atom.element == Element::S && !joined(atom.order) {
            sulfurs.push(Sulfur {
                residue: atom.residue,
                order: atom.order,
                point: atom.point,
            });
        }
    }
    sulfurs.retain(|sulfur| {
        !hydrogens.get(&sulfur.residue).is_some_and(|points| {
            points.iter().any(|&hydrogen| {
                within_bonding_distance((Element::S, sulfur.point), (Element::H, hydrogen))
            })
        })
    });
    pair_sulfurs(&mut sulfurs, poll)
}

/// The disulfides among `sulfurs`, as pairs of their [`Sulfur::order`]s, the
/// earlier first, in the order readers bond them. Each `SG` takes its
/// nearest partner of another residue within bonding distance, closest pairs
/// first; ties fall to source order, so the result does not depend on the
/// order of `sulfurs`. `poll` runs once per sulfur.
fn pair_sulfurs<R: PartialEq, E>(
    sulfurs: &mut [Sulfur<R>],
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<Vec<[usize; 2]>, E> {
    // Sorted along x, each SG meets only those within bonding reach on x.
    let reach = 2.0 * covalent_bonding_radius(Element::S).0 + COVALENT_BOND_TOLERANCE_ANGSTROM;
    sulfurs.sort_by(|a, b| a.point.x.total_cmp(&b.point.x));
    let mut pairs = Vec::new();
    for (index, left) in sulfurs.iter().enumerate() {
        poll()?;
        for right in &sulfurs[index + 1..] {
            if right.point.x - left.point.x > reach {
                break;
            }
            if left.residue != right.residue
                && within_bonding_distance((Element::S, left.point), (Element::S, right.point))
            {
                pairs.push((
                    (left.point - right.point).norm(),
                    left.order.min(right.order),
                    left.order.max(right.order),
                ));
            }
        }
    }
    pairs.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    let mut bonded = BTreeSet::new();
    let mut disulfides = Vec::new();
    for (_, first, second) in pairs {
        if bonded.contains(&first) || bonded.contains(&second) {
            continue;
        }
        bonded.extend([first, second]);
        disulfides.push([first, second]);
    }
    Ok(disulfides)
}

/// Bonds the `SG` atoms of two cysteines that lie within bonding distance,
/// when no record bonds either atom to another residue and neither carries a
/// hydrogen. Each `SG` takes its nearest partner, closest pairs first. The
/// bonds join the cysteines' instances and are reported.
pub(super) fn infer_disulfides(
    rows: &[&AtomRow],
    bonds: &mut Vec<DeclaredConnection>,
    coordination: &[DeclaredCoordination],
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
    let coordinated = coordination
        .iter()
        .flat_map(|record| record.rows)
        .collect::<BTreeSet<_>>();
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
        report
            .issues
            .push(StructureInterpretIssue::DisulfideInferred {
                residues: [SourceResidueId::of(left), SourceResidueId::of(right)],
            });
    }
    Ok(())
}
