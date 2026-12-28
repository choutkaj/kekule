//! Disulfides that no record states, found from the positions of cysteine
//! `SG` atoms.
use crate::algorithms::{
    covalent_bonding_radius, within_bonding_distance, COVALENT_BOND_TOLERANCE_ANGSTROM,
};
use std::collections::{BTreeMap, BTreeSet};

use crate::ccd::is_cysteine;
use crate::math::Point3;
use crate::molecule::Element;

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
pub(in crate::io) struct DisulfideAtom<'a, R> {
    pub(in crate::io) residue: R,
    /// Its residue's name.
    pub(in crate::io) component: &'a str,
    pub(in crate::io) name: &'a str,
    pub(in crate::io) element: Element,
    /// Its place in source order.
    pub(in crate::io) order: usize,
    /// Its position in ångströms.
    pub(in crate::io) point: Point3,
}

/// The disulfides readers infer among `atoms`, as pairs of their
/// [`DisulfideAtom::order`]s (see [`pair_sulfurs`]): between cysteine `SG`
/// atoms that no record links or coordinates outside their residue, as
/// `joined` tells by order, and no hydrogen of their residue lies within
/// bonding distance of. Writers ask it which disulfides a reader adds.
/// `poll` runs once per atom and once per sulfur.
pub(in crate::io) fn find_disulfides<'a, R: Ord + Copy, E>(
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
