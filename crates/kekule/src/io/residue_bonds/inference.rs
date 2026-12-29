//! What readers infer from the atoms and bonds a source shows, over any
//! numbering of them: the mmCIF and PDB readers apply these rules to the atoms
//! they stage, and the PDB and mmCIF writers ask them what a reader will make
//! of the records they write.
use crate::algorithms::{beyond_bonding_distance, within_bonding_distance};
use std::collections::BTreeMap;

use crate::algorithms::{metal_bond_reading, MetalBondReading};
use crate::ccd::{Component, ComponentBond, ComponentLinking, TemplateSources};
use crate::math::Point3;
use crate::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};

use super::protonation::{AtomEvidence, AtomState, ResidueEvidence};
use super::{
    hydrogen_sites, is_hydrogen, link_valence, HydrogenSite, PolymerLink, SourceBondOrder,
};

/// Whether readers record a bond of `order` between atoms of different
/// residues as metal coordination, connection metadata rather than a bond.
pub(in crate::io) fn is_coordination(order: BondOrder) -> bool {
    order == BondOrder::Dative
}

/// An atom bonded to a heavy atom of a templated residue, as readers count
/// it toward the atom's protonation.
#[derive(Debug, Clone, Copy)]
pub(in crate::io) enum BondedAtom<'a> {
    /// A hydrogen of the same residue.
    Hydrogen(HydrogenSite<'a>),
    /// A heavy atom of the same residue.
    Inside,
    /// An atom of another residue, a hydrogen too, by a bond of this order.
    Outside(BondOrder),
}

impl<'a> BondedAtom<'a> {
    /// `hydrogen` is the bonded atom's site if it is a hydrogen.
    pub(in crate::io) fn new(
        same_residue: bool,
        order: BondOrder,
        hydrogen: Option<HydrogenSite<'a>>,
    ) -> Self {
        match (same_residue, hydrogen) {
            (false, _) => Self::Outside(order),
            (true, Some(site)) => Self::Hydrogen(site),
            (true, None) => Self::Inside,
        }
    }
}

/// What the atoms bonded to a heavy atom, `coordination` records between it
/// and other residues, and the charge the source states show about it.
pub(in crate::io) fn atom_evidence<'a>(
    bonded: impl IntoIterator<Item = BondedAtom<'a>>,
    coordination: usize,
    stated: Option<i8>,
) -> AtomEvidence {
    let mut evidence = AtomEvidence {
        coordination,
        stated,
        ..AtomEvidence::default()
    };
    let mut sites = Vec::new();
    for atom in bonded {
        match atom {
            BondedAtom::Hydrogen(site) => sites.push(site),
            BondedAtom::Inside => {}
            BondedAtom::Outside(order) if is_coordination(order) => evidence.coordination += 1,
            BondedAtom::Outside(order) => evidence.links += link_valence(order),
        }
    }
    evidence.hydrogens = hydrogen_sites(sites);
    evidence
}

impl<'c> ResidueEvidence<'c> {
    /// The evidence of a residue read with `component`, whose matched heavy
    /// atoms show `heavy`, by template name. `polymer` says whether it has a
    /// position along a polymer chain.
    pub(in crate::io) fn new(
        component: &Component,
        heavy: BTreeMap<&'c str, AtomEvidence>,
        has_hydrogens: bool,
        polymer: bool,
    ) -> Self {
        Self {
            heavy,
            has_hydrogens,
            dictionary: component.force_field().is_none(),
            polymer,
        }
    }
}

impl AtomState {
    /// The implicit hydrogens readers fix on the atom, which has `explicit`
    /// hydrogen neighbours, or `None` when valence gives them.
    pub(in crate::io) fn fixed_hydrogens(&self, explicit: usize) -> Option<ImplicitHydrogens> {
        self.fixed.then(|| {
            let count = self.hydrogens.saturating_sub(explicit);
            ImplicitHydrogens::Fixed(u8::try_from(count).unwrap_or(u8::MAX))
        })
    }
}

/// The hydrogens readers drop, by place in `atoms`: those of zero occupancy
/// in a residue whose heavy atoms have occupancy, which mark places nobody
/// observed. Each atom is its residue, its element and its occupancy.
pub(in crate::io) fn unobserved_hydrogens<R: Ord>(
    atoms: impl Iterator<Item = (R, Element, Option<f64>)> + Clone,
) -> Vec<bool> {
    let empty = |element, occupancy| is_hydrogen(element) && occupancy == Some(0.0);
    if !(atoms.clone()).any(|(_, element, occupancy)| empty(element, occupancy)) {
        return vec![false; atoms.count()];
    }
    let observed = atoms
        .clone()
        .filter(|&(_, element, occupancy)| {
            !is_hydrogen(element) && occupancy.is_some_and(|occupancy| occupancy > 0.0)
        })
        .map(|(residue, ..)| residue)
        .collect::<std::collections::BTreeSet<_>>();
    atoms
        .map(|(residue, element, occupancy)| {
            empty(element, occupancy) && observed.contains(&residue)
        })
        .collect()
}

/// Why an atom keeps its residue from matching a template.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::io) enum Mismatch {
    /// The template atom of its name, by index, has another element.
    Element(usize),
    /// Another atom matches its template atom, by index.
    Repeated(usize),
    /// A heavy atom the template does not name.
    Unnamed,
}

/// A residue's atoms matched to a template's by name and element.
#[derive(Debug, Clone)]
pub(in crate::io) struct TemplateMatch<A> {
    /// The atoms by template atom index.
    pub(in crate::io) matched: BTreeMap<usize, A>,
    /// The hydrogens the template does not name.
    pub(in crate::io) strays: Vec<A>,
}

/// Matches a residue's `atoms`, by name and element, to `component`'s, or
/// names the first that fits none and why.
pub(in crate::io) fn match_template<'n, A: Copy>(
    component: &Component,
    atoms: impl IntoIterator<Item = (&'n str, Element, A)>,
) -> Result<TemplateMatch<A>, (A, Mismatch)> {
    let mut matched = BTreeMap::new();
    let mut strays = Vec::new();
    for (name, element, id) in atoms {
        match component.atom(name) {
            Some((index, atom)) if atom.element() != element => {
                return Err((id, Mismatch::Element(index)));
            }
            Some((index, _)) => {
                if matched.insert(index, id).is_some() {
                    return Err((id, Mismatch::Repeated(index)));
                }
            }
            None if is_hydrogen(element) => strays.push(id),
            None => return Err((id, Mismatch::Unnamed)),
        }
    }
    Ok(TemplateMatch { matched, strays })
}

/// The bond `component` lists between two of its atoms.
pub(in crate::io) fn template_bond(
    component: &Component,
    [a, b]: [usize; 2],
) -> Option<&ComponentBond> {
    component
        .bonds()
        .iter()
        .find(|bond| bond.atoms() == [a, b] || bond.atoms() == [b, a])
}

/// Whether readers leave out a template's bond between `hydrogen` and
/// `anchor`: it lies beyond bonding distance, and another heavy atom of the
/// residue, among `others`, lies within it, as when a writer names a
/// hydrogen after another template atom.
pub(in crate::io) fn leaves_out_hydrogen(
    hydrogen: (Element, Point3),
    anchor: (Element, Point3),
    others: impl IntoIterator<Item = (Element, Point3)>,
) -> bool {
    beyond_bonding_distance(hydrogen, anchor)
        && others
            .into_iter()
            .any(|other| !is_hydrogen(other.0) && within_bonding_distance(hydrogen, other))
}

/// The bonds of a non-metal that metal bonds without a stated type join, as
/// readers stage them.
#[derive(Debug, Clone, Copy, Default)]
pub(in crate::io) struct DonorBonds {
    /// The untyped metal bonds of its residue that join it.
    undecided: usize,
    /// The valence its other bonds give it, aromatic ones as single.
    other: usize,
    /// Whether a bond awaiting aromatic localization joins it.
    aromatic: bool,
}

impl DonorBonds {
    pub(in crate::io) fn add_undecided(&mut self) {
        self.undecided += 1;
    }

    /// Adds a bond its records or the residue's template give an `order`.
    pub(in crate::io) fn add(&mut self, order: BondOrder, aromatic: bool) {
        self.other += link_valence(order);
        self.aromatic |= aromatic;
    }

    /// Adds a bond of the residue's template.
    pub(in crate::io) fn add_template(&mut self, bond: &ComponentBond) {
        let order = SourceBondOrder::of_template(bond);
        self.add(order.staged_order(), order == SourceBondOrder::Aromatic);
    }

    /// How readers take an untyped metal bond of `donor` in a residue with
    /// or without `hydrogens`, or `None` where the reading under which the
    /// residue's aromatic bonds localize decides.
    pub(in crate::io) fn reading(self, donor: &Atom, hydrogens: bool) -> Option<MetalBondReading> {
        let localizes = self.aromatic && hydrogens && self.undecided == 1;
        (!localizes).then(|| metal_bond_reading(donor, self.other, self.undecided, hydrogens))
    }
}

/// The linkage readers expect between two residues adjacent in a chain whose
/// source declares no polymer type, by their component names, with the
/// caller's library first.
pub(in crate::io) fn undeclared_link(
    templates: TemplateSources<'_>,
    components: [&str; 2],
) -> Option<PolymerLink> {
    let [left, right] = components.map(|component| {
        templates
            .linking(component)
            .unwrap_or(ComponentLinking::None)
    });
    PolymerLink::undeclared(left, right)
}

/// A residue at a position along a polymer chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::io) struct PolymerPlace<C, R> {
    pub(in crate::io) chain: C,
    pub(in crate::io) position: i32,
    pub(in crate::io) residue: R,
}

/// The neighbours of a polymer residue along its chain.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(in crate::io) struct PolymerSides {
    /// Whether the chain has residues before and after it.
    pub(in crate::io) ends: [bool; 2],
    /// Whether those are residues its sequence lists but the model lacks.
    pub(in crate::io) unmodelled: [bool; 2],
}

/// The pairs of residues readers take as adjacent along a chain, the
/// earlier first, chain by chain. Positions count unmodelled residues, as
/// mmCIF `label_seq_id` does, so only consecutive ones are adjacent.
pub(in crate::io) fn adjacent_residues<C: Ord + Copy, R: Copy>(
    places: &[PolymerPlace<C, R>],
) -> Vec<[R; 2]> {
    let mut places = places.to_vec();
    places.sort_by_key(|place| (place.chain, place.position));
    places
        .windows(2)
        .filter(|pair| {
            pair[0].chain == pair[1].chain && pair[1].position == pair[0].position.saturating_add(1)
        })
        .map(|pair| [pair[0].residue, pair[1].residue])
        .collect()
}

/// What lies beside each residue at `places`. A chain whose sequence has a
/// `length` continues to its ends. Without one, a residue modelled at the
/// next position is a neighbour, and a break between two such residues is a
/// gap unless one of them shows a true end there: then it ends both.
/// `true_ends` tells whether a residue shows one before and after it, or
/// `None` for one without a template.
pub(in crate::io) fn polymer_sides<C: Ord + Copy, R: Ord + Copy, E>(
    places: &[PolymerPlace<C, R>],
    length: impl Fn(C) -> Option<i32>,
    mut true_ends: impl FnMut(R) -> Result<Option<[bool; 2]>, E>,
) -> Result<BTreeMap<R, PolymerSides>, E> {
    let modelled = places
        .iter()
        .map(|place| ((place.chain, place.position), place.residue))
        .collect::<BTreeMap<_, _>>();
    let has = |chain, position| modelled.contains_key(&(chain, position));
    let mut sides = BTreeMap::new();
    let mut shown = BTreeMap::new();
    for &PolymerPlace {
        chain,
        position,
        residue,
    } in places
    {
        let beside = [
            has(chain, position.saturating_sub(1)),
            has(chain, position.saturating_add(1)),
        ];
        let Some(length) = length(chain) else {
            sides.insert(
                residue,
                PolymerSides {
                    ends: beside,
                    unmodelled: [false; 2],
                },
            );
            if let Some(ends) = true_ends(residue)? {
                shown.insert((chain, position), (residue, ends));
            }
            continue;
        };
        let ends = [position > 1, position < length];
        sides.insert(
            residue,
            PolymerSides {
                ends,
                unmodelled: [ends[0] && !beside[0], ends[1] && !beside[1]],
            },
        );
    }
    for (&(chain, position), &(residue, own)) in &shown {
        let Some(&(next, next_own)) = shown.get(&(chain, position.saturating_add(1))) else {
            continue;
        };
        if own[1] || next_own[0] {
            for (residue, side) in [(residue, 1), (next, 0)] {
                if let Some(sides) = sides.get_mut(&residue) {
                    sides.ends[side] = false;
                }
            }
        }
    }
    Ok(sides)
}

#[cfg(test)]
mod tests;
