//! Electron-domain perception: ideal bond lengths, atom shapes, and the domain
//! counts that placement reads.

use super::lengths;
use crate::molecule::valence_model::rdkit_inferred_hydrogen_count;
use crate::molecule::{BondOrder, Element, ImplicitHydrogens};
use crate::topology::graph::{Graph, SlotLiveness};
use crate::topology::{AtomIndex, Topology};
use crate::units::Length;

/// The ideal length of a bond of `order` between atoms of elements `a` and
/// `b`: a typical length for common pairs (C–H 1.09 Å, C=O 1.22 Å, …), and
/// otherwise the sum of the elements' Cordero covalent radii, shortened for
/// multiple bonds by Pauling's relation `0.71 Å · log10(order)`. Zero-order
/// and dative bonds take the single-bond length.
///
/// Returns `None` when an element has no covalent radius.
///
/// ```
/// use kekule::{molecule::{BondOrder, Element}, build::placement::ideal_bond_length};
/// use kekule::units::Length;
/// let carbon = Element::from_symbol("C").unwrap();
/// let length = ideal_bond_length(carbon, carbon, BondOrder::Double);
/// assert_eq!(length, Some(Length::from_angstrom(1.34)));
/// ```
pub fn ideal_bond_length(a: Element, b: Element, order: BondOrder) -> Option<Length> {
    lengths::ideal_length_angstrom(a, b, order).map(Length::from_angstrom)
}

/// The arrangement of an atom's electron domains.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum AtomShape {
    /// One domain, as of a hydrogen.
    Terminal,
    /// Two domains at 180°.
    Linear,
    /// Three coplanar domains at 120°.
    TrigonalPlanar,
    /// Four domains at 109.47°.
    Tetrahedral,
    /// Five domains: two axial, three equatorial.
    TrigonalBipyramidal,
    /// Six domains at 90°.
    Octahedral,
}

impl AtomShape {
    /// The number of domains the shape arranges.
    pub const fn domains(self) -> usize {
        match self {
            Self::Terminal => 1,
            Self::Linear => 2,
            Self::TrigonalPlanar => 3,
            Self::Tetrahedral => 4,
            Self::TrigonalBipyramidal => 5,
            Self::Octahedral => 6,
        }
    }

    pub(crate) const fn from_domains(domains: usize) -> Option<Self> {
        Some(match domains {
            1 => Self::Terminal,
            2 => Self::Linear,
            3 => Self::TrigonalPlanar,
            4 => Self::Tetrahedral,
            5 => Self::TrigonalBipyramidal,
            6 => Self::Octahedral,
            _ => return None,
        })
    }
}

/// An atom's perceived ideal geometry; see the [module](crate::build::placement) for the rules.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AtomDomains {
    pub(crate) domains: usize,
    pub(crate) shape: Option<AtomShape>,
    pub(crate) neighbors: usize,
    pub(crate) implicit_hydrogens: usize,
    pub(crate) lone_pairs: usize,
}

impl AtomDomains {
    /// The number of electron domains: neighbors, implicit hydrogens, and
    /// the lone pairs that take sites.
    pub const fn domain_count(&self) -> usize {
        self.domains
    }
    /// The arrangement of the atom's domains, or `None` for an atom with none
    /// (an isolated atom without hydrogens or lone pairs) or, from
    /// [`atom_domains`], with more than six.
    pub const fn shape(&self) -> Option<AtomShape> {
        self.shape
    }
    /// Graph neighbors, explicit hydrogens included.
    pub const fn neighbor_count(&self) -> usize {
        self.neighbors
    }
    /// Implicit hydrogens, which take free sites when made explicit.
    pub const fn implicit_hydrogens(&self) -> usize {
        self.implicit_hydrogens
    }
    /// Lone pairs that take sites of the shape; a conjugated nitrogen's lone
    /// pair takes none. Two radical electrons take one site, so a carbene,
    /// singlet (H–C–H about 102°) or triplet (about 134°), places bent at
    /// the trigonal 120°.
    pub const fn lone_pairs(&self) -> usize {
        self.lone_pairs
    }
    /// Sites left for new substituents: the shape's domains less neighbors
    /// and lone pairs. Implicit hydrogens count as free.
    pub fn free_site_count(&self) -> usize {
        self.shape.map_or(0, |shape| {
            shape
                .domains()
                .saturating_sub(self.neighbors + self.lone_pairs)
        })
    }
}

/// The ideal geometry of topology atom `atom`, or `None` when it names no
/// atom: from its element, formal charge, radical electrons, bond orders,
/// neighbors, and implicit hydrogens, by the rules placement applies to a
/// draft atom. An atom whose hydrogens are inferred counts those the valence
/// model infers from its bonds, whether or not perception is installed.
/// An atom of more than six domains has no [shape](AtomDomains::shape).
///
/// It reads the atom and its neighbors only, so it costs the same in a
/// molecule of five atoms as in a protein.
///
/// ```
/// use kekule::smiles;
/// use kekule::build::placement::{atom_domains, AtomShape};
///
/// // Acetamide: a tetrahedral methyl, a trigonal carbonyl carbon, and a
/// // planar amide nitrogen.
/// let topology = smiles::to_topology("CC(=O)N")?;
/// let shapes = topology
///     .atom_ids()
///     .map(|atom| atom_domains(&topology, atom).and_then(|domains| domains.shape()))
///     .collect::<Vec<_>>();
/// assert_eq!(shapes[0], Some(AtomShape::Tetrahedral));
/// assert_eq!(shapes[1], Some(AtomShape::TrigonalPlanar));
/// assert_eq!(shapes[3], Some(AtomShape::TrigonalPlanar));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn atom_domains(topology: &Topology, atom: AtomIndex) -> Option<AtomDomains> {
    let graph = topology.graph();
    let value = graph.atom(atom)?;
    let implicit = implicit_hydrogen_count(graph, atom)?;
    let mut neighbors = 0;
    let mut bond_valence = implicit;
    let mut coordinate_bonds = 0;
    let mut multiple = false;
    let mut conjugated = false;
    let nitrogen = value.element.atomic_number() == 7;
    for (_, bond) in graph.incident_bonds(atom)? {
        let order = bond.order;
        let other = bond.other_atom(atom);
        neighbors += 1;
        bond_valence += usize::from(order.valence());
        if matches!(order, BondOrder::Zero | BondOrder::Dative) {
            coordinate_bonds += 1;
        }
        multiple |= order.valence() > 1;
        let other_element = graph.atom(other).map(|other| other.element.atomic_number());
        if !conjugated && nitrogen && other_element.is_some_and(|z| (5..=8).contains(&z)) {
            conjugated = graph
                .incident_bonds(other)
                .into_iter()
                .flatten()
                .any(|(_, bond)| bond.order.valence() > 1);
        }
    }
    let (domains, lone_pairs) = perceive_domains(DomainInput {
        element: value.element,
        formal_charge: value.formal_charge,
        radical_electrons: value
            .radical
            .map_or(0, |radical| usize::from(radical.electron_count())),
        substituents: neighbors + implicit,
        bond_valence,
        coordinate_bonds,
        conjugated_nitrogen: conjugated && !multiple && value.formal_charge == 0,
    });
    Some(AtomDomains {
        domains,
        shape: AtomShape::from_domains(domains),
        neighbors,
        implicit_hydrogens: implicit,
        lone_pairs,
    })
}

/// The implicit hydrogens of graph atom `atom`: its fixed count, or those
/// the valence model infers from its bonds, as a draft counts them.
pub(crate) fn implicit_hydrogen_count<L: SlotLiveness>(
    graph: &Graph<L>,
    atom: AtomIndex,
) -> Option<usize> {
    let value = graph.atom(atom)?;
    Some(match value.hydrogens {
        ImplicitHydrogens::Fixed(count) => usize::from(count),
        ImplicitHydrogens::Inferred => {
            usize::from(rdkit_inferred_hydrogen_count(graph, atom, value))
        }
    })
}

/// The electron-domain count of an atom from its chemistry.
#[derive(Debug, Clone, Copy)]
pub(crate) struct DomainInput {
    pub(crate) element: Element,
    pub(crate) formal_charge: i8,
    pub(crate) radical_electrons: usize,
    /// Neighbors (any bond order) plus implicit hydrogens.
    pub(crate) substituents: usize,
    /// Bond orders plus implicit hydrogens.
    pub(crate) bond_valence: usize,
    /// Zero-order and dative bonds, which may take a lone pair.
    pub(crate) coordinate_bonds: usize,
    /// A three-coordinate nitrogen bonded to an atom with a multiple bond.
    pub(crate) conjugated_nitrogen: bool,
}

/// The domain count, which may be zero or exceed six, and the lone pairs
/// that take sites among them.
pub(crate) fn perceive_domains(input: DomainInput) -> (usize, usize) {
    let lone_pairs = valence_electrons(input.element.atomic_number()).map_or(0, |valence| {
        let free = i64::from(valence)
            - i64::from(input.formal_charge)
            - i64::try_from(input.bond_valence).unwrap_or(i64::MAX / 4);
        let free = usize::try_from(free.max(0)).expect("non-negative");
        let radical = input.radical_electrons.min(free);
        // Each two radical electrons take a site, as a carbene's do: a
        // singlet's lone pair, or a triplet's in-plane electron (its other
        // one is in the p orbital). A single one, as of a methyl radical,
        // takes none.
        let pairs = (free - radical) / 2 + radical / 2;
        // A coordinate bond donates one of the atom's own pairs.
        pairs.saturating_sub(input.coordinate_bonds)
    });
    if input.conjugated_nitrogen && lone_pairs == 1 && input.substituents == 3 {
        return (3, 0);
    }
    (input.substituents + lone_pairs, lone_pairs)
}

/// Whether placement perceives the lone pairs of `element`, an s- or p-block
/// element, so its shape follows its electrons rather than its neighbors.
pub(crate) const fn models_lone_pairs(element: Element) -> bool {
    valence_electrons(element.atomic_number()).is_some()
}

/// Valence electrons of s- and p-block elements; `None` elsewhere.
const fn valence_electrons(atomic_number: u8) -> Option<u8> {
    Some(match atomic_number {
        1 | 2 => atomic_number,
        3..=10 => atomic_number - 2,
        11..=18 => atomic_number - 10,
        19 | 37 | 55 | 87 => 1,
        20 | 38 | 56 | 88 => 2,
        31..=36 => atomic_number - 28,
        49..=54 => atomic_number - 46,
        81..=86 => atomic_number - 78,
        113..=118 => atomic_number - 110,
        _ => return None,
    })
}

#[cfg(test)]
mod tests;
