//! The restore path: molecules and topologies rebuilt from decoded parts.
//!
//! The decoder checks codes, value ranges, and counts as it reads. This
//! module makes every other check of a stored molecule or topology, and
//! [`Violation`] names each one. The set is fixed: removing a check is
//! allowed, and adding one is a format break, because files that loaded
//! before would fail to load. Editor and builder rules do not apply here;
//! editors repair what those rules reject.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use crate::diagnostics::{Capitalized, DiagnosticKind};
use crate::fixed_u32_id::FixedId;
use crate::molecule::{Atom, Bond, BondOrder, Graph, ImplicitHydrogens, Molecule, MoleculeProperties, Slots, StereoCarrier, StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupId};
use crate::topology::{AtomIndex, BondIndex};
use crate::perception::Perception;
use crate::topology::{
    AtomSiteId, HierarchyBuilder, AtomIndex, MoleculeClass, MoleculeDefinitionId,
    MoleculeInstanceId, RawAtomSites, RawChain, RawHierarchyError, RawResidues, Topology,
    TopologyProperties,
};

/// One check of the restore path that stored parts fail.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Violation {
    /// The molecule has no atoms.
    NoAtoms,
    /// A bond names an atom past the molecule's atoms.
    BondAtomMissing { bond: BondIndex, atom: AtomIndex },
    /// A bond joins an atom to itself.
    SelfBond { bond: BondIndex, atom: AtomIndex },
    /// Two bonds join the same two atoms.
    DuplicateBond { bond: BondIndex, previous: BondIndex },
    /// A stored bond order of an atom is not a permutation of its bonds.
    AdjacencyOrder { atom: AtomIndex },
    /// The molecule has more than one component.
    Disconnected { components: usize },
    /// A stereo element names an atom past the molecule's atoms.
    StereoAtomMissing {
        element: StereoElementId,
        atom: AtomIndex,
    },
    /// A stereo element names a bond past the molecule's bonds.
    StereoBondMissing {
        element: StereoElementId,
        bond: BondIndex,
    },
    /// Two stereo elements share a focus.
    DuplicateFocus {
        element: StereoElementId,
        previous: StereoElementId,
    },
    /// A tetrahedral element lists a carrier twice.
    DuplicateCarrier {
        element: StereoElementId,
        carrier: StereoCarrier,
    },
    /// A tetrahedral carrier atom is not bonded to the center.
    CarrierNotBonded {
        element: StereoElementId,
        carrier: StereoCarrier,
    },
    /// A neighbor of a tetrahedral center is none of its carriers.
    NeighborNotCarrier {
        element: StereoElementId,
        neighbor: AtomIndex,
    },
    /// A center's fixed hydrogen count differs from its implicit-hydrogen
    /// carriers.
    HydrogenCarriers {
        element: StereoElementId,
        atom: AtomIndex,
        fixed: u8,
        carriers: usize,
    },
    /// A double-bond element's bond is not double.
    NotDouble {
        element: StereoElementId,
        bond: BondIndex,
        order: BondOrder,
    },
    /// A double-bond element's focus atoms are neither its bond's ends nor
    /// the ends of the odd cumulene whose middle bond it is.
    FocusNotBondEnds {
        element: StereoElementId,
        bond: BondIndex,
    },
    /// An allene element's center is not the middle atom of a cumulated
    /// chain with an even number of double bonds whose ends are its focus
    /// atoms.
    NotAlleneCenter {
        element: StereoElementId,
        center: AtomIndex,
    },
    /// A double-bond carrier is a lone pair.
    LonePairCarrier {
        element: StereoElementId,
        endpoint: AtomIndex,
    },
    /// A double-bond, cumulene or allene carrier is the other focus atom
    /// or in the cumulated chain.
    CarrierIsFocus {
        element: StereoElementId,
        endpoint: AtomIndex,
    },
    /// A double-bond carrier atom is not bonded to its endpoint.
    CarrierNotOnEndpoint {
        element: StereoElementId,
        endpoint: AtomIndex,
        carrier: StereoCarrier,
    },
    /// An implicit-hydrogen carrier's endpoint has a fixed count of zero.
    NoHydrogenToCarry {
        element: StereoElementId,
        endpoint: AtomIndex,
    },
    /// A double-bond endpoint or an axis end has more than two substituents.
    Overcoordinated {
        element: StereoElementId,
        atom: AtomIndex,
        substituents: usize,
    },
    /// An axis carrier is not an atom.
    AxisCarrierNotAtom {
        element: StereoElementId,
        carrier: StereoCarrier,
    },
    /// An axis carrier is bonded to neither axis end, or to both.
    AxisCarrierNotOnOneEnd {
        element: StereoElementId,
        carrier: AtomIndex,
    },
    /// Both axis carriers are on the same end.
    AxisCarriersOnOneEnd { element: StereoElementId },
    /// A stereo group has no members.
    EmptyGroup { group: StereoGroupId },
    /// A stereo group names an element past the molecule's elements.
    GroupMemberMissing {
        group: StereoGroupId,
        element: StereoElementId,
    },
    /// A stereo group lists a member twice.
    DuplicateGroupMember {
        group: StereoGroupId,
        element: StereoElementId,
    },
    /// A stereo element is a member of two groups.
    ElementInTwoGroups {
        element: StereoElementId,
        groups: [StereoGroupId; 2],
    },
    /// The topology has no instances.
    NoInstances,
    /// An instance names a definition past the stored definitions.
    InstanceDefinitionMissing {
        instance: MoleculeInstanceId,
        definition: MoleculeDefinitionId,
    },
    /// A definition has no instance.
    DefinitionUnused { definition: MoleculeDefinitionId },
    /// The stored atom order has the wrong number of atoms.
    AtomOrderLength { expected: usize, found: usize },
    /// The stored atom order names an atom no instance holds.
    AtomOrderAtomMissing { atom: AtomIndex },
    /// The stored atom order lists an atom twice.
    AtomOrderDuplicate { atom: AtomIndex },
    /// The chains, residues, and sites do not form a hierarchy.
    Hierarchy(RawHierarchyError),
    /// A site places an atom no instance holds.
    SiteAtomMissing {
        site: AtomSiteId,
        atom: AtomIndex,
    },
}

impl Violation {
    /// The diagnostic kind a read that fails this check reports.
    pub(crate) fn kind(&self) -> DiagnosticKind {
        match self {
            Self::BondAtomMissing { .. }
            | Self::StereoAtomMissing { .. }
            | Self::StereoBondMissing { .. }
            | Self::GroupMemberMissing { .. }
            | Self::InstanceDefinitionMissing { .. }
            | Self::AtomOrderAtomMissing { .. }
            | Self::SiteAtomMissing { .. }
            | Self::Hierarchy(
                RawHierarchyError::InvalidResidue(_) | RawHierarchyError::InvalidAtomSite(_),
            ) => DiagnosticKind::InvalidReference,
            Self::Hierarchy(RawHierarchyError::CapacityExceeded(_)) => DiagnosticKind::Limit,
            Self::AdjacencyOrder { .. }
            | Self::NoInstances
            | Self::DefinitionUnused { .. }
            | Self::AtomOrderLength { .. }
            | Self::AtomOrderDuplicate { .. }
            | Self::Hierarchy(_) => DiagnosticKind::Inconsistent,
            _ => DiagnosticKind::Chemistry,
        }
    }
}

impl fmt::Display for Violation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoAtoms => f.write_str("The molecule has no atoms."),
            Self::BondAtomMissing { bond, atom } => {
                write!(f, "{} joins {atom}, which is missing.", Capitalized(bond))
            }
            Self::SelfBond { bond, atom } => {
                write!(f, "{} joins {atom} to itself.", Capitalized(bond))
            }
            Self::DuplicateBond { bond, previous } => {
                write!(f, "{} joins the atoms {previous} joins.", Capitalized(bond))
            }
            Self::AdjacencyOrder { atom } => write!(
                f,
                "The stored bond order of {atom} does not list each of its bonds once."
            ),
            Self::Disconnected { components } => write!(
                f,
                "The molecule is not connected. It has {components} components."
            ),
            Self::StereoAtomMissing { element, atom } => {
                write!(
                    f,
                    "{} names {atom}, which is missing.",
                    Capitalized(element)
                )
            }
            Self::StereoBondMissing { element, bond } => {
                write!(
                    f,
                    "{} names {bond}, which is missing.",
                    Capitalized(element)
                )
            }
            Self::DuplicateFocus { element, previous } => {
                write!(f, "{} has the focus of {previous}.", Capitalized(element))
            }
            Self::DuplicateCarrier { element, carrier } => {
                write!(f, "{} lists {carrier} twice.", Capitalized(element))
            }
            Self::CarrierNotBonded { element, carrier } => write!(
                f,
                "The carrier {carrier} of {element} is not bonded to its center."
            ),
            Self::NeighborNotCarrier { element, neighbor } => write!(
                f,
                "The neighbor {neighbor} of the center of {element} is none of its carriers."
            ),
            Self::HydrogenCarriers {
                element,
                atom,
                fixed,
                carriers,
            } => write!(
                f,
                "{} has {carriers} implicit-hydrogen carriers, and {atom} has {fixed} fixed \
                 implicit hydrogens.",
                Capitalized(element)
            ),
            Self::NotDouble {
                element,
                bond,
                order,
            } => write!(
                f,
                "The focus {bond} of {element} is a {order} bond, not a double bond."
            ),
            Self::FocusNotBondEnds { element, bond } => write!(
                f,
                "The focus atoms of {element} are not the ends of {bond} or of the cumulene around it."
            ),
            Self::NotAlleneCenter { element, center } => write!(
                f,
                "{} of {element} is not the middle atom of an allene whose ends are the focus atoms.",
                Capitalized(center)
            ),
            Self::LonePairCarrier { element, endpoint } => {
                write!(f, "The carrier of {endpoint} in {element} is a lone pair.")
            }
            Self::CarrierIsFocus { element, endpoint } => write!(
                f,
                "The carrier of {endpoint} in {element} is on the double bond or cumulated chain."
            ),
            Self::CarrierNotOnEndpoint {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "The carrier {carrier} of {element} is not bonded to {endpoint}."
            ),
            Self::NoHydrogenToCarry { element, endpoint } => write!(
                f,
                "The implicit-hydrogen carrier of {endpoint} in {element} stands for a \
                 hydrogen that {endpoint} does not have."
            ),
            Self::Overcoordinated {
                element,
                atom,
                substituents,
            } => write!(
                f,
                "{} of {element} has {substituents} substituents, more than two.",
                Capitalized(atom)
            ),
            Self::AxisCarrierNotAtom { element, carrier } => {
                write!(f, "The carrier {carrier} of {element} is not an atom.")
            }
            Self::AxisCarrierNotOnOneEnd { element, carrier } => write!(
                f,
                "The carrier {carrier} of {element} is not bonded to exactly one axis end."
            ),
            Self::AxisCarriersOnOneEnd { element } => {
                write!(f, "Both carriers of {element} are on the same axis end.")
            }
            Self::EmptyGroup { group } => write!(f, "{} has no members.", Capitalized(group)),
            Self::GroupMemberMissing { group, element } => write!(
                f,
                "{} lists {element}, which is missing.",
                Capitalized(group)
            ),
            Self::DuplicateGroupMember { group, element } => {
                write!(f, "{} lists {element} twice.", Capitalized(group))
            }
            Self::ElementInTwoGroups { element, groups } => write!(
                f,
                "{} is a member of {} and {}.",
                Capitalized(element),
                groups[0],
                groups[1]
            ),
            Self::NoInstances => f.write_str("The topology has no instances."),
            Self::InstanceDefinitionMissing {
                instance,
                definition,
            } => write!(
                f,
                "{} refers to {definition}, which is missing.",
                Capitalized(instance)
            ),
            Self::DefinitionUnused { definition } => {
                write!(f, "{} has no instance.", Capitalized(definition))
            }
            Self::AtomOrderLength { expected, found } => write!(
                f,
                "The stored atom order lists {found} atoms, and the instances hold {expected}."
            ),
            Self::AtomOrderAtomMissing { atom } => write!(
                f,
                "The stored atom order lists {atom}, which no instance holds."
            ),
            Self::AtomOrderDuplicate { atom } => {
                write!(f, "The stored atom order lists {atom} twice.")
            }
            Self::Hierarchy(error) => error.fmt(f),
            Self::SiteAtomMissing { site, atom } => write!(
                f,
                "{} places {atom}, which no instance holds.",
                Capitalized(site)
            ),
        }
    }
}

impl std::error::Error for Violation {}

/// The decoded parts of one molecule.
#[derive(Debug, Clone)]
pub(crate) struct MoleculeParts {
    pub(crate) atoms: Vec<Atom>,
    pub(crate) bonds: Vec<Bond>,
    /// Each atom's bonds in stored order; `None` keeps bond order.
    pub(crate) adjacency: Option<Vec<Vec<BondIndex>>>,
    pub(crate) stereo: Vec<StereoElementKind>,
    pub(crate) groups: Vec<StereoGroup>,
    pub(crate) properties: MoleculeProperties,
}

/// A restored molecule, without perception, and whether restoring brought
/// stored stereo into its canonical form.
pub(crate) struct RestoredMolecule {
    pub(crate) molecule: Molecule,
    pub(crate) stereo_rewritten: bool,
}

/// Rebuilds a molecule from stored parts. Stored stereo is brought into its
/// canonical form, which never fails.
pub(crate) fn molecule(parts: MoleculeParts) -> Result<RestoredMolecule, Violation> {
    let MoleculeParts {
        atoms,
        bonds,
        adjacency,
        stereo,
        groups,
        properties,
    } = parts;
    if atoms.is_empty() {
        return Err(Violation::NoAtoms);
    }
    let atom_count = atoms.len();
    let mut lists = vec![Vec::new(); atom_count];
    for (index, bond) in bonds.iter().enumerate() {
        let id = BondIndex::from_index(index);
        for atom in [bond.a, bond.b] {
            if atom.index() >= atom_count {
                return Err(Violation::BondAtomMissing { bond: id, atom });
            }
        }
        if bond.a == bond.b {
            return Err(Violation::SelfBond {
                bond: id,
                atom: bond.a,
            });
        }
        // The shorter list holds the previous bond, if any.
        let (near, far) = if lists[bond.a.index()].len() <= lists[bond.b.index()].len() {
            (bond.a, bond.b)
        } else {
            (bond.b, bond.a)
        };
        if let Some(&previous) = lists[near.index()]
            .iter()
            .find(|other: &&BondIndex| bonds[other.index()].other_atom(near) == far)
        {
            return Err(Violation::DuplicateBond { bond: id, previous });
        }
        lists[bond.a.index()].push(id);
        lists[bond.b.index()].push(id);
    }
    if let Some(stored) = adjacency {
        debug_assert_eq!(stored.len(), atom_count);
        for (index, (list, stored)) in lists.iter_mut().zip(stored).enumerate() {
            let mut sorted = stored.clone();
            sorted.sort_unstable();
            // Bond order lists each atom's bonds in ascending ID order.
            if sorted != *list {
                return Err(Violation::AdjacencyOrder {
                    atom: AtomIndex::from_index(index),
                });
            }
            *list = stored;
        }
    }
    let mut graph: Graph = Graph {
        atoms: Slots::from_values(atoms),
        bonds: Slots::from_values(bonds),
        adjacency: lists,
        stereo_elements: Slots::from_values(Vec::new()),
        stereo_groups: Slots::from_values(Vec::new()),
    };
    if !graph.is_connected() {
        return Err(Violation::Disconnected {
            components: graph.connected_components().len(),
        });
    }

    let mut foci = BTreeMap::new();
    for (index, kind) in stereo.iter().enumerate() {
        let element = StereoElementId::from_index(index);
        check_element(&graph, element, kind)?;
        if let Some(previous) = foci.insert(kind.focus(), element) {
            return Err(Violation::DuplicateFocus { element, previous });
        }
    }
    let mut membership: Vec<Option<StereoGroupId>> = vec![None; stereo.len()];
    for (index, group) in groups.iter().enumerate() {
        let id = StereoGroupId::from_index(index);
        if group.members.is_empty() {
            return Err(Violation::EmptyGroup { group: id });
        }
        for &member in &group.members {
            let slot = membership
                .get_mut(member.index())
                .ok_or(Violation::GroupMemberMissing {
                    group: id,
                    element: member,
                })?;
            match *slot {
                Some(other) if other == id => {
                    return Err(Violation::DuplicateGroupMember {
                        group: id,
                        element: member,
                    })
                }
                Some(other) => {
                    return Err(Violation::ElementInTwoGroups {
                        element: member,
                        groups: [other, id],
                    })
                }
                None => *slot = Some(id),
            }
        }
    }

    let mut stereo_rewritten = false;
    let elements = stereo
        .into_iter()
        .zip(membership)
        .map(|(kind, group)| {
            let stored = StereoElement { kind, group };
            let mut element = stored.clone();
            graph.canonicalize_stereo_element(&mut element);
            stereo_rewritten |= element != stored;
            element
        })
        .collect();
    graph.stereo_elements = Slots::from_values(elements);
    graph.stereo_groups = Slots::from_values(groups);
    Ok(RestoredMolecule {
        molecule: Molecule {
            graph,
            perception: Perception::default(),
            properties,
        },
        stereo_rewritten,
    })
}

/// Checks one stored stereo element against the restored graph.
fn check_element(
    graph: &Graph,
    element: StereoElementId,
    kind: &StereoElementKind,
) -> Result<(), Violation> {
    let atom = |atom: AtomIndex| -> Result<&Atom, Violation> {
        graph
            .atom(atom)
            .ok_or(Violation::StereoAtomMissing { element, atom })
    };
    let bond = |bond: BondIndex| -> Result<&Bond, Violation> {
        graph
            .bond(bond)
            .ok_or(Violation::StereoBondMissing { element, bond })
    };
    let carrier_atoms = |carriers: &[StereoCarrier]| -> Result<(), Violation> {
        for carrier in carriers {
            if let StereoCarrier::Atom(carrier) = *carrier {
                atom(carrier)?;
            }
        }
        Ok(())
    };
    let bonded = |a: AtomIndex, b: AtomIndex| graph.bond_between(a, b).is_some();
    // The substituents of `end` other than `other`, at most two.
    let substituents = |end: AtomIndex, other: AtomIndex| -> Result<(), Violation> {
        let count = graph
            .neighbors(end)
            .into_iter()
            .flatten()
            .filter(|&neighbor| neighbor != other)
            .count();
        if count > 2 {
            return Err(Violation::Overcoordinated {
                element,
                atom: end,
                substituents: count,
            });
        }
        Ok(())
    };
    // The ends of a double bond, cumulene or allene, each with its
    // neighbor toward the other end and its carrier.
    let check_ends = |element, ends: [(AtomIndex, AtomIndex, StereoCarrier); 2]| {
        for (endpoint, _, carrier) in ends {
            if carrier == StereoCarrier::ImplicitLonePair {
                return Err(Violation::LonePairCarrier { element, endpoint });
            }
        }
        carrier_atoms(&[ends[0].2, ends[1].2])?;
        for (endpoint, inner, carrier) in ends {
            if let StereoCarrier::Atom(carrier_atom) = carrier {
                if carrier_atom == inner {
                    return Err(Violation::CarrierIsFocus { element, endpoint });
                }
                if !bonded(endpoint, carrier_atom) {
                    return Err(Violation::CarrierNotOnEndpoint {
                        element,
                        endpoint,
                        carrier,
                    });
                }
            }
        }
        for (endpoint, inner, _) in ends {
            substituents(endpoint, inner)?;
        }
        for (endpoint, _, carrier) in ends {
            if carrier == StereoCarrier::ImplicitHydrogen
                && atom(endpoint)?.hydrogens() == ImplicitHydrogens::Fixed(0)
            {
                return Err(Violation::NoHydrogenToCarry { element, endpoint });
            }
        }
        Ok(())
    };
    match kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let center = stereo.center;
            let center_atom = atom(center)?;
            for (index, &carrier) in stereo.carriers.iter().enumerate() {
                if stereo.carriers[..index].contains(&carrier) {
                    return Err(Violation::DuplicateCarrier { element, carrier });
                }
            }
            carrier_atoms(&stereo.carriers)?;
            for &carrier in &stereo.carriers {
                if let StereoCarrier::Atom(other) = carrier {
                    if !bonded(center, other) {
                        return Err(Violation::CarrierNotBonded { element, carrier });
                    }
                }
            }
            if let Some(neighbor) = graph
                .neighbors(center)
                .into_iter()
                .flatten()
                .find(|&neighbor| !stereo.carriers.contains(&StereoCarrier::Atom(neighbor)))
            {
                return Err(Violation::NeighborNotCarrier { element, neighbor });
            }
            if let ImplicitHydrogens::Fixed(fixed) = center_atom.hydrogens() {
                let carriers = stereo
                    .carriers
                    .iter()
                    .filter(|&&carrier| carrier == StereoCarrier::ImplicitHydrogen)
                    .count();
                if usize::from(fixed) != carriers {
                    return Err(Violation::HydrogenCarriers {
                        element,
                        atom: center,
                        fixed,
                        carriers,
                    });
                }
            }
        }
        StereoElementKind::DoubleBond(stereo) => {
            let focus = bond(stereo.bond)?;
            if focus.order != BondOrder::Double {
                return Err(Violation::NotDouble {
                    element,
                    bond: stereo.bond,
                    order: focus.order,
                });
            }
            let [(left, left_inner), (right, right_inner)] = graph
                .double_bond_stereo_ends(stereo)
                .ok_or(Violation::FocusNotBondEnds {
                    element,
                    bond: stereo.bond,
                })?;
            check_ends(
                element,
                [
                    (left, left_inner, stereo.left_carrier),
                    (right, right_inner, stereo.right_carrier),
                ],
            )?;
        }
        StereoElementKind::Allene(stereo) => {
            let [(left, left_inner), (right, right_inner)] = graph
                .allene_stereo_ends(stereo)
                .ok_or(Violation::NotAlleneCenter {
                    element,
                    center: stereo.center,
                })?;
            check_ends(
                element,
                [
                    (left, left_inner, stereo.left_carrier),
                    (right, right_inner, stereo.right_carrier),
                ],
            )?;
        }
        StereoElementKind::Axis(stereo) => {
            let axis = bond(stereo.axis)?;
            carrier_atoms(&stereo.carriers)?;
            let mut ends = [false; 2];
            for &carrier in &stereo.carriers {
                let StereoCarrier::Atom(carrier_atom) = carrier else {
                    return Err(Violation::AxisCarrierNotAtom { element, carrier });
                };
                let on = [
                    carrier_atom != axis.b && bonded(axis.a, carrier_atom),
                    carrier_atom != axis.a && bonded(axis.b, carrier_atom),
                ];
                if on[0] == on[1] {
                    return Err(Violation::AxisCarrierNotOnOneEnd {
                        element,
                        carrier: carrier_atom,
                    });
                }
                let end = usize::from(on[1]);
                if std::mem::replace(&mut ends[end], true) {
                    return Err(Violation::AxisCarriersOnOneEnd { element });
                }
            }
            for (end, other) in [(axis.a, axis.b), (axis.b, axis.a)] {
                substituents(end, other)?;
            }
        }
    }
    Ok(())
}

/// One stored definition: its molecule, its published class, and whether
/// the class was assigned explicitly.
#[derive(Debug, Clone)]
pub(crate) struct DefinitionParts {
    pub(crate) molecule: Molecule,
    pub(crate) class: MoleculeClass,
    pub(crate) explicit: bool,
}

/// The decoded parts of one topology.
#[derive(Debug, Clone)]
pub(crate) struct TopologyParts {
    pub(crate) definitions: Vec<DefinitionParts>,
    pub(crate) instances: Vec<MoleculeDefinitionId>,
    /// `None` keeps instance order.
    pub(crate) atom_order: Option<Vec<AtomIndex>>,
    pub(crate) chains: Vec<RawChain>,
    pub(crate) residues: RawResidues,
    pub(crate) sites: RawAtomSites,
    pub(crate) properties: TopologyProperties,
}

/// Rebuilds a topology from stored parts, with the same semantic IDs, dense
/// order, hierarchy, classes, and properties, and a fresh layout identity.
pub(crate) fn topology(parts: TopologyParts) -> Result<Topology, Violation> {
    let TopologyParts {
        definitions,
        instances,
        atom_order,
        chains,
        residues,
        sites,
        properties,
    } = parts;
    if instances.is_empty() {
        return Err(Violation::NoInstances);
    }
    let mut used = vec![false; definitions.len()];
    for (index, &definition) in instances.iter().enumerate() {
        let slot =
            used.get_mut(definition.index())
                .ok_or(Violation::InstanceDefinitionMissing {
                    instance: MoleculeInstanceId::from_index(index),
                    definition,
                })?;
        *slot = true;
    }
    if let Some(index) = used.iter().position(|used| !used) {
        return Err(Violation::DefinitionUnused {
            definition: MoleculeDefinitionId::from_index(index),
        });
    }
    let atom_counts = instances
        .iter()
        .map(|definition| definitions[definition.index()].molecule.atom_count())
        .collect::<Vec<_>>();
    let holds = |atom: AtomIndex| {
        atom_counts
            .get(atom.instance().index())
            .is_some_and(|&count| atom.atom().index() < count)
    };
    if let Some(order) = &atom_order {
        let expected = atom_counts.iter().sum::<usize>();
        if order.len() != expected {
            return Err(Violation::AtomOrderLength {
                expected,
                found: order.len(),
            });
        }
        let mut starts = Vec::with_capacity(atom_counts.len());
        let mut total = 0;
        for &count in &atom_counts {
            starts.push(total);
            total += count;
        }
        let mut seen = vec![false; total];
        for &atom in order {
            if !holds(atom) {
                return Err(Violation::AtomOrderAtomMissing { atom });
            }
            let slot = starts[atom.instance().index()] + atom.atom().index();
            if std::mem::replace(&mut seen[slot], true) {
                return Err(Violation::AtomOrderDuplicate { atom });
            }
        }
    }
    let hierarchy =
        HierarchyBuilder::from_raw_parts(chains, residues, sites).map_err(Violation::Hierarchy)?;
    if let Some((site, atom)) = hierarchy
        .storage()
        .site_atom_ids()
        .iter()
        .enumerate()
        .find(|(_, &atom)| !holds(atom))
    {
        return Err(Violation::SiteAtomMissing {
            site: AtomSiteId::from_index(site),
            atom: *atom,
        });
    }
    Ok(Topology::restored(
        definitions
            .into_iter()
            .map(|definition| {
                (
                    Arc::new(definition.molecule),
                    definition.class,
                    definition.explicit,
                )
            })
            .collect(),
        instances,
        atom_order,
        hierarchy,
        properties,
    ))
}
