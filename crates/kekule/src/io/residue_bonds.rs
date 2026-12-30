//! The rules by which readers give residues their bonds from component
//! templates, over any atom numbering: polymer links, the protonation state
//! of templated residues ([`protonation`]), what readers infer from the atoms
//! and bonds a source shows ([`inference`]), and the disulfides no record
//! states ([`disulfides`]). The mmCIF and PDB readers apply them, dictionary
//! entries take their protonation from them, and the mmCIF and PDB writers ask
//! them what a reader will rebuild, so no rule has a second copy.
use std::collections::BTreeSet;
use std::sync::Arc;

use crate::algorithms::{is_metal, is_metal_donor};
use crate::ccd::{
    Component, ComponentBond as TemplateBond, ComponentBondOrder as TemplateOrder,
    ComponentDictionary, ComponentLibrary, ComponentLinking, LoadedTemplates,
};
use crate::diagnostics::{Format, FormatError};
use crate::math::Point3;
use crate::molecule::{BondOrder, Element, Graph, ImplicitHydrogens, SlotLiveness};
use crate::topology::{AtomIndex, Molecule, Topology};

mod disulfides;
pub(in crate::io) mod inference;
mod protonation;

pub(in crate::io) use disulfides::{find_disulfides, DisulfideAtom};
use inference::template_bond;
pub(in crate::io) use protonation::{
    overfull_atoms, AtomEvidence, Protonation, ResidueEvidence, Stated,
};

/// The names of a water's atoms in the `HOH` template readers apply: `O`,
/// `H1`, `H2`.
pub(in crate::io) fn water_atom_name(molecule: Molecule<'_>, atom: AtomIndex) -> String {
    let topology = molecule.topology();
    let hydrogen = molecule
        .atoms()
        .iter()
        .filter(|&&candidate| {
            topology
                .atom(candidate)
                .is_some_and(|candidate| candidate.element.atomic_number() == 1)
        })
        .position(|&id| id == atom);
    match hydrogen {
        Some(index) => format!("H{}", index + 1),
        None => "O".to_owned(),
    }
}

/// The linkage between two residues adjacent in a polymer chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::io) enum PolymerLink {
    /// The peptide bond from `C` to the next residue's `N`.
    Peptide,
    /// The phosphodiester bond from `O3'` (or `O3*`) to the next residue's
    /// `P`.
    Nucleotide,
    /// A peptide bond, or else a phosphodiester bond, by atom names.
    Either,
}

impl PolymerLink {
    /// The linkage of two adjacent residues without a declared polymer type:
    /// their templates name it. A residue without a polymer template defers
    /// to its neighbour, and two such residues link by atom names; bonding
    /// distance decides either way.
    fn undeclared(left: ComponentLinking, right: ComponentLinking) -> Option<Self> {
        let polymer = |linking| {
            matches!(
                linking,
                ComponentLinking::Peptide | ComponentLinking::Nucleotide
            )
            .then_some(linking)
        };
        match (polymer(left), polymer(right)) {
            (Some(first), Some(second)) if first != second => None,
            (Some(ComponentLinking::Peptide), _) | (_, Some(ComponentLinking::Peptide)) => {
                Some(Self::Peptide)
            }
            (Some(_), _) | (_, Some(_)) => Some(Self::Nucleotide),
            (None, None) => Some(Self::Either),
        }
    }

    /// The linking atoms of the earlier and the later residue, which `left`
    /// and `right` look up by atom name.
    pub(in crate::io) fn atoms<T>(
        self,
        left: impl Fn(&str) -> Option<T>,
        right: impl Fn(&str) -> Option<T>,
    ) -> Option<(T, T)> {
        let peptide = || left("C").zip(right("N"));
        let nucleotide = || left("O3'").or_else(|| left("O3*")).zip(right("P"));
        match self {
            Self::Peptide => peptide(),
            Self::Nucleotide => nucleotide(),
            Self::Either => peptide().or_else(nucleotide),
        }
    }
}

/// What a reader makes of the standard link between two residues adjacent
/// along a chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::io) enum StandardLink<A> {
    /// The earlier and the later residue's linking atoms are bonded.
    Linked([A; 2]),
    /// A residue lacks the linking atom.
    Missing,
    /// A bond joins a linking atom to an atom of another residue than its
    /// partner, as in an isopeptide or an N-methylated backbone.
    Skipped,
    /// The linking atoms are beyond bonding distance: a chain break.
    TooFar,
}

/// The reader's rule for the standard `link` between two residues adjacent
/// along a chain, which readers and writers share, so that a writer leaves
/// out exactly the links a reader rebuilds. `left` and `right` find the
/// earlier and the later residue's atoms by name. `bonded_elsewhere` tells
/// whether a bond joins an atom to one of another residue than its partner,
/// coordination aside, and `within_distance` whether two atoms lie within
/// bonding distance.
pub(in crate::io) fn standard_link<A: Copy, E>(
    link: PolymerLink,
    left: impl Fn(&str) -> Option<A>,
    right: impl Fn(&str) -> Option<A>,
    mut bonded_elsewhere: impl FnMut(A, A) -> Result<bool, E>,
    within_distance: impl FnOnce(A, A) -> bool,
) -> Result<StandardLink<A>, E> {
    let Some((left, right)) = link.atoms(left, right) else {
        return Ok(StandardLink::Missing);
    };
    if bonded_elsewhere(left, right)? || bonded_elsewhere(right, left)? {
        return Ok(StandardLink::Skipped);
    }
    Ok(if within_distance(left, right) {
        StandardLink::Linked([left, right])
    } else {
        StandardLink::TooFar
    })
}

/// Whether a template bond gives a stated order: aromatic template bonds
/// accept either localized order, and coordination is dative.
pub(in crate::io) fn gives_order(bond: &TemplateBond, order: BondOrder) -> bool {
    match SourceBondOrder::of_template(bond) {
        SourceBondOrder::Localized(template) => template == order,
        SourceBondOrder::Aromatic => matches!(order, BondOrder::Single | BondOrder::Double),
    }
}

/// The bond a template gives its two atoms, or `None` for an aromatic or
/// delocalized bond, whose order localization chooses.
pub(in crate::io) const fn template_bond_order(bond: &TemplateBond) -> Option<BondOrder> {
    match SourceBondOrder::of_template(bond) {
        SourceBondOrder::Localized(order) => Some(order),
        SourceBondOrder::Aromatic => None,
    }
}

/// A bond order as a source states it, before aromatic localization.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::io) enum SourceBondOrder {
    Localized(BondOrder),
    Aromatic,
}

impl SourceBondOrder {
    pub(in crate::io) const fn staged_order(self) -> BondOrder {
        match self {
            Self::Localized(order) => order,
            Self::Aromatic => BondOrder::Single,
        }
    }

    /// Metal coordination within a component does not count toward the
    /// valence of the ligand atom, so it is a dative bond whatever its stated
    /// order.
    pub(in crate::io) const fn of_template(bond: &TemplateBond) -> Self {
        if bond.metal_coordination() {
            return Self::Localized(BondOrder::Dative);
        }
        match bond.order() {
            TemplateOrder::Double | TemplateOrder::Pi => Self::Localized(BondOrder::Double),
            TemplateOrder::Triple => Self::Localized(BondOrder::Triple),
            TemplateOrder::Quadruple => Self::Localized(BondOrder::Quadruple),
            TemplateOrder::Aromatic | TemplateOrder::Delocalized => Self::Aromatic,
            _ => Self::Localized(BondOrder::Single),
        }
    }
}

/// The protonation state readers give a residue of `template` and its
/// protonation `variants` (see [`protonation`]). `ends` says whether the
/// residue's sequence has residues before and after it: a linking atom
/// without links on such a side bonds across a gap, unless the residue
/// shows a true chain end there. A true end has more hydrogens on its
/// linking atom than a link leaves, as `H1` to `H3` of an N terminus or
/// `HO3'` of a 3' end, or a leaving heavy atom bonded to it, as `OXT`.
/// Writers call it too.
pub(in crate::io) fn reader_protonation<'c>(
    template: &'c Component,
    variants: impl IntoIterator<Item = &'c Component>,
    mut evidence: ResidueEvidence<'_>,
    ends: [bool; 2],
) -> Option<Protonation<'c>> {
    let sides = link_sides(template.linking());
    let present = evidence.heavy.keys().copied().collect::<BTreeSet<_>>();
    for (name, atom) in &mut evidence.heavy {
        let open = atom.links == 0
            && sides
                .iter()
                .zip(ends)
                .any(|(names, end)| end && names.contains(name));
        atom.gap = open
            && template
                .atom(name)
                .is_some_and(|(index, _)| !shows_end(template, index, atom, &present));
    }
    protonation::choose(std::iter::once(template).chain(variants), &evidence)
}

/// Whether the template's linking atom `index`, with `atom` its evidence,
/// shows a true chain end: more hydrogens than a link leaves, as `H1` to
/// `H3` of an N terminus or `HO3'` of a 3' end, or a leaving heavy atom
/// bonded to it, as `OXT`.
fn shows_end(
    template: &Component,
    index: usize,
    atom: &protonation::AtomEvidence,
    present: &BTreeSet<&str>,
) -> bool {
    atom.hydrogens > protonation::expected_hydrogens(template, index, 1)
        || protonation::bonds_leaving_atom(template, index, present)
}

/// Whether a residue shows a true chain end before and after it: an
/// unlinked linking atom on that side shows one (see [`reader_protonation`]).
/// At a break between residues that no sequence places, either side's end
/// ends both. Writers call it too.
pub(in crate::io) fn true_ends(template: &Component, evidence: &ResidueEvidence<'_>) -> [bool; 2] {
    let present = evidence.heavy.keys().copied().collect::<BTreeSet<_>>();
    link_sides(template.linking()).map(|names| {
        names.iter().any(|name| {
            evidence.heavy.get(name).is_some_and(|atom| {
                atom.links == 0
                    && template
                        .atom(name)
                        .is_some_and(|(index, _)| shows_end(template, index, atom, &present))
            })
        })
    })
}

/// What readers make of the protonation of a templated residue.
pub(in crate::io) enum ReaderState<'c> {
    /// No template or variant gives every bond order the source states:
    /// the orders stay, and charges follow from the stated ones and from
    /// valence.
    OrdersExcludeAll,
    /// The model's hydrogens fit no candidate, which readers reject.
    Unfit,
    /// The state readers give the residue. `disagrees` when a candidate
    /// the stated orders exclude fits the hydrogens exactly: the chosen
    /// one is then charged for the hydrogens it lacks.
    Chosen {
        state: Protonation<'c>,
        disagrees: bool,
    },
}

/// The state readers give a residue read with `template` and its
/// `variants`, whose source states the orders `stated` of template bonds,
/// by template atom names. Stated orders outrank hydrogens: only a
/// candidate that gives every stated order is chosen
/// ([`reader_protonation`]).
pub(in crate::io) fn reader_state<'c>(
    template: &'c Component,
    variants: &[&'c Component],
    stated: &[([&str; 2], BondOrder)],
    evidence: ResidueEvidence<'_>,
    ends: [bool; 2],
) -> ReaderState<'c> {
    let gives = |candidate: &Component| {
        stated.iter().all(|&([a, b], order)| {
            let (Some((a, _)), Some((b, _))) = (candidate.atom(a), candidate.atom(b)) else {
                return false;
            };
            template_bond(candidate, [a, b]).is_some_and(|bond| gives_order(bond, order))
        })
    };
    let (candidates, excluded): (Vec<&Component>, Vec<&Component>) = std::iter::once(template)
        .chain(variants.iter().copied())
        .partition(|candidate| gives(candidate));
    let Some((&first, rest)) = candidates.split_first() else {
        return ReaderState::OrdersExcludeAll;
    };
    let exact = |state: &Protonation<'_>| {
        !state.without_evidence
            && state
                .atoms
                .iter()
                .all(|atom| atom.from_hydrogens == 0 && atom.missing == 0)
    };
    let excluded_exact = excluded.split_first().is_some_and(|(&first, rest)| {
        reader_protonation(first, rest.iter().copied(), evidence.clone(), ends)
            .is_some_and(|state| exact(&state))
    });
    let Some(mut state) = reader_protonation(first, rest.iter().copied(), evidence, ends) else {
        return ReaderState::Unfit;
    };
    let disagrees = excluded_exact && !exact(&state);
    if disagrees {
        state.charge_lacking_hydrogens();
    }
    ReaderState::Chosen { state, disagrees }
}

/// The templates readers of a written `topology` consult for its residues,
/// given the caller's library and component dictionary.
pub(in crate::io) fn writer_templates(
    format: Format,
    topology: &Topology,
    components: Option<&Arc<ComponentLibrary>>,
    dictionary: Option<&Arc<ComponentDictionary>>,
) -> Result<LoadedTemplates, FormatError> {
    let ids = topology
        .residues()
        .flat_map(|residue| [Some(residue.name()), residue.label_comp_id()])
        .flatten();
    LoadedTemplates::load(components, dictionary, ids).map_err(|error| {
        FormatError::write(format, error.kind(), UNREADABLE_DICTIONARY).with_source(error)
    })
}

pub(in crate::io) const UNREADABLE_DICTIONARY: &str = "The component dictionary cannot be read.";

/// The atoms that link a polymer residue of `linking` to the residues
/// before and after it: a peptide's `N` and `C`, a nucleotide's `P` and
/// `O3'`.
pub(in crate::io) const fn link_sides(linking: ComponentLinking) -> [&'static [&'static str]; 2] {
    match linking {
        ComponentLinking::Peptide => [&["N"], &["C"]],
        ComponentLinking::Nucleotide => [&["P"], &["O3'", "O3*"]],
        _ => [&[], &[]],
    }
}

/// One hydrogen bonded to a heavy atom: whether it is deuterium, its
/// occupancy, alternate location, and position, if known.
pub(in crate::io) type HydrogenSite<'a> = (bool, Option<f64>, Option<&'a str>, Option<Point3>);

/// Whether a deuterium and a hydrogen are alternates of one exchangeable
/// site, as neutron structures model it: within 0.6 Å of each other, with
/// different alternate locations or occupancies that sum to at most one.
pub(in crate::io) fn share_hydrogen_site(
    deuterium: HydrogenSite<'_>,
    protium: HydrogenSite<'_>,
) -> bool {
    const TOLERANCE: f64 = 0.05;
    const SAME_SITE: f64 = 0.6;
    let (_, occupancy, location, point) = deuterium;
    let (_, other, other_location, other_point) = protium;
    let alternate = matches!((location, other_location), (Some(a), Some(b)) if a != b);
    let partial = occupancy.unwrap_or(1.0) + other.unwrap_or(1.0) <= 1.0 + TOLERANCE;
    let near = matches!((point, other_point), (Some(a), Some(b))
        if (a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2) <= SAME_SITE.powi(2));
    near && (alternate || partial)
}

/// The hydrogen sites among the hydrogens bonded to one heavy atom: a
/// deuterium and a hydrogen that share a site (see [`share_hydrogen_site`])
/// count once. Readers keep one of them; writers count what a reader keeps.
pub(in crate::io) fn hydrogen_sites<'a>(
    hydrogens: impl IntoIterator<Item = HydrogenSite<'a>>,
) -> usize {
    let (deuterium, protium): (Vec<_>, Vec<_>) = hydrogens
        .into_iter()
        .partition(|&(deuterium, ..)| deuterium);
    let mut paired = vec![false; protium.len()];
    let mut shared = 0;
    for &site in &deuterium {
        let partner = protium
            .iter()
            .enumerate()
            .position(|(index, &other)| !paired[index] && share_hydrogen_site(site, other));
        if let Some(index) = partner {
            paired[index] = true;
            shared += 1;
        }
    }
    deuterium.len() + protium.len() - shared
}

pub(in crate::io) fn is_hydrogen(element: Element) -> bool {
    element.atomic_number() == 1
}

/// Whether readers fix the hydrogens of an atom at none because its bonds to
/// metals are donor bonds ([`is_metal_donor`]), as they do in residues they read
/// without a template, whatever hydrogen count `graph` gives it. Writers call
/// it too.
pub(in crate::io) fn reads_as_metal_donor<L: SlotLiveness>(
    graph: &Graph<L>,
    atom_id: AtomIndex,
) -> bool {
    graph.atom(atom_id).is_some_and(|atom| {
        let mut read = atom.clone();
        read.hydrogens = ImplicitHydrogens::default();
        is_metal_donor(graph, atom_id, &read)
    })
}

/// Whether a neutral chalcogen with inferred hydrogens is the hydroxyl of a
/// strong acid, as a template's would be: its one non-metal heavy neighbour,
/// bonded by a single bond, is a carbon with a double bond to another
/// chalcogen, or a phosphorus, arsenic, sulfur, or selenium atom.
pub(in crate::io) fn is_acid_hydroxyl<L: SlotLiveness>(
    graph: &Graph<L>,
    atom_id: AtomIndex,
) -> bool {
    let Some(atom) = graph.atom(atom_id) else {
        return false;
    };
    if !matches!(atom.element.atomic_number(), 8 | 16 | 34 | 52)
        || atom.formal_charge != 0
        || atom.radical.is_some()
        || !atom.hydrogens.is_inferred()
    {
        return false;
    }
    let heavy = |id: AtomIndex| {
        graph
            .atom(id)
            .is_some_and(|atom| !is_hydrogen(atom.element) && !is_metal(atom.element))
    };
    let Some(bonds) = graph.incident_bonds(atom_id) else {
        return false;
    };
    let neighbours = bonds
        .filter(|(_, bond)| heavy(bond.other_atom(atom_id)))
        .collect::<Vec<_>>();
    let [(_, bond)] = neighbours[..] else {
        return false;
    };
    if bond.order != BondOrder::Single {
        return false;
    }
    let neighbour_id = bond.other_atom(atom_id);
    let Some(neighbour) = graph.atom(neighbour_id) else {
        return false;
    };
    match neighbour.element.atomic_number() {
        6 => graph.incident_bonds(neighbour_id).is_some_and(|mut bonds| {
            bonds.any(|(_, bond)| {
                let other = bond.other_atom(neighbour_id);
                other != atom_id
                    && bond.order == BondOrder::Double
                    && graph
                        .atom(other)
                        .is_some_and(|other| matches!(other.element.atomic_number(), 8 | 16 | 34))
            })
        }),
        15 | 33 | 16 | 34 => true,
        _ => false,
    }
}

/// The valence a bond to another residue gives an atom, which is the number
/// of hydrogens it replaces: one for a single bond, two for a double bond.
/// Zero-order and dative bonds replace none.
const fn link_valence(order: BondOrder) -> usize {
    match order {
        BondOrder::Zero | BondOrder::Dative => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}
