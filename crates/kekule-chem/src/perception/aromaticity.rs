//! Aromaticity perception over canonical localized bond orders.
//!
//! Aromatic membership is derived state; Kekule does not store an aromatic
//! bond order in represented graph chemistry.
pub(crate) mod kekulization;
use crate::diagnostics::ChemistryError;
use crate::perception::rings::perceive_rings;
use crate::perception::rings::RingPerceptionOptions;
use crate::perception::rings::RingPerceptionScope;
use crate::perception::Perceived;
use crate::perception::Perception;
use crate::perception::PerceptionStep;
use crate::perception::Ring;
use crate::perception::RingBasisState;
use crate::perception::RingPerception;
use crate::perception::RingSet;
use kekule_core::diagnostics::{LimitExceeded, Resource};
pub use kekulization::localize_aromatic_bonds;
#[doc(hidden)]
pub use kekulization::{search_matchings, MatchOrder, SearchStep};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::ControlFlow;

use kekule_core::molecule::valence_model::{
    explicit_valence, rdkit_charge_adjusted_default_valence, rdkit_default_valence,
    rdkit_inferred_hydrogen_count, rdkit_outer_electrons,
};
use kekule_core::molecule::Atom;
use kekule_core::molecule::AtomRadical;
use kekule_core::molecule::BondOrder;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::BondIndex;
use kekule_core::topology::Topology;

// RDKit's default model searches combinations of up to six candidate rings.
// Rings larger than 24 are evaluated individually, and components above 300
// rings are searched only as singles and pairs (RDKit 2026.03.3 Aromaticity.cpp).
const MAX_FUSED_AROMATIC_COMBINATION_RINGS: usize = 6;
const MAX_FUSED_AROMATIC_RING_SIZE: usize = 24;
const LARGE_FUSED_RING_SYSTEM_SEARCH_LIMIT: usize = 300;

/// The aromaticity model and independent bounds for ring perception and
/// aromaticity assignment.
///
/// [`Default`] gives the RDKit-like model and fixed bounds. The default
/// perception profile, which
/// [`Perception::of`](crate::perception::Perception::of) installs, uses
/// [`Self::for_molecule`], whose bounds grow with the molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AromaticityOptions {
    /// The aromaticity model.
    pub model: AromaticityModel,
    /// Used only when no ring set is installed. Aromaticity always needs a
    /// ring basis, so the [`scope`](RingPerceptionOptions::scope) is ignored.
    pub ring_options: RingPerceptionOptions,
    /// Bounds graph slots, ring entries, fusion comparisons, and subset search
    /// visits and workspace copies. Applies even to an installed ring set.
    pub max_total_work: usize,
}

impl Default for AromaticityOptions {
    fn default() -> Self {
        Self {
            model: AromaticityModel::default(),
            ring_options: RingPerceptionOptions::default(),
            max_total_work: Self::DEFAULT_MAX_TOTAL_WORK,
        }
    }
}

impl AromaticityOptions {
    /// The [`Default`] bound of [`Self::max_total_work`].
    pub const DEFAULT_MAX_TOTAL_WORK: usize = 5_000_000;

    /// The bounds the default perception profile uses for a graph with
    /// `atoms` atom and `bonds` bond storage slots.
    pub(crate) fn for_graph(atoms: usize, bonds: usize) -> Self {
        let size = atoms.saturating_add(bonds);
        let default = Self::default();
        Self {
            model: default.model,
            ring_options: RingPerceptionOptions::for_graph(atoms, bonds),
            max_total_work: default.max_total_work.max(size.saturating_mul(1_000)),
        }
    }

    /// The RDKit-like model and the bounds the default perception profile
    /// uses for `molecule`: the [`Default`] bounds, raised to grow linearly with its atom and bond
    /// storage slots, as [`RingPerceptionOptions::for_molecule`] does for
    /// rings. Explicitly supplied options are always absolute.
    pub fn for_molecule(molecule: &Topology) -> Self {
        Self::for_graph(molecule.atom_count(), molecule.bond_count())
    }
}

struct AromaticityWork {
    remaining: usize,
    limit: usize,
}

impl AromaticityWork {
    fn new(limit: usize) -> Self {
        Self {
            remaining: limit,
            limit,
        }
    }

    fn charge(&mut self, amount: usize) -> Result<(), ChemistryError> {
        self.remaining =
            self.remaining
                .checked_sub(amount)
                .ok_or(PerceptionStep::Aromaticity.limit(LimitExceeded::new(
                    Resource::Work,
                    self.limit,
                    (self.limit - self.remaining).saturating_add(amount),
                )))?;
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AromaticElectronDonorType {
    Vacant,
    One,
    Two,
    None,
}

/// Perceives aromatic atom and bond membership without changing localized bonds.
///
/// Perceives under [`AromaticityOptions::model`]. Reuses installed implicit
/// hydrogen counts and an installed ring basis; those limits do not
/// revalidate the basis. Missing rings are perceived with
/// [`AromaticityOptions::ring_options`]. Missing hydrogen
/// counts use the default valence calculation without installing valence
/// state. [`AromaticityOptions::max_total_work`] bounds the aromaticity
/// assignment itself,
/// including fused-ring search; pass [`AromaticityOptions::for_molecule`] for
/// the default profile's bounds, which grow with the molecule. The operation
/// is transactional: on failure, all previously installed perception and
/// represented chemistry are preserved.
///
/// # Errors
///
/// A [`ChemistryError`]:
/// - [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch) when `perception` was
///   computed for another topology layout;
/// - of step [`Rings`](PerceptionStep::Rings) when perceiving missing rings
///   fails;
/// - [`ChemistryErrorKind::IncompatibleRingBasis`](crate::diagnostics::ChemistryErrorKind::IncompatibleRingBasis) when the MDL model meets
///   an installed ring basis that is not SSSR-like;
/// - [`ChemistryErrorKind::Limit`](crate::diagnostics::ChemistryErrorKind::Limit) when the assignment exceeds
///   [`AromaticityOptions::max_total_work`].
pub fn perceive_aromaticity(
    mol: &Topology,
    perception: &mut Perception,
    options: &AromaticityOptions,
) -> Result<(), ChemistryError> {
    let options = *options;
    perception.check_fits(mol, PerceptionStep::Aromaticity)?;
    let previous = perception.clone();
    if let Err(error) = perceive_localized_aromaticity(mol, perception, options.model, options) {
        *perception = previous;
        return Err(error);
    }
    Ok(())
}

/// Perceives aromaticity as RDKit itself marks it: only the perimeter of an
/// aromatic ring subset, so the fusion bond of an azulene is not aromatic.
/// [`AromaticityModel::RdkitLike`] marks fused systems whole. For private
/// projections that follow an RDKit algorithm; rings must be installed.
pub(crate) fn perceive_aromatic_perimeters_in_place(
    mol: &Topology,
    perception: &mut Perception,
) -> Result<(), ChemistryError> {
    let options = AromaticityOptions::for_molecule(mol);
    let mut work = AromaticityWork::new(options.max_total_work);
    let ring_set = perception
        .rings()
        .and_then(RingPerception::ring_set)
        .expect("rings installed")
        .clone();
    assign_localized_aromaticity(
        mol,
        perception,
        &ring_set,
        AromaticityModel::RdkitLike,
        false,
        &mut work,
    )
}

pub(crate) fn perceive_aromaticity_in_place(
    mol: &Topology,
    perception: &mut Perception,
    model: AromaticityModel,
) -> Result<(), ChemistryError> {
    let options = AromaticityOptions::for_molecule(mol);
    perceive_localized_aromaticity(mol, perception, model, options)
}

fn perceive_localized_aromaticity(
    mol: &Topology,
    perception: &mut Perception,
    model: AromaticityModel,
    options: AromaticityOptions,
) -> Result<(), ChemistryError> {
    let mut work = AromaticityWork::new(options.max_total_work);
    work.charge(mol.atom_count())?;
    work.charge(mol.bond_count())?;
    if perception.rings().and_then(RingPerception::basis).is_none() {
        let ring_options = RingPerceptionOptions {
            scope: RingPerceptionScope::Basis,
            ..options.ring_options
        };
        perceive_rings(mol, perception, &ring_options)?;
    }
    if model.is_mdl()
        && !perception
            .rings()
            .and_then(RingPerception::basis)
            .is_some_and(RingBasisState::is_sssr_like)
    {
        return Err(crate::perception::error::incompatible_ring_basis());
    }
    // Charge the complete stored ring family before cloning it, including
    // expert-installed families that bypass ring enumeration limits.
    for ring in perception
        .rings()
        .and_then(RingPerception::ring_set)
        .expect("rings installed")
        .rings()
    {
        work.charge(1)?;
        work.charge(ring.atoms.len())?;
        work.charge(ring.bonds.len())?;
    }
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assign_localized_aromaticity(
        mol,
        perception,
        &ring_set,
        model,
        !model.is_mdl(),
        &mut work,
    )
}

fn assign_localized_aromaticity(
    topology: &Topology,
    perception: &mut Perception,
    ring_set: &RingSet,
    model: AromaticityModel,
    whole: bool,
    work: &mut AromaticityWork,
) -> Result<(), ChemistryError> {
    // Donors read valence and rings, which beginning aromaticity keeps.
    let mol = Perceived::unchecked(topology, perception);
    let mut donors = vec![AromaticElectronDonorType::None; mol.atom_count()];
    let mut atom_candidates = vec![false; mol.atom_count()];
    for (atom_id, atom) in mol.atoms() {
        let donor = rdkit_localized_atom_donor_type(mol, atom_id, atom);
        donors[atom_id.index()] = donor;
        atom_candidates[atom_id.index()] =
            atom_is_rdkit_aromatic_candidate_for_donor(mol, atom_id, atom, donor)
                && (!model.is_mdl()
                    || (matches!(atom.element().atomic_number(), 6 | 7)
                        && donor == AromaticElectronDonorType::One
                        && atom_noncyclic_pi_neighbor(mol, atom_id).is_none()
                        && !mol
                            .incident_bonds(atom_id)
                            .expect("valid atom")
                            .any(|(_, b)| {
                                matches!(b.order(), BondOrder::Triple | BondOrder::Quadruple)
                            })));
    }

    perception.begin_aromaticity();
    let candidates = ring_set
        .rings()
        .iter()
        .enumerate()
        .filter_map(|(index, ring)| {
            ring.atoms
                .iter()
                .all(|atom| atom_candidates[atom.index()])
                .then_some(index)
        })
        .collect::<Vec<_>>();
    let neighbors = rdkit_fused_ring_neighbors(ring_set.rings(), &candidates, work)?;
    let components = rdkit_fused_ring_components(&neighbors, &candidates);
    for component in components {
        apply_rdkit_huckel_to_fused_component(
            (topology, &mut *perception),
            ring_set.rings(),
            &neighbors,
            &component,
            &donors,
            (model, whole),
            work,
        )?;
    }
    Ok(())
}

fn rdkit_localized_atom_donor_type(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
) -> AromaticElectronDonorType {
    let Some(mut electrons) = count_rdkit_like_atom_pi_electrons(mol, atom_id, atom) else {
        return AromaticElectronDonorType::None;
    };
    let noncyclic_pi_neighbor = atom_noncyclic_pi_neighbor(mol, atom_id);
    let has_cyclic_pi_bond = atom_has_cyclic_pi_bond(mol, atom_id);
    let has_multiple_bond = mol.incident_bonds(atom_id).is_some_and(|mut bonds| {
        bonds.any(|(_, bond)| {
            matches!(
                bond.order(),
                BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple
            )
        })
    });

    if electrons == 0 {
        if noncyclic_pi_neighbor.is_some() {
            AromaticElectronDonorType::Vacant
        } else if has_cyclic_pi_bond {
            AromaticElectronDonorType::One
        } else {
            AromaticElectronDonorType::None
        }
    } else if electrons == 1 {
        if let Some(neighbor) = noncyclic_pi_neighbor {
            if atom_is_more_electronegative_than(&mol, neighbor, atom) {
                AromaticElectronDonorType::Vacant
            } else {
                AromaticElectronDonorType::One
            }
        } else if has_multiple_bond {
            AromaticElectronDonorType::One
        } else if atom.formal_charge() == 1 {
            AromaticElectronDonorType::Vacant
        } else {
            AromaticElectronDonorType::None
        }
    } else {
        if noncyclic_pi_neighbor
            .is_some_and(|neighbor| atom_is_more_electronegative_than(&mol, neighbor, atom))
        {
            electrons -= 1;
        }
        if electrons % 2 == 1 {
            AromaticElectronDonorType::One
        } else {
            AromaticElectronDonorType::Two
        }
    }
}

fn atom_noncyclic_pi_neighbor(mol: Perceived<'_>, atom_id: AtomIndex) -> Option<AtomIndex> {
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("ring membership is computed before aromatic donor assignment");
    mol.incident_bonds(atom_id)?.find_map(|(bond_id, bond)| {
        (!membership.bond_in_ring(bond_id)
            && matches!(
                bond.order(),
                BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple
            ))
        .then_some(bond.other_atom(atom_id).expect("the bond joins the atom"))
    })
}

fn atom_has_cyclic_pi_bond(mol: Perceived<'_>, atom_id: AtomIndex) -> bool {
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("ring membership is computed before aromatic donor assignment");
    mol.incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .any(|(bond_id, bond)| {
            membership.bond_in_ring(bond_id)
                && matches!(
                    bond.order(),
                    BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple
                )
        })
}

fn rdkit_fused_ring_neighbors(
    rings: &[Ring],
    candidates: &[usize],
    work: &mut AromaticityWork,
) -> Result<Vec<Vec<usize>>, ChemistryError> {
    // Only rings sharing a bond can fuse. Avoid comparing every pair in a
    // molecule containing many independent ring systems.
    let mut rings_by_bond = BTreeMap::<BondIndex, Vec<usize>>::new();
    for &index in candidates {
        let ring = &rings[index];
        if ring.bonds.len() <= MAX_FUSED_AROMATIC_RING_SIZE {
            for &bond in &ring.bonds {
                work.charge(1)?;
                rings_by_bond.entry(bond).or_default().push(index);
            }
        }
    }
    let mut neighbors = vec![Vec::new(); rings.len()];
    for &left in candidates {
        if rings[left].bonds.len() > MAX_FUSED_AROMATIC_RING_SIZE {
            continue;
        }
        let mut shared = BTreeMap::<usize, usize>::new();
        for bond in &rings[left].bonds {
            for &right in &rings_by_bond[bond] {
                work.charge(1)?;
                if right > left {
                    *shared.entry(right).or_default() += 1;
                }
            }
        }
        for (right, count) in shared {
            if count == 1 {
                neighbors[left].push(right);
                neighbors[right].push(left);
            }
        }
    }
    Ok(neighbors)
}

fn rdkit_fused_ring_components(neighbors: &[Vec<usize>], candidates: &[usize]) -> Vec<Vec<usize>> {
    let mut visited = vec![false; neighbors.len()];
    let mut components = Vec::new();
    for &root in candidates {
        if visited[root] {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![root];
        visited[root] = true;
        while let Some(ring) = stack.pop() {
            component.push(ring);
            for &neighbor in &neighbors[ring] {
                if !visited[neighbor] {
                    visited[neighbor] = true;
                    stack.push(neighbor);
                }
            }
        }
        components.push(component);
    }
    components
}

fn apply_rdkit_huckel_to_fused_component(
    (mol, perception): (&Topology, &mut Perception),
    rings: &[Ring],
    neighbors: &[Vec<usize>],
    component: &[usize],
    donors: &[AromaticElectronDonorType],
    (model, whole): (AromaticityModel, bool),
    work: &mut AromaticityWork,
) -> Result<(), ChemistryError> {
    let min_ring_size = if model.is_mdl() { 6 } else { 0 };
    let component_bonds = component
        .iter()
        .flat_map(|index| rings[*index].bonds.iter().copied())
        .collect::<BTreeSet<_>>();
    let mut done_bonds = BTreeSet::new();
    let max_subset_size = component.len().min(MAX_FUSED_AROMATIC_COMBINATION_RINGS);
    for subset_size in 1..=max_subset_size {
        if subset_size > 2 && component.len() > LARGE_FUSED_RING_SYSTEM_SEARCH_LIMIT {
            break;
        }
        let result = visit_connected_ring_subsets(
            neighbors,
            component,
            subset_size,
            work,
            &mut |subset, work| {
                let mut atom_counts = BTreeMap::<AtomIndex, usize>::new();
                for ring_index in subset {
                    work.charge(rings[*ring_index].atoms.len())?;
                    work.charge(rings[*ring_index].bonds.len())?;
                    for atom in &rings[*ring_index].atoms {
                        *atom_counts.entry(*atom).or_default() += 1;
                    }
                }
                let subset_donors = atom_counts
                    .into_iter()
                    .filter_map(|(atom, count)| (count <= 2).then_some(donors[atom.index()]))
                    .collect::<Vec<_>>();
                if subset_donors.len() < min_ring_size
                    || huckel_electron_count_for_donors(&subset_donors).is_none()
                {
                    return Ok(ControlFlow::Continue(()));
                }
                mark_aromatic_subset(mol, perception, rings, subset, whole, &mut done_bonds);
                if done_bonds.len() >= component_bonds.len() {
                    return Ok(ControlFlow::Break(()));
                }
                Ok(ControlFlow::Continue(()))
            },
        )?;
        if result.is_break() {
            return Ok(());
        }
    }
    Ok(())
}

// Marks an aromatic ring subset. RDKit marks its perimeter, the bonds in one
// of its rings; `whole` marks every bond of its rings, so fusion bonds of rings
// aromatic only together are aromatic too. Endpoints of marked single and
// double bonds become aromatic.
fn mark_aromatic_subset(
    mol: &Topology,
    perception: &mut Perception,
    rings: &[Ring],
    indexes: &[usize],
    whole: bool,
    done_bonds: &mut BTreeSet<BondIndex>,
) {
    let mut bond_counts = BTreeMap::<BondIndex, usize>::new();
    for index in indexes {
        for bond in &rings[*index].bonds {
            *bond_counts.entry(*bond).or_default() += 1;
        }
    }
    for (bond_id, count) in bond_counts {
        if (!whole && count != 1) || !done_bonds.insert(bond_id) {
            continue;
        }
        let Some(bond) = mol.bond(bond_id) else {
            continue;
        };
        let order = bond.order();
        let (left, right) = bond.endpoints();
        perception.set_bond_aromatic(bond_id, true);
        if matches!(order, BondOrder::Single | BondOrder::Double) {
            perception.set_atom_aromatic(left, true);
            perception.set_atom_aromatic(right, true);
        }
    }
}

// Enumerate connected subsets directly, without materializing all combinations.
// Each subset belongs to its smallest ring index. At each depth, excluded rings
// record earlier sibling choices, so a subset is visited through only one path.
// The callback can stop as soon as all component bonds have been marked.
fn visit_connected_ring_subsets(
    neighbors: &[Vec<usize>],
    indexes: &[usize],
    subset_size: usize,
    work: &mut AromaticityWork,
    visit: &mut impl FnMut(&[usize], &mut AromaticityWork) -> Result<ControlFlow<()>, ChemistryError>,
) -> Result<ControlFlow<()>, ChemistryError> {
    let mut excluded = BTreeSet::new();
    let mut current = Vec::with_capacity(subset_size);
    for &root in indexes {
        current.push(root);
        work.charge(neighbors[root].len())?;
        let frontier = neighbors[root]
            .iter()
            .copied()
            .filter(|&ring| ring > root)
            .collect();
        if extend_connected_ring_subset(
            neighbors,
            subset_size,
            frontier,
            &mut current,
            &mut excluded,
            work,
            visit,
        )?
        .is_break()
        {
            return Ok(ControlFlow::Break(()));
        }
        current.pop();
    }
    Ok(ControlFlow::Continue(()))
}

fn extend_connected_ring_subset(
    neighbors: &[Vec<usize>],
    subset_size: usize,
    mut frontier: Vec<usize>,
    current: &mut Vec<usize>,
    excluded: &mut BTreeSet<usize>,
    work: &mut AromaticityWork,
    visit: &mut impl FnMut(&[usize], &mut AromaticityWork) -> Result<ControlFlow<()>, ChemistryError>,
) -> Result<ControlFlow<()>, ChemistryError> {
    work.charge(1)?;
    if current.len() == subset_size {
        return visit(current, work);
    }
    let mut blocked = Vec::new();
    while let Some(ring) = frontier.pop() {
        excluded.insert(ring);
        blocked.push(ring);
        current.push(ring);
        work.charge(frontier.len())?;
        let mut next_frontier = frontier.clone();
        for &neighbor in &neighbors[ring] {
            work.charge(1)?;
            work.charge(next_frontier.len())?;
            if neighbor > current[0]
                && !excluded.contains(&neighbor)
                && !next_frontier.contains(&neighbor)
            {
                next_frontier.push(neighbor);
            }
        }
        if extend_connected_ring_subset(
            neighbors,
            subset_size,
            next_frontier,
            current,
            excluded,
            work,
            visit,
        )?
        .is_break()
        {
            return Ok(ControlFlow::Break(()));
        }
        current.pop();
    }
    for ring in blocked {
        excluded.remove(&ring);
    }
    Ok(ControlFlow::Continue(()))
}

fn atom_is_rdkit_aromatic_candidate_for_donor(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
    donor: AromaticElectronDonorType,
) -> bool {
    if matches!(donor, AromaticElectronDonorType::None) {
        return false;
    }
    let atomic_number = atom.element().atomic_number();
    if atomic_number > 18 && !matches!(atomic_number, 34 | 52) {
        return false;
    }
    if atom_aromatic_candidate_degree(mol, atom_id, atom) > 3 {
        return false;
    }
    let Some(default_valence) = rdkit_default_valence(atom) else {
        return false;
    };
    let Some(charge_adjusted_default_valence) = rdkit_charge_adjusted_default_valence(atom) else {
        return false;
    };
    if default_valence > 0
        && atom_rdkit_aromatic_total_valence(mol, atom_id, atom)
            > usize::from(charge_adjusted_default_valence)
    {
        return false;
    }
    if atom_explicit_unsaturation(&mol, atom_id, atom) > 1
        && atom_explicit_pi_bond_count(&mol, atom_id) > 1
    {
        return false;
    }
    atom_passes_rdkit_aromatic_radical_eligibility(atom)
}

fn atom_passes_rdkit_aromatic_radical_eligibility(atom: &Atom) -> bool {
    let radical_electrons = atom.radical().map_or(0, AtomRadical::electron_count);
    radical_electrons == 0 || atom.element().symbol() == "C" && atom.formal_charge() == 0
}

fn atom_aromatic_candidate_degree(mol: Perceived<'_>, atom_id: AtomIndex, atom: &Atom) -> usize {
    let bonded_degree = mol
        .incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .filter(|(_, bond)| !matches!(bond.order(), BondOrder::Zero | BondOrder::Dative))
        .count();
    bonded_degree.saturating_add(aromaticity_implicit_hydrogen_count(mol, atom_id, atom))
}

fn aromaticity_implicit_hydrogen_count(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
) -> usize {
    mol.implicit_hydrogens(atom_id)
        .unwrap_or_else(|| usize::from(rdkit_inferred_hydrogen_count(&mol, atom_id, atom)))
}

fn atom_rdkit_aromatic_total_valence(mol: Perceived<'_>, atom_id: AtomIndex, atom: &Atom) -> usize {
    explicit_valence(&mol, atom_id)
        .saturating_add(aromaticity_implicit_hydrogen_count(mol, atom_id, atom))
}

pub(crate) fn count_rdkit_like_atom_pi_electrons(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
) -> Option<u8> {
    let default_valence = rdkit_default_valence(atom)?;
    let degree = atom_aromatic_candidate_degree(mol, atom_id, atom);
    if default_valence <= 1 || degree > 3 {
        return None;
    }

    let lone_pair_electrons = (i16::from(rdkit_outer_electrons(atom))
        - i16::from(default_valence)
        - i16::from(atom.formal_charge()))
    .max(0);
    let radical_electrons = i16::from(atom.radical().map_or(0, AtomRadical::electron_count));
    let mut electrons = i16::from(default_valence)
        - i16::try_from(degree).expect("candidate degree is at most three")
        + lone_pair_electrons
        - radical_electrons;
    if electrons < 0 {
        return None;
    }
    if electrons > 1 && atom_explicit_unsaturation(&mol, atom_id, atom) > 1 {
        electrons = 1;
    }
    u8::try_from(electrons).ok()
}

fn aromatic_donor_electron_count(donor: AromaticElectronDonorType) -> usize {
    match donor {
        AromaticElectronDonorType::Vacant | AromaticElectronDonorType::None => 0,
        AromaticElectronDonorType::One => 1,
        AromaticElectronDonorType::Two => 2,
    }
}

fn huckel_electron_count_for_donors(donors: &[AromaticElectronDonorType]) -> Option<usize> {
    let electrons = donors
        .iter()
        .copied()
        .map(aromatic_donor_electron_count)
        .sum();
    (electrons == 2 || (electrons >= 6 && (electrons - 2) % 4 == 0)).then_some(electrons)
}

fn atom_explicit_pi_bond_count(mol: &Topology, atom_id: AtomIndex) -> usize {
    mol.incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .filter(|(_, bond)| matches!(bond.order(), BondOrder::Double | BondOrder::Triple))
        .count()
}

fn atom_explicit_unsaturation(mol: &Topology, atom_id: AtomIndex, atom: &Atom) -> usize {
    // RDKit uses explicit valence minus the unadjusted graph degree here.
    // Declared H contributes to valence; zero/dative bonds contribute to degree.
    // Negative values behave like zero for both comparisons that use this.
    let degree = mol.incident_bonds(atom_id).map_or(0, Iterator::count);
    explicit_valence(mol, atom_id)
        .saturating_add(usize::from(atom.hydrogens().represented_count()))
        .saturating_sub(degree)
}

fn atom_is_more_electronegative_than(mol: &Topology, left: AtomIndex, right: &Atom) -> bool {
    mol.atom(left).is_some_and(|left| {
        let left_electrons = rdkit_outer_electrons(left);
        let right_electrons = rdkit_outer_electrons(right);
        left_electrons > right_electrons
            || left_electrons == right_electrons
                && left.element().atomic_number() < right.element().atomic_number()
    })
}

/// The aromaticity model of
/// [`PerceptionOptions::aromaticity`](crate::perception::PerceptionOptions::aromaticity).
///
/// Both models count electrons as RDKit 2026.03.3 does, over single rings and
/// connected fused subsets of up to six rings (components above 300 rings
/// only up to pairs).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum AromaticityModel {
    /// RDKit's default aromaticity model, with fused systems aromatic whole:
    /// a ring subset that passes Hückel's rule makes every bond of its rings
    /// aromatic, fusion bonds included, with the endpoints of its single and
    /// double bonds. RDKit marks only the subset's perimeter, so a fusion bond
    /// whose rings are aromatic only together, such as azulene's, is aromatic
    /// here and not in RDKit. Aromatic atoms agree, except an atom in three or
    /// more rings of such a subset, which RDKit can leave out.
    #[default]
    RdkitLike,
    /// MDL model exactly as RDKit implements it (the OpenFF OEAroModel_MDL
    /// profile), perimeters only, so that force-field typing matches the
    /// reference toolkit.
    Mdl,
}

impl AromaticityModel {
    /// Whether the model applies the MDL candidate and electron-count rules.
    pub(crate) const fn is_mdl(self) -> bool {
        match self {
            Self::RdkitLike => false,
            Self::Mdl => true,
        }
    }
}

/// Installed aromatic atoms and bonds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AromaticityPerception {
    pub(crate) atoms: BTreeSet<AtomIndex>,
    pub(crate) bonds: BTreeSet<BondIndex>,
}

impl AromaticityPerception {
    /// Whether one atom is aromatic.
    pub fn atom_is_aromatic(&self, atom: AtomIndex) -> bool {
        self.atoms.contains(&atom)
    }

    /// Whether one bond is aromatic.
    pub fn bond_is_aromatic(&self, bond: BondIndex) -> bool {
        self.bonds.contains(&bond)
    }

    /// Iterates every installed aromatic atom.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomIndex> + DoubleEndedIterator + '_ {
        self.atoms.iter().copied()
    }

    /// Iterates every installed aromatic bond.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bonds.iter().copied()
    }
}

#[cfg(test)]
mod tests;
