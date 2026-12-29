use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use crate::algorithms::{compute_ring_membership, ordered_atom_pair};
use crate::diagnostics::{Capitalized, FormatError, LimitExceeded, Resource};

/// Maximum carrier combinations isomeric SMILES directional encoding tries.
pub(crate) const MAX_DIRECTIONAL_COMBINATIONS: usize = 4_096;
/// Maximum graph visits of isomeric SMILES directional encoding.
pub(crate) const MAX_DIRECTIONAL_VISITS: usize = 50_000_000;
use crate::io::write_policy::SMILES_WRITE;
use crate::molecule::*;
use crate::topology::{Molecule, Topology};

use super::emit::Emission;
use super::parse::SmilesDirectionToken;

/// `molecule` as a connected topology of its own for the writers: the
/// topology itself when it is that one molecule, otherwise a copy carrying
/// the installed valence and aromaticity perception the writers read, with
/// the topology's group of each of the copy's stereo groups.
pub(super) fn molecule_for_writing(
    molecule: Molecule<'_>,
) -> (Cow<'_, Topology>, BTreeMap<StereoGroupId, StereoGroupId>) {
    let topology = molecule.topology();
    if topology.is_connected() {
        let groups = topology.stereo_groups().map(|(id, _)| (id, id)).collect();
        return (Cow::Borrowed(topology), groups);
    }
    let (mut copy, map) = molecule.to_topology();
    let copied = copy
        .stereo_elements()
        .map(|(_, element)| (element.kind.focus(), element.group))
        .collect::<BTreeMap<_, _>>();
    let groups = molecule
        .stereo_ids()
        .iter()
        .filter_map(|&id| {
            let element = topology.stereo_element(id)?;
            let focus = match element.kind.focus() {
                StereoFocus::Atom(atom) => StereoFocus::Atom(map.atom(atom)?),
                StereoFocus::Bond(bond) => StereoFocus::Bond(map.bond(bond)?),
            };
            Some(((*copied.get(&focus)?)?, element.group?))
        })
        .collect();
    let perception = topology.perception();
    if let Some(valence) = perception.valence() {
        let inferred = valence
            .inferred_hydrogens()
            .filter_map(|(atom, count)| Some((map.atom(atom)?, count)))
            .collect();
        copy.install_valence(valence.model(), valence.validation(), inferred);
    }
    if let Some(aromaticity) = perception.aromaticity() {
        copy.begin_aromaticity(aromaticity.model());
        for atom in aromaticity.atoms().filter_map(|atom| map.atom(atom)) {
            copy.set_atom_aromatic(atom, true);
        }
        for bond in aromaticity.bonds().filter_map(|bond| map.bond(bond)) {
            copy.set_bond_aromatic(bond, true);
        }
    }
    (Cow::Owned(copy), groups)
}

pub(super) fn write_source_order_emission(
    mol: &Topology,
    mode: StereoWriteMode,
    style: CanonicalAtomStyle,
) -> Result<Emission, FormatError> {
    let mol = match mode {
        StereoWriteMode::Encode => without_unknown_stereo(mol),
        StereoWriteMode::Reject => Cow::Borrowed(mol),
    };
    let mol = mol.as_ref();
    validate_smiles_writeable(mol, mode)?;
    let rings = compute_ring_membership(mol.graph());
    let order_neighbors = |neighbors: &mut [(BondIndex, SmilesBondOrder, AtomIndex)]| {
        neighbors.sort_by_key(|(bond, order, atom)| {
            let order = match order {
                SmilesBondOrder::Single => 1,
                SmilesBondOrder::Double => 2,
                SmilesBondOrder::Triple => 3,
                SmilesBondOrder::Quadruple => 4,
                SmilesBondOrder::Aromatic => 5,
            };
            (
                rings.bond_in_ring(*bond),
                if rings.bond_in_ring(*bond) {
                    5 - order
                } else {
                    0
                },
                *atom,
            )
        });
    };
    let root = mol.atom_ids().next().expect("a molecule is nonempty");
    let plan = plan_smiles_component(mol, root, style, order_neighbors)?;
    let stereo = (mode == StereoWriteMode::Encode)
        .then(|| SmilesStereoWriteContext::new(mol, AtomIndex::index))
        .transpose()?;
    let mut parts = Vec::new();
    for start in &plan.roots {
        parts.push(write_smiles_component(
            mol,
            *start,
            &plan,
            stereo.as_ref(),
            style,
            false,
            |_, children| {
                order_neighbors(children);
                children.len().checked_sub(1)
            },
        )?);
    }
    Ok(Emission::join(parts))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum CanonicalAtomStyle {
    Aromatic,
    StoredKekule,
}

#[derive(Debug, Clone)]
pub(super) struct SmilesWritePlan {
    pub(super) roots: Vec<AtomIndex>,
    pub(super) tree_bonds: BTreeSet<BondIndex>,
    pub(super) closures: BTreeMap<AtomIndex, Vec<SmilesRingClosure>>,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct SmilesRingClosure {
    pub(super) bond: BondIndex,
    pub(super) order: SmilesBondOrder,
    pub(super) other: AtomIndex,
}

/// A format-local bond representation used while emitting SMILES.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SmilesBondOrder {
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum StereoWriteMode {
    Reject,
    Encode,
}

/// SMILES has no notation for an explicitly unknown configuration, so, like
/// RDKit, the isomeric and canonical writers leave those centers, bonds and
/// axes unmarked; they read back as unspecified.
pub(super) fn without_unknown_stereo(mol: &Topology) -> Cow<'_, Topology> {
    let unknown = mol
        .stereo_elements()
        .filter(|(_, element)| !element.is_specified())
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    if unknown.is_empty() {
        return Cow::Borrowed(mol);
    }
    let mut unmarked = mol.edit();
    for id in unknown {
        unmarked
            .remove_stereo_element(id)
            .expect("collected live stereo element");
    }
    Cow::Owned(unmarked.snapshot_keeping_ids())
}

pub(super) fn validate_smiles_writeable(
    mol: &Topology,
    stereo: StereoWriteMode,
) -> Result<(), FormatError> {
    match stereo {
        StereoWriteMode::Reject if mol.stereo_elements().next().is_some() => {
            return Err(
                SMILES_WRITE.unsupported("Non-isomeric SMILES cannot state stereochemistry.")
            );
        }
        StereoWriteMode::Encode => validate_isomeric_smiles_stereo(mol)?,
        StereoWriteMode::Reject => {}
    }
    for (atom_id, atom) in mol.atoms() {
        if atom.radical.is_some_and(AtomRadical::has_explicit_spin) {
            return Err(SMILES_WRITE.unsupported(format!(
                "SMILES cannot state the spin multiplicity of {atom_id}."
            )));
        }
    }
    for (_, bond) in mol.bonds() {
        match bond.order {
            BondOrder::Single | BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple => {}
            BondOrder::Zero | BondOrder::Dative => {
                return Err(
                    SMILES_WRITE.unsupported("SMILES cannot state zero-order or dative bonds.")
                );
            }
        }
    }
    Ok(())
}

fn validate_isomeric_smiles_stereo(mol: &Topology) -> Result<(), FormatError> {
    super::emit::validate_groups(mol)?;
    for (_, element) in mol.stereo_elements() {
        if !element.is_specified() {
            return Err(SMILES_WRITE.unsupported("SMILES cannot state explicitly unknown stereo."));
        }
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                if stereo.carriers.len() != 4 {
                    return Err(SMILES_WRITE.unsupported(format!(
                        "The tetrahedral stereo of {} has {} carriers, not four.",
                        stereo.center,
                        stereo.carriers.len()
                    )));
                }
                let hydrogen_count = stereo
                    .carriers
                    .iter()
                    .filter(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                    .count();
                if hydrogen_count > 1 {
                    return Err(SMILES_WRITE.unsupported(format!(
                        "The tetrahedral stereo of {} has more than one implicit hydrogen.",
                        stereo.center
                    )));
                }
                let implicit = mol.implicit_hydrogens(stereo.center).ok_or_else(|| {
                    SMILES_WRITE.missing_perception(format!(
                        "{} has no hydrogen perception. Perceive the molecule first.",
                        Capitalized(stereo.center)
                    ))
                })?;
                if implicit != hydrogen_count {
                    return Err(SMILES_WRITE.unsupported(
                        format!(
                            "The tetrahedral stereo of {} names {hydrogen_count} implicit hydrogens, but the atom has {implicit}.",
                            stereo.center
                        ),
                    ));
                }
            }
            StereoElementKind::DoubleBond(stereo) => {
                validate_isomeric_double_bond_endpoint(
                    mol,
                    stereo.left,
                    stereo.right,
                    stereo.bond,
                    stereo.left_carrier,
                )?;
                validate_isomeric_double_bond_endpoint(
                    mol,
                    stereo.right,
                    stereo.left,
                    stereo.bond,
                    stereo.right_carrier,
                )?;
            }
            StereoElementKind::Allene(stereo) => {
                for carrier in [stereo.left_carrier, stereo.right_carrier] {
                    if carrier == StereoCarrier::ImplicitLonePair {
                        return Err(SMILES_WRITE.unsupported(format!(
                            "SMILES cannot state the allene stereo at {}. A carrier is a lone pair.",
                            stereo.center
                        )));
                    }
                }
            }
            StereoElementKind::Axis(_) => {
                return Err(SMILES_WRITE.unsupported("SMILES cannot state axial stereochemistry."));
            }
        }
    }
    Ok(())
}

fn validate_isomeric_double_bond_endpoint(
    mol: &Topology,
    endpoint: AtomIndex,
    other_endpoint: AtomIndex,
    focus_bond: BondIndex,
    carrier: StereoCarrier,
) -> Result<(), FormatError> {
    match carrier {
        StereoCarrier::Atom(atom) => {
            let bond = mol
                .bond_between(endpoint, atom)
                .expect("publication validates stereo carrier adjacency");
            let order = mol.bond(bond).expect("the writer visits live bonds").order;
            if order != BondOrder::Single || atom == other_endpoint {
                return Err(SMILES_WRITE.unsupported(format!(
                    "The double-bond stereo of {focus_bond} has an invalid carrier, {atom}."
                )));
            }
        }
        StereoCarrier::ImplicitHydrogen => {
            let hydrogens = mol.implicit_hydrogens(endpoint);
            if hydrogens.is_none_or(|count| count == 0) {
                return Err(SMILES_WRITE.unsupported(
                    format!(
                        "The double-bond stereo of {focus_bond} names an implicit hydrogen that {endpoint} does not have."
                    ),
                ));
            }
            if implicit_double_bond_printable_carrier_bond(
                mol,
                endpoint,
                other_endpoint,
                focus_bond,
            )?
            .is_none()
            {
                return Err(SMILES_WRITE.unsupported(
                    format!(
                        "SMILES cannot state the double-bond stereo of {focus_bond}. {} has no explicit single-bond substituent.",
                        Capitalized(endpoint)
                    ),
                ));
            }
        }
        StereoCarrier::ImplicitLonePair => {
            return Err(SMILES_WRITE.unsupported(
                format!(
                    "SMILES cannot state the double-bond stereo of {focus_bond}. Its carrier on {endpoint} is a lone pair."
                ),
            ));
        }
    }
    Ok(())
}

pub(super) fn plan_smiles_component(
    mol: &Topology,
    root: AtomIndex,
    atom_style: CanonicalAtomStyle,
    order_neighbors: impl Fn(&mut [(BondIndex, SmilesBondOrder, AtomIndex)]),
) -> Result<SmilesWritePlan, FormatError> {
    // Record back edges in DFS discovery order. In particular, closures
    // sharing their opening atom must follow when their far endpoints are
    // encountered, not the ranks of those endpoints.
    enum Action {
        Enter(AtomIndex, Option<BondIndex>),
        Edge(AtomIndex, BondIndex, SmilesBondOrder, AtomIndex),
        Exit(AtomIndex),
    }
    let mut visited = BTreeSet::new();
    let mut active = BTreeSet::new();
    let mut tree_bonds = BTreeSet::new();
    let mut ring_bonds = Vec::new();
    let mut actions = vec![Action::Enter(root, None)];
    while let Some(action) = actions.pop() {
        match action {
            Action::Enter(atom, parent) => {
                visited.insert(atom);
                active.insert(atom);
                let mut incident = smiles_incident_bonds_for_style(mol, atom, atom_style)?;
                order_neighbors(&mut incident);
                // Existing ancestors precede new continuations. Stable sorting
                // preserves the bond-order/rank ordering within each class.
                incident.sort_by_key(|(_, _, other)| !active.contains(other));
                actions.push(Action::Exit(atom));
                for (bond, order, other) in incident.into_iter().rev() {
                    if Some(bond) != parent {
                        actions.push(Action::Edge(atom, bond, order, other));
                    }
                }
            }
            Action::Edge(atom, bond, order, other) => {
                if !visited.contains(&other) {
                    tree_bonds.insert(bond);
                    actions.push(Action::Enter(other, Some(bond)));
                } else if active.contains(&other) {
                    ring_bonds.push((bond, other, atom, order));
                }
            }
            Action::Exit(atom) => {
                active.remove(&atom);
            }
        }
    }
    let closures = smiles_ring_closures(ring_bonds);

    Ok(SmilesWritePlan {
        roots: vec![root],
        tree_bonds,
        closures,
    })
}

pub(super) fn smiles_ring_closures(
    ring_bonds: Vec<(BondIndex, AtomIndex, AtomIndex, SmilesBondOrder)>,
) -> BTreeMap<AtomIndex, Vec<SmilesRingClosure>> {
    let mut closures = BTreeMap::<AtomIndex, Vec<SmilesRingClosure>>::new();
    for (bond, first, second, order) in ring_bonds {
        closures.entry(first).or_default().push(SmilesRingClosure {
            bond,
            order,
            other: second,
        });
        closures.entry(second).or_default().push(SmilesRingClosure {
            bond,
            order,
            other: first,
        });
    }
    closures
}

#[derive(Debug, Clone)]
pub(super) struct SmilesStereoWriteContext {
    tetrahedral: BTreeMap<AtomIndex, TetrahedralSmilesState>,
    allenes: BTreeMap<AtomIndex, AlleneStereo>,
    directional: BTreeMap<BondIndex, DirectionalSmilesConstraint>,
    group_references: BTreeSet<AtomIndex>,
}

#[derive(Debug, Clone)]
struct TetrahedralSmilesState {
    carriers: Vec<StereoCarrier>,
    orientation: TetrahedralOrientation,
}

#[derive(Debug, Clone, Copy)]
struct ChiralAtomWriteState {
    orientation: TetrahedralOrientation,
    force_hydrogen: bool,
}

#[derive(Debug, Clone, Copy)]
struct DirectionalSmilesConstraint {
    endpoint: AtomIndex,
    direction_at_endpoint: SmilesDirectionToken,
    component: BondIndex,
}

struct DirectionalBondConstraints {
    preferred: DirectionalSmilesConstraint,
    // The Boolean records whether the two canonically directed bonds must
    // carry opposite marks. Flipping both marks preserves the stereo assertion.
    neighbors: Vec<(BondIndex, bool)>,
}

impl SmilesStereoWriteContext {
    pub(super) fn new(
        mol: &Topology,
        rank: impl Fn(AtomIndex) -> usize,
    ) -> Result<Self, FormatError> {
        let mut tetrahedral = BTreeMap::new();
        let mut allenes = BTreeMap::new();
        let mut double_bonds = Vec::new();
        for (_, element) in mol.stereo_elements() {
            match &element.kind {
                StereoElementKind::Tetrahedral(stereo) => {
                    let Some(orientation) = stereo.orientation else {
                        return Err(SMILES_WRITE.unsupported(format!(
                            "SMILES cannot state the unknown tetrahedral stereo of {}.",
                            stereo.center
                        )));
                    };
                    if tetrahedral
                        .insert(
                            stereo.center,
                            TetrahedralSmilesState {
                                carriers: stereo.carriers.to_vec(),
                                orientation,
                            },
                        )
                        .is_some()
                    {
                        return Err(SMILES_WRITE.unsupported(format!(
                            "{} has more than one tetrahedral stereo element.",
                            Capitalized(stereo.center)
                        )));
                    }
                }
                StereoElementKind::DoubleBond(stereo) => {
                    double_bonds.push(stereo.clone());
                }
                StereoElementKind::Allene(stereo) => {
                    if stereo.orientation.is_none() {
                        return Err(SMILES_WRITE.unsupported(format!(
                            "SMILES cannot state the unknown allene stereo at {}.",
                            stereo.center
                        )));
                    }
                    allenes.insert(stereo.center, stereo.clone());
                }
                StereoElementKind::Axis(_) => {}
            }
        }
        let directional = choose_directional_bonds(mol, double_bonds, &rank)?;
        Ok(Self {
            tetrahedral,
            allenes,
            directional,
            group_references: mol
                .stereo_groups()
                .filter(|(_, group)| {
                    matches!(group.kind, StereoGroupKind::And | StereoGroupKind::Or)
                })
                .filter_map(|(_, group)| {
                    group
                        .members
                        .iter()
                        .filter_map(|id| match &mol.stereo_element(*id)?.kind {
                            StereoElementKind::Tetrahedral(value) => Some(value.center),
                            StereoElementKind::Allene(value) => Some(value.center),
                            _ => None,
                        })
                        .min_by_key(|atom| rank(*atom))
                })
                .collect(),
        })
    }

    fn atom_chirality(
        &self,
        atom: AtomIndex,
        parent: Option<AtomIndex>,
        closures: Option<&[SmilesRingClosure]>,
        children: &[(BondIndex, SmilesBondOrder, AtomIndex)],
        main_child_index: Option<usize>,
    ) -> Option<Result<ChiralAtomWriteState, FormatError>> {
        let stereo = self.tetrahedral.get(&atom)?;
        Some(tetrahedral_chirality_for_smiles_order(
            stereo,
            parent,
            closures,
            children,
            main_child_index,
        ))
    }

    fn directional_bond(
        &self,
        bond: BondIndex,
        left: AtomIndex,
        right: AtomIndex,
        phases: &mut BTreeMap<BondIndex, bool>,
    ) -> Result<Option<SmilesDirectionToken>, FormatError> {
        let Some(constraint) = self.directional.get(&bond) else {
            return Ok(None);
        };
        let direction = directional_mark_for_emitted_bond(
            constraint.direction_at_endpoint,
            constraint.endpoint,
            left,
            right,
        )?;
        let invert = *phases
            .entry(constraint.component)
            .or_insert(direction == SmilesDirectionToken::Down);
        Ok(Some(if invert {
            invert_directional_mark(direction)
        } else {
            direction
        }))
    }
}

fn validate_directional_projection(
    mol: &Topology,
    directional: &BTreeMap<BondIndex, DirectionalSmilesConstraint>,
) -> Result<(), FormatError> {
    use crate::io::{normalize_source_stereo, SourceStereoBondMark, SourceStereoBondMarkKind};
    let expected = mol
        .stereo_elements()
        .filter_map(|(_, element)| match &element.kind {
            StereoElementKind::DoubleBond(value) => Some((value.bond, value)),
            _ => None,
        })
        .collect::<BTreeMap<_, _>>();
    if expected.is_empty() {
        return Ok(());
    }
    let marks = directional
        .iter()
        .map(|(&bond, value)| SourceStereoBondMark {
            bond,
            from: value.endpoint,
            kind: match value.direction_at_endpoint {
                SmilesDirectionToken::Up => SourceStereoBondMarkKind::DirectionalUp,
                SmilesDirectionToken::Down => SourceStereoBondMarkKind::DirectionalDown,
            },
        })
        .collect::<Vec<_>>();
    let mut decoded = mol.edit();
    decoded.graph_mut().clear_stereo();
    normalize_source_stereo(&mut decoded, None, &marks).map_err(|error| {
        SMILES_WRITE
            .unsupported("Bond directions cannot state the double-bond stereo.")
            .with_source(error)
    })?;
    if decoded.stereo_elements().count() != expected.len() {
        return Err(
            SMILES_WRITE.unsupported("Bond directions would add or lose double-bond stereo.")
        );
    }
    for (_, element) in decoded.stereo_elements() {
        let StereoElementKind::DoubleBond(actual) = &element.kind else {
            unreachable!()
        };
        let Some(source) = expected.get(&actual.bond) else {
            return Err(SMILES_WRITE
                .unsupported("Bond directions would add stereo to a double bond without it."));
        };
        let inverted = (source.left_carrier != actual.left_carrier)
            != (source.right_carrier != actual.right_carrier);
        let orientation = source
            .orientation
            .map(|value| if inverted { value.inverted() } else { value });
        if actual.orientation != orientation {
            return Err(SMILES_WRITE
                .unsupported("Bond directions would change a double-bond configuration."));
        }
    }
    Ok(())
}

fn add_double_bond_directional_constraints(
    mol: &Topology,
    stereo: &DoubleBondStereo,
    [left_carrier_bond, right_carrier_bond]: [DoubleBondPrintableCarrierBond; 2],
    constraints: &mut BTreeMap<BondIndex, DirectionalBondConstraints>,
) -> Result<(), FormatError> {
    let orientation = stereo.orientation.expect("validated specified double bond");
    let left_direction = SmilesDirectionToken::Up;
    let right_direction = match orientation {
        DoubleBondOrientation::Together => left_direction,
        DoubleBondOrientation::Opposite => invert_directional_mark(left_direction),
    };
    let left =
        canonical_directional_constraint(mol, left_carrier_bond, stereo.left, left_direction)?;
    let right =
        canonical_directional_constraint(mol, right_carrier_bond, stereo.right, right_direction)?;
    let opposite = left.direction_at_endpoint != right.direction_at_endpoint;
    for (bond, preferred, neighbor) in [
        (left_carrier_bond.bond, left, right_carrier_bond.bond),
        (right_carrier_bond.bond, right, left_carrier_bond.bond),
    ] {
        constraints
            .entry(bond)
            .or_insert_with(|| DirectionalBondConstraints {
                preferred,
                neighbors: Vec::new(),
            })
            .neighbors
            .push((neighbor, opposite));
    }
    Ok(())
}

fn canonical_directional_constraint(
    mol: &Topology,
    carrier: DoubleBondPrintableCarrierBond,
    endpoint: AtomIndex,
    direction: SmilesDirectionToken,
) -> Result<DirectionalSmilesConstraint, FormatError> {
    let bond = mol
        .bond(carrier.bond)
        .expect("the writer visits live bonds");
    let (left, right) = ordered_atom_pair(bond.a(), bond.b());
    let direction = if carrier.invert_direction {
        invert_directional_mark(direction)
    } else {
        direction
    };
    Ok(DirectionalSmilesConstraint {
        endpoint: left,
        direction_at_endpoint: directional_mark_for_emitted_bond(direction, endpoint, left, right)?,
        component: carrier.bond,
    })
}

fn solve_directional_constraints(
    mol: &Topology,
    constraints: BTreeMap<BondIndex, DirectionalBondConstraints>,
    rank: &impl Fn(AtomIndex) -> usize,
) -> Result<BTreeMap<BondIndex, DirectionalSmilesConstraint>, FormatError> {
    let mut assigned = BTreeMap::new();
    // Independent constraint components can meet at a substituted alkene.
    // Their relative phases affect whether redundant marks are compatible, so
    // choose seeds by canonical endpoints, never by source bond numbering.
    let mut seeds = constraints.keys().copied().collect::<Vec<_>>();
    seeds.sort_by_key(|id| {
        let bond = mol.bond(*id).expect("directional bond is live");
        let left = rank(bond.a());
        let right = rank(bond.b());
        (left.min(right), left.max(right))
    });
    for seed in seeds {
        let initial = &constraints[&seed];
        if assigned.contains_key(&seed) {
            continue;
        }
        assigned.insert(seed, initial.preferred);
        let mut pending = vec![seed];
        while let Some(bond) = pending.pop() {
            let direction = assigned[&bond].direction_at_endpoint;
            for &(neighbor, opposite) in &constraints[&bond].neighbors {
                let expected = if opposite {
                    invert_directional_mark(direction)
                } else {
                    direction
                };
                if let Some(previous) = assigned.get(&neighbor) {
                    if previous.direction_at_endpoint != expected {
                        return Err(SMILES_WRITE.unsupported(
                            "The double-bond stereo elements need conflicting bond directions.",
                        ));
                    }
                } else {
                    assigned.insert(
                        neighbor,
                        DirectionalSmilesConstraint {
                            endpoint: constraints[&neighbor].preferred.endpoint,
                            direction_at_endpoint: expected,
                            component: seed,
                        },
                    );
                    pending.push(neighbor);
                }
            }
        }
    }
    Ok(assigned)
}

#[derive(Debug, Clone, Copy)]
struct DoubleBondPrintableCarrierBond {
    bond: BondIndex,
    invert_direction: bool,
}

fn choose_directional_bonds(
    mol: &Topology,
    mut stereo: Vec<DoubleBondStereo>,
    rank: &impl Fn(AtomIndex) -> usize,
) -> Result<BTreeMap<BondIndex, DirectionalSmilesConstraint>, FormatError> {
    if stereo.is_empty() {
        return Ok(BTreeMap::new());
    }
    // Normalize endpoint and assertion order before searching: the first valid
    // encoding must depend on canonical labels, not the source's carrier choice.
    for value in &mut stereo {
        if rank(value.left) > rank(value.right) {
            std::mem::swap(&mut value.left, &mut value.right);
            std::mem::swap(&mut value.left_carrier, &mut value.right_carrier);
        }
    }
    stereo.sort_by_key(|value| (rank(value.left), rank(value.right)));
    let mut candidates = Vec::new();
    for value in &stereo {
        for (endpoint, carrier) in [
            (value.left, value.left_carrier),
            (value.right, value.right_carrier),
        ] {
            let mut bonds = mol
                .incident_bonds(endpoint)
                .expect("the writer visits live atoms")
                .filter(|(id, bond)| *id != value.bond && bond.order == BondOrder::Single)
                .map(|(id, bond)| {
                    (
                        rank(bond.other_atom(endpoint)),
                        DoubleBondPrintableCarrierBond {
                            bond: id,
                            invert_direction: carrier
                                != StereoCarrier::Atom(bond.other_atom(endpoint)),
                        },
                    )
                })
                .collect::<Vec<_>>();
            bonds.sort_by_key(|(label, _)| *label);
            if bonds.is_empty() {
                return Err(SMILES_WRITE.unsupported(
                    "An end of a stereo double bond has no explicit single-bond substituent.",
                ));
            }
            candidates.push(bonds.into_iter().map(|(_, bond)| bond).collect::<Vec<_>>());
        }
    }
    let mut choices = vec![0; candidates.len()];
    for attempt in 0..MAX_DIRECTIONAL_COMBINATIONS {
        let visits = attempt
            .saturating_add(1)
            .saturating_mul(mol.atom_count().saturating_add(mol.bond_count()));
        if visits > MAX_DIRECTIONAL_VISITS {
            return Err(SMILES_WRITE.resource_limit(
                "Assigning bond directions",
                LimitExceeded::new(Resource::Work, MAX_DIRECTIONAL_VISITS, visits),
            ));
        }
        let mut constraints = BTreeMap::new();
        for (index, value) in stereo.iter().enumerate() {
            add_double_bond_directional_constraints(
                mol,
                value,
                [
                    candidates[2 * index][choices[2 * index]],
                    candidates[2 * index + 1][choices[2 * index + 1]],
                ],
                &mut constraints,
            )?;
        }
        // Two marked substituents at one alkene endpoint are redundant only
        // when their outward directions are opposite. Couple their phases so
        // emission cannot independently flip them into contradictory marks.
        for value in &stereo {
            for endpoint in [value.left, value.right] {
                let marked = mol
                    .incident_bonds(endpoint)
                    .expect("stereo endpoint is live")
                    .filter_map(|(id, _)| constraints.contains_key(&id).then_some(id))
                    .collect::<Vec<_>>();
                if let [left, right] = marked.as_slice() {
                    let opposite = (constraints[left].preferred.endpoint == endpoint)
                        == (constraints[right].preferred.endpoint == endpoint);
                    constraints
                        .get_mut(left)
                        .expect("a marked bond has a constraint")
                        .neighbors
                        .push((*right, opposite));
                    constraints
                        .get_mut(right)
                        .expect("a marked bond has a constraint")
                        .neighbors
                        .push((*left, opposite));
                }
            }
        }
        let result =
            solve_directional_constraints(mol, constraints, rank).and_then(|directional| {
                validate_directional_projection(mol, &directional)?;
                Ok(directional)
            });
        let error = match result {
            Ok(directional) => return Ok(directional),
            Err(error) => error,
        };
        let mut next = false;
        for index in (0..choices.len()).rev() {
            choices[index] += 1;
            if choices[index] < candidates[index].len() {
                next = true;
                break;
            }
            choices[index] = 0;
        }
        if !next {
            return Err(error);
        }
    }
    Err(SMILES_WRITE.resource_limit(
        "Assigning bond directions",
        LimitExceeded::first_beyond(Resource::Combinations, MAX_DIRECTIONAL_COMBINATIONS),
    ))
}

fn implicit_double_bond_printable_carrier_bond(
    mol: &Topology,
    endpoint: AtomIndex,
    other_endpoint: AtomIndex,
    focus_bond: BondIndex,
) -> Result<Option<BondIndex>, FormatError> {
    let mut candidates = Vec::new();
    for (bond_id, bond) in mol
        .incident_bonds(endpoint)
        .expect("the writer visits live atoms")
    {
        if bond_id == focus_bond || bond.order != BondOrder::Single {
            continue;
        }
        let other = bond.other_atom(endpoint);
        if other != other_endpoint {
            candidates.push(bond_id);
        }
    }
    match candidates.as_slice() {
        [bond] => Ok(Some(*bond)),
        [] => Ok(None),
        _ => Err(SMILES_WRITE.unsupported(
            format!(
                "SMILES cannot state the double-bond stereo at {endpoint}. The atom has more than one explicit substituent bond."
            ),
        )),
    }
}

fn directional_mark_for_emitted_bond(
    direction_at_endpoint: SmilesDirectionToken,
    endpoint: AtomIndex,
    left: AtomIndex,
    right: AtomIndex,
) -> Result<SmilesDirectionToken, FormatError> {
    if endpoint == left {
        Ok(direction_at_endpoint)
    } else if endpoint == right {
        Ok(invert_directional_mark(direction_at_endpoint))
    } else {
        Err(SMILES_WRITE
            .unsupported("An end of a stereo double bond is not on its directional bond."))
    }
}

fn invert_directional_mark(kind: SmilesDirectionToken) -> SmilesDirectionToken {
    match kind {
        SmilesDirectionToken::Up => SmilesDirectionToken::Down,
        SmilesDirectionToken::Down => SmilesDirectionToken::Up,
    }
}

fn tetrahedral_chirality_for_smiles_order(
    stereo: &TetrahedralSmilesState,
    parent: Option<AtomIndex>,
    closures: Option<&[SmilesRingClosure]>,
    children: &[(BondIndex, SmilesBondOrder, AtomIndex)],
    main_child_index: Option<usize>,
) -> Result<ChiralAtomWriteState, FormatError> {
    let force_hydrogen = stereo
        .carriers
        .iter()
        .any(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen));
    let lone_pair = stereo.carriers.contains(&StereoCarrier::ImplicitLonePair);
    let mut emitted = Vec::with_capacity(stereo.carriers.len());
    if let Some(parent) = parent {
        emitted.push(StereoCarrier::Atom(parent));
    }
    if force_hydrogen && !lone_pair {
        emitted.push(StereoCarrier::ImplicitHydrogen);
    }
    if let Some(closures) = closures {
        emitted.extend(
            closures
                .iter()
                .map(|closure| StereoCarrier::Atom(closure.other)),
        );
    }
    emitted.extend(
        children
            .iter()
            .enumerate()
            .filter(|(index, _)| Some(*index) != main_child_index)
            .map(|(_, (_, _, child))| StereoCarrier::Atom(*child)),
    );
    if let Some(index) = main_child_index {
        emitted.push(StereoCarrier::Atom(children[index].2));
    }
    if lone_pair {
        if force_hydrogen {
            emitted.push(StereoCarrier::ImplicitHydrogen);
        }
        emitted.push(StereoCarrier::ImplicitLonePair);
    }
    if emitted != stereo.carriers {
        let Some(odd) = carrier_permutation_is_odd(&stereo.carriers, &emitted) else {
            return Err(SMILES_WRITE.unsupported(
                "SMILES cannot state the neighbor order of a tetrahedral stereocenter.",
            ));
        };
        Ok(ChiralAtomWriteState {
            orientation: if odd {
                stereo.orientation.inverted()
            } else {
                stereo.orientation
            },
            force_hydrogen,
        })
    } else {
        Ok(ChiralAtomWriteState {
            orientation: stereo.orientation,
            force_hydrogen,
        })
    }
}

/// The `@` or `@@` of each allene's middle atom in one component's emission.
/// Following OpenSMILES, the neighbors of the end written first come in the
/// order its own `@` would list them, then those of the other end, each
/// without its chain neighbor; `@` is the clockwise axis orientation of the
/// first neighbor of each end.
fn allene_chiralities(
    mol: &Topology,
    root: AtomIndex,
    plan: &SmilesWritePlan,
    allenes: &BTreeMap<AtomIndex, AlleneStereo>,
    ordered_children: impl Fn(
        AtomIndex,
        Option<AtomIndex>,
    ) -> Result<
        (Vec<(BondIndex, SmilesBondOrder, AtomIndex)>, Option<usize>),
        FormatError,
    >,
) -> Result<BTreeMap<AtomIndex, TetrahedralOrientation>, FormatError> {
    if allenes.is_empty() {
        return Ok(BTreeMap::new());
    }
    let mut position = BTreeMap::new();
    let mut neighbors = BTreeMap::new();
    let mut pending = vec![(root, None)];
    while let Some((atom, parent)) = pending.pop() {
        position.insert(atom, position.len());
        let (children, main) = ordered_children(atom, parent)?;
        let mut emitted = Vec::new();
        emitted.extend(parent.map(StereoCarrier::Atom));
        // Where hydrogens stand, written or inferred by a reader; an end
        // keeps the slot only when it has one substituent atom besides.
        emitted.push(StereoCarrier::ImplicitHydrogen);
        if let Some(closures) = plan.closures.get(&atom) {
            emitted.extend(
                closures
                    .iter()
                    .map(|closure| StereoCarrier::Atom(closure.other)),
            );
        }
        emitted.extend(
            children
                .iter()
                .enumerate()
                .filter(|(index, _)| Some(*index) != main)
                .map(|(_, (_, _, child))| StereoCarrier::Atom(*child)),
        );
        if let Some(index) = main {
            emitted.push(StereoCarrier::Atom(children[index].2));
            pending.push((children[index].2, Some(atom)));
        }
        for (index, (_, _, child)) in children.iter().enumerate().rev() {
            if Some(index) != main {
                pending.push((*child, Some(atom)));
            }
        }
        neighbors.insert(atom, emitted);
    }
    let mut chiralities = BTreeMap::new();
    for (&center, stereo) in allenes {
        if !position.contains_key(&center) {
            continue;
        }
        let unwritable = || {
            SMILES_WRITE.unsupported(format!(
                "SMILES cannot state the allene stereo at {center}."
            ))
        };
        let mut ends = mol
            .graph()
            .allene_stereo_ends(stereo)
            .ok_or_else(unwritable)?
            .map(|(end, inner)| {
                let carrier = if end == stereo.left {
                    stereo.left_carrier
                } else {
                    stereo.right_carrier
                };
                let mut listed = neighbors.get(&end).cloned().unwrap_or_default();
                listed.retain(|neighbor| *neighbor != StereoCarrier::Atom(inner));
                if listed.len() > 2 {
                    listed.retain(|neighbor| *neighbor != StereoCarrier::ImplicitHydrogen);
                }
                (position.get(&end).copied(), carrier, listed)
            });
        ends.sort_by_key(|(position, _, _)| *position);
        if ends.iter().any(|(position, carrier, listed)| {
            position.is_none() || listed.len() != 2 || !listed.contains(carrier)
        }) {
            return Err(unwritable());
        }
        let inverted = (ends[0].1 != ends[0].2[0]) != (ends[1].1 != ends[1].2[0]);
        let orientation = stereo.orientation.ok_or_else(unwritable)?;
        let orientation = if inverted {
            orientation.inverted()
        } else {
            orientation
        };
        chiralities.insert(
            center,
            match orientation {
                AxisOrientation::Clockwise => TetrahedralOrientation::Clockwise,
                AxisOrientation::CounterClockwise => TetrahedralOrientation::CounterClockwise,
            },
        );
    }
    Ok(chiralities)
}

fn carrier_permutation_is_odd(from: &[StereoCarrier], to: &[StereoCarrier]) -> Option<bool> {
    if from.len() != to.len() {
        return None;
    }
    let mut positions = Vec::with_capacity(to.len());
    let mut used = vec![false; to.len()];
    for carrier in from {
        let position = to
            .iter()
            .enumerate()
            .find(|(index, candidate)| !used[*index] && *candidate == carrier)
            .map(|(index, _)| index)?;
        used[position] = true;
        positions.push(position);
    }
    let mut odd = false;
    for left in 0..positions.len() {
        for right in (left + 1)..positions.len() {
            if positions[left] > positions[right] {
                odd = !odd;
            }
        }
    }
    Some(odd)
}

pub(super) fn write_smiles_component(
    mol: &Topology,
    atom_id: AtomIndex,
    plan: &SmilesWritePlan,
    stereo: Option<&SmilesStereoWriteContext>,
    atom_style: CanonicalAtomStyle,
    canonical: bool,
    order_children: impl Fn(
        AtomIndex,
        &mut Vec<(BondIndex, SmilesBondOrder, AtomIndex)>,
    ) -> Option<usize>,
) -> Result<Emission, FormatError> {
    enum Action {
        Node {
            atom: AtomIndex,
            parent: Option<AtomIndex>,
        },
        Bond {
            bond: BondIndex,
            order: SmilesBondOrder,
            left: AtomIndex,
            right: AtomIndex,
        },
        OpenBranch,
        CloseBranch,
    }

    let mut out = String::new();
    let mut atom_order = Vec::new();
    // Stereo normalization and actual emission must use the same carrier frame.
    let ordered_children = |atom, parent| -> Result<_, FormatError> {
        let mut children = smiles_incident_bonds_for_style(mol, atom, atom_style)?
            .into_iter()
            .filter(|(bond, _, other)| plan.tree_bonds.contains(bond) && Some(*other) != parent)
            .collect::<Vec<_>>();
        let main = order_children(atom, &mut children);
        Ok((children, main))
    };
    let allenes = match stereo {
        Some(context) => {
            allene_chiralities(mol, atom_id, plan, &context.allenes, ordered_children)?
        }
        None => BTreeMap::new(),
    };
    let chirality_at = |atom: AtomIndex,
                        parent: Option<AtomIndex>,
                        closures: Option<&[SmilesRingClosure]>,
                        children: &[(BondIndex, SmilesBondOrder, AtomIndex)],
                        main: Option<usize>| {
        stereo
            .and_then(|context| context.atom_chirality(atom, parent, closures, children, main))
            .or_else(|| {
                allenes.get(&atom).map(|&orientation| {
                    Ok(ChiralAtomWriteState {
                        orientation,
                        force_hydrogen: false,
                    })
                })
            })
    };
    let mut group_inversions = BTreeMap::new();
    let grouped_centers: BTreeMap<_, _> = mol
        .stereo_elements()
        .filter_map(|(_, e)| {
            let group = e.group?;
            if mol
                .stereo_group(group)
                .expect("validated stereo group is live")
                .kind
                == StereoGroupKind::Absolute
            {
                return None;
            }
            match &e.kind {
                StereoElementKind::Tetrahedral(s) => Some((s.center, group)),
                StereoElementKind::Allene(s) => Some((s.center, group)),
                _ => None,
            }
        })
        .collect();
    if canonical {
        if let Some(context) = stereo.filter(|context| !context.group_references.is_empty()) {
            // Normalize the lowest-ranked group member in its emitted carrier
            // frame, even when traversal reaches another member first.
            let mut pending = vec![(atom_id, None)];
            while let Some((atom, parent)) = pending.pop() {
                let (children, main) = ordered_children(atom, parent)?;
                if context.group_references.contains(&atom) {
                    if let Some(state) = chirality_at(
                        atom,
                        parent,
                        plan.closures.get(&atom).map(Vec::as_slice),
                        &children,
                        main,
                    ) {
                        group_inversions.insert(
                            grouped_centers[&atom],
                            state?.orientation == TetrahedralOrientation::CounterClockwise,
                        );
                    }
                }
                pending.extend(
                    children
                        .into_iter()
                        .map(|(_, _, other)| (other, Some(atom))),
                );
            }
        }
    }
    let mut phases = BTreeMap::new();
    let mut open_rings = BTreeMap::new();
    let mut available_rings = (0..=99u64).collect::<BTreeSet<_>>();
    let mut actions = vec![Action::Node {
        atom: atom_id,
        parent: None,
    }];
    while let Some(action) = actions.pop() {
        match action {
            Action::OpenBranch => out.push('('),
            Action::CloseBranch => out.push(')'),
            Action::Bond {
                bond,
                order,
                left,
                right,
            } => {
                let directional = stereo
                    .map(|context| context.directional_bond(bond, left, right, &mut phases))
                    .transpose()?
                    .flatten();
                out.push_str(smiles_bond_between_with_direction(
                    mol,
                    order,
                    left,
                    right,
                    directional,
                    atom_style,
                )?);
            }
            Action::Node { atom, parent } => {
                let atom_record = mol.atom(atom).expect("the writer visits live atoms");
                let closures = plan.closures.get(&atom).map(Vec::as_slice);
                let (children, main_child_index) = ordered_children(atom, parent)?;
                atom_order.push(atom);
                let mut chirality =
                    chirality_at(atom, parent, closures, &children, main_child_index)
                        .transpose()?;
                if canonical {
                    if let (Some(group), Some(state)) = (grouped_centers.get(&atom), &mut chirality)
                    {
                        // The legacy r relationship has distinct semantics
                        // from RDKit's AND/OR groups. Keep its existing emitted
                        // representative; do not reinterpret it as absolute.
                        let invert = if mol.stereo_group(*group).expect("group is live").kind
                            == StereoGroupKind::Relative
                        {
                            *group_inversions
                                .entry(*group)
                                .or_insert(state.orientation == TetrahedralOrientation::Clockwise)
                        } else {
                            group_inversions[group]
                        };
                        if invert {
                            state.orientation = state.orientation.inverted();
                        }
                    }
                }
                out.push_str(&smiles_atom_with_style_and_chirality(
                    mol,
                    atom,
                    atom_record,
                    atom_style,
                    chirality.map(|state| state.orientation),
                    chirality.is_some_and(|state| state.force_hydrogen),
                )?);
                if let Some(closures) = closures {
                    let mut released = Vec::new();
                    for closure in closures {
                        let closure_order = match atom_style {
                            CanonicalAtomStyle::Aromatic => closure.order,
                            CanonicalAtomStyle::StoredKekule => smiles_bond_order(
                                mol.bond(closure.bond)
                                    .expect("the writer visits live bonds")
                                    .order,
                            )?,
                        };
                        let closing = open_rings.contains_key(&closure.bond);
                        if closing {
                            let directional = stereo
                                .map(|context| {
                                    context.directional_bond(
                                        closure.bond,
                                        atom,
                                        closure.other,
                                        &mut phases,
                                    )
                                })
                                .transpose()?
                                .flatten();
                            out.push_str(smiles_bond_between_with_direction(
                                mol,
                                closure_order,
                                atom,
                                closure.other,
                                directional,
                                atom_style,
                            )?);
                        }
                        let number = if let Some(number) = open_rings.remove(&closure.bond) {
                            released.push(number);
                            number
                        } else {
                            let number = available_rings
                                .range(1..)
                                .next()
                                .copied()
                                .or_else(|| available_rings.first().copied())
                                // Preserve source-order export's full capacity:
                                // when every other label is live, a label just
                                // closed on this atom can legally be reused.
                                .or_else(|| (!canonical).then(|| released.pop()).flatten())
                                .ok_or_else(|| {
                                    SMILES_WRITE.resource_limit(
                                        "The SMILES",
                                        LimitExceeded::first_beyond(Resource::RingClosures, 100),
                                    )
                                })?;
                            available_rings.remove(&number);
                            open_rings.insert(closure.bond, number);
                            number
                        };
                        out.push_str(&smiles_ring_number(number));
                    }
                    // Do not close and reopen the same label on one atom.
                    available_rings.extend(released);
                }

                if let Some(index) = main_child_index {
                    let (bond, order, child) = children[index];
                    actions.push(Action::Node {
                        atom: child,
                        parent: Some(atom),
                    });
                    actions.push(Action::Bond {
                        bond,
                        order,
                        left: atom,
                        right: child,
                    });
                }
                for (index, (bond, order, child)) in children.into_iter().enumerate().rev() {
                    if Some(index) == main_child_index {
                        continue;
                    }
                    actions.push(Action::CloseBranch);
                    actions.push(Action::Node {
                        atom: child,
                        parent: Some(atom),
                    });
                    actions.push(Action::Bond {
                        bond,
                        order,
                        left: atom,
                        right: child,
                    });
                    actions.push(Action::OpenBranch);
                }
            }
        }
    }
    Ok(Emission::new(mol, out, &atom_order))
}

pub(super) fn smiles_incident_bonds_for_style(
    mol: &Topology,
    atom_id: AtomIndex,
    atom_style: CanonicalAtomStyle,
) -> Result<Vec<(BondIndex, SmilesBondOrder, AtomIndex)>, FormatError> {
    let mut incident = Vec::new();
    for (bond_id, bond) in mol
        .incident_bonds(atom_id)
        .expect("the writer visits live atoms")
    {
        let order = match atom_style {
            CanonicalAtomStyle::Aromatic
                if mol
                    .perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id))
                    == Some(true)
                    && !matches!(bond.order, BondOrder::Triple | BondOrder::Quadruple) =>
            {
                SmilesBondOrder::Aromatic
            }
            CanonicalAtomStyle::Aromatic | CanonicalAtomStyle::StoredKekule => {
                smiles_bond_order(bond.order)?
            }
        };
        incident.push((bond_id, order, bond.other_atom(atom_id)));
    }
    incident.sort_by_key(|(bond_id, _, atom)| (*atom, *bond_id));
    Ok(incident)
}

pub(super) fn smiles_ring_number(number: u64) -> String {
    if number < 10 {
        number.to_string()
    } else {
        format!("%{number}")
    }
}

fn smiles_bond_order(order: BondOrder) -> Result<SmilesBondOrder, FormatError> {
    match order {
        BondOrder::Single => Ok(SmilesBondOrder::Single),
        BondOrder::Double => Ok(SmilesBondOrder::Double),
        BondOrder::Triple => Ok(SmilesBondOrder::Triple),
        BondOrder::Quadruple => Ok(SmilesBondOrder::Quadruple),
        BondOrder::Zero | BondOrder::Dative => {
            Err(SMILES_WRITE.unsupported("SMILES cannot state zero-order or dative bonds."))
        }
    }
}

fn smiles_bond(order: SmilesBondOrder) -> &'static str {
    match order {
        SmilesBondOrder::Single => "",
        SmilesBondOrder::Double => "=",
        SmilesBondOrder::Triple => "#",
        SmilesBondOrder::Quadruple => "$",
        SmilesBondOrder::Aromatic => ":",
    }
}

pub(super) fn smiles_bond_between(
    mol: &Topology,
    order: SmilesBondOrder,
    left: AtomIndex,
    right: AtomIndex,
) -> &'static str {
    if matches!(order, SmilesBondOrder::Single | SmilesBondOrder::Aromatic)
        && mol
            .perception()
            .aromaticity()
            .map(|aromaticity| aromaticity.atom_is_aromatic(left))
            == Some(true)
        && mol
            .perception()
            .aromaticity()
            .map(|aromaticity| aromaticity.atom_is_aromatic(right))
            == Some(true)
    {
        return if order == SmilesBondOrder::Single {
            "-"
        } else {
            ""
        };
    }
    smiles_bond(order)
}

fn smiles_bond_between_with_direction(
    mol: &Topology,
    order: SmilesBondOrder,
    left: AtomIndex,
    right: AtomIndex,
    directional: Option<SmilesDirectionToken>,
    atom_style: CanonicalAtomStyle,
) -> Result<&'static str, FormatError> {
    if let Some(directional) = directional {
        if order != SmilesBondOrder::Single {
            return Err(SMILES_WRITE
                .unsupported("SMILES cannot put a bond direction on a bond that is not single."));
        }
        return match directional {
            SmilesDirectionToken::Up => Ok("/"),
            SmilesDirectionToken::Down => Ok("\\"),
        };
    }
    match atom_style {
        CanonicalAtomStyle::Aromatic => Ok(smiles_bond_between(mol, order, left, right)),
        // Uppercase Kekule atoms imply a single bond when no symbol is given,
        // even when their source molecule has installed aromatic perception.
        CanonicalAtomStyle::StoredKekule => Ok(smiles_bond(order)),
    }
}

pub(super) fn smiles_atom(atom: &Atom, aromatic: bool, inferred_hydrogens: u8) -> String {
    smiles_atom_with_chirality(atom, aromatic, inferred_hydrogens, None, false)
}

fn smiles_atom_with_chirality(
    atom: &Atom,
    aromatic: bool,
    inferred_hydrogens: u8,
    chirality: Option<TetrahedralOrientation>,
    force_hydrogen: bool,
) -> String {
    let bracket_hydrogens = if force_hydrogen {
        atom.hydrogens.represented_count().max(1)
    } else {
        atom.hydrogens.represented_count()
    };
    let organic =
        bracket_hydrogens == 0 && chirality.is_none() && smiles_atom_is_organic_subset(atom);
    if organic {
        if aromatic {
            atom.element.symbol().to_ascii_lowercase()
        } else {
            atom.element.symbol().to_owned()
        }
    } else {
        // Bracket atoms do not infer hydrogens in SMILES. Metadata (isotopes,
        // maps, charge or stereo) can require brackets even when the stored
        // atom permits inference, so materialize the installed count here.
        let bracket_hydrogens = atom
            .hydrogens
            .represented_count()
            .saturating_add(inferred_hydrogens)
            .max(bracket_hydrogens);
        let mut out = String::from("[");
        if let Some(isotope) = atom.isotope {
            out.push_str(&isotope.to_string());
        }
        if aromatic {
            out.push_str(&atom.element.symbol().to_ascii_lowercase());
        } else {
            out.push_str(atom.element.symbol());
        }
        if let Some(chirality) = chirality {
            out.push('@');
            if chirality == TetrahedralOrientation::CounterClockwise {
                out.push('@');
            }
        }
        if bracket_hydrogens > 0 {
            out.push('H');
            if bracket_hydrogens > 1 {
                out.push_str(&bracket_hydrogens.to_string());
            }
        }
        if atom.formal_charge > 0 {
            out.push('+');
            if atom.formal_charge > 1 {
                out.push_str(&atom.formal_charge.to_string());
            }
        } else if atom.formal_charge < 0 {
            out.push('-');
            if atom.formal_charge < -1 {
                out.push_str(&atom.formal_charge.unsigned_abs().to_string());
            }
        }
        if let Some(map) = atom.atom_map {
            out.push(':');
            out.push_str(&map.to_string());
        }
        out.push(']');
        out
    }
}

fn smiles_atom_with_style_and_chirality(
    mol: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
    atom_style: CanonicalAtomStyle,
    chirality: Option<TetrahedralOrientation>,
    force_hydrogen: bool,
) -> Result<String, FormatError> {
    let aromatic = mol
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id))
        == Some(true);
    let perceived_hydrogens = mol
        .perception()
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom_id));
    let inferred_hydrogens = perceived_hydrogens.unwrap_or(0);
    let written = if matches!(atom_style, CanonicalAtomStyle::StoredKekule) && aromatic {
        let mut normalized = atom.clone();
        let mut normalized_implicit = inferred_hydrogens;
        if !matches!(atom.element.symbol(), "B" | "C") && inferred_hydrogens > 0 {
            normalized.hydrogens = ImplicitHydrogens::Fixed(
                atom.hydrogens
                    .represented_count()
                    .saturating_add(inferred_hydrogens),
            );
            normalized_implicit = 0;
        }
        smiles_atom_with_chirality(
            &normalized,
            false,
            normalized_implicit,
            chirality,
            force_hydrogen,
        )
    } else if aromatic
        && atom.hydrogens.is_inferred()
        && inferred_hydrogens > 0
        && !super::canonical::canonical_smiles_can_use_organic_form(
            mol,
            atom_id,
            atom,
            true,
            inferred_hydrogens,
            false,
        )?
    {
        // A reader would infer other hydrogens on the organic form, as it
        // infers none on the `p` of 1H-phosphole, so the count is written.
        let mut normalized = atom.clone();
        normalized.hydrogens = ImplicitHydrogens::Fixed(inferred_hydrogens);
        smiles_atom_with_chirality(&normalized, true, 0, chirality, force_hydrogen)
    } else {
        smiles_atom_with_chirality(
            atom,
            aromatic,
            inferred_hydrogens,
            chirality,
            force_hydrogen,
        )
    };
    if atom.hydrogens.is_inferred() && perceived_hydrogens.is_none() && written.starts_with('[') {
        return Err(SMILES_WRITE.missing_perception(format!(
            "{} has no hydrogen perception. Perceive the molecule first.",
            Capitalized(atom_id)
        )));
    }
    if written.starts_with('[') {
        validate_smiles_bracket_radical(mol, atom_id, atom, inferred_hydrogens)?;
    }
    Ok(written)
}

pub(super) fn validate_smiles_bracket_radical(
    mol: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
    inferred_hydrogens: u8,
) -> Result<(), FormatError> {
    // At most one term is nonzero: perception infers no hydrogens on a fixed count.
    let hydrogens = atom
        .hydrogens
        .represented_count()
        .saturating_add(inferred_hydrogens);
    let electrons = crate::molecule::valence_model::rdkit_bracket_radical_electrons(
        atom,
        crate::molecule::valence_model::explicit_valence(mol.graph(), atom_id),
        mol.incident_bonds(atom_id)
            .expect("the writer visits live atoms")
            .count(),
        hydrogens,
    );
    if atom.radical != AtomRadical::new(electrons, None) {
        return Err(SMILES_WRITE.unsupported(format!(
            "Writing {atom_id} in brackets would change its radical electrons or spin."
        )));
    }
    Ok(())
}

fn smiles_atom_is_organic_subset(atom: &Atom) -> bool {
    atom.isotope.is_none()
        && atom.radical.is_none()
        && atom.formal_charge == 0
        && atom.hydrogens.is_inferred()
        && atom.atom_map.is_none()
        && matches!(
            atom.element.symbol(),
            "B" | "C" | "N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I"
        )
}

pub(super) fn smiles_atom_requires_brackets(atom: &Atom) -> bool {
    !smiles_atom_is_organic_subset(atom)
}
