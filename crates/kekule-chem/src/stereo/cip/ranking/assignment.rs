use super::*;
use crate::perception::Perceived;
use crate::perception::Perception;
use kekule_core::stereo::AlleneStereo;
use kekule_core::stereo::AxisOrientation;
use kekule_core::stereo::AxisStereo;
use kekule_core::stereo::DoubleBondOrientation;
use kekule_core::stereo::DoubleBondStereo;
use kekule_core::stereo::StereoCarrier;
use kekule_core::stereo::StereoDescriptor;
use kekule_core::stereo::StereoElement;
use kekule_core::stereo::StereoElementId;
use kekule_core::stereo::StereoElementKind;
use kekule_core::stereo::TetrahedralOrientation;
use kekule_core::stereo::TetrahedralStereo;
use kekule_core::topology::BondIndex;

pub(super) enum CipElementAssignment {
    Assigned(StereoDescriptor),
    Skipped(CipSkippedReason),
    Unresolved,
    Issue(CipAssignmentFailure),
}

pub(super) fn assign_cip_element(
    mol: Perceived<'_>,
    id: StereoElementId,
    element: &StereoElement,
    options: CipAssignmentOptions,
) -> CipElementAssignment {
    if !element.is_specified() {
        return CipElementAssignment::Skipped(CipSkippedReason::UnknownConfiguration);
    }
    let assignment = match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assign_tetrahedral_descriptor(mol, id, stereo, options)
        }
        StereoElementKind::DoubleBond(stereo) => {
            assign_double_bond_descriptor(mol, id, stereo, options)
        }
        StereoElementKind::Axis(stereo) => assign_axis_descriptor(mol, id, stereo, options),
        StereoElementKind::Allene(stereo) => assign_allene_descriptor(mol, id, stereo, options),
    };
    match assignment {
        Ok(descriptor) => CipElementAssignment::Assigned(descriptor),
        Err(CipAssignmentFailure::UnresolvedPriority { .. }) => CipElementAssignment::Unresolved,
        Err(issue) => CipElementAssignment::Issue(issue),
    }
}

pub(super) fn set_stereo_descriptor(
    perception: &mut Perception,
    id: StereoElementId,
    descriptor: StereoDescriptor,
) {
    perception.install_cip_descriptor(id, descriptor);
}

fn assign_tetrahedral_descriptor(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &TetrahedralStereo,
    options: CipAssignmentOptions,
) -> CipResult<StereoDescriptor> {
    match assign_tetrahedral_descriptor_with_auxiliary(mol, element, stereo, options, false) {
        Err(CipAssignmentFailure::UnresolvedPriority { .. }) => {
            assign_tetrahedral_descriptor_with_auxiliary(mol, element, stereo, options, true)
        }
        result => result,
    }
}

fn assign_tetrahedral_descriptor_with_auxiliary(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &TetrahedralStereo,
    options: CipAssignmentOptions,
    allow_auxiliary_descriptors: bool,
) -> CipResult<StereoDescriptor> {
    let ranked = ranked_tetrahedral_carriers(
        mol,
        element,
        stereo.center,
        &stereo.carriers,
        options,
        allow_auxiliary_descriptors,
    )?;
    tetrahedral_descriptor_from_ranked(element, stereo, &ranked)
}

pub(super) fn tetrahedral_descriptor_from_ranked(
    element: StereoElementId,
    stereo: &TetrahedralStereo,
    ranked: &RankedCarriers,
) -> CipResult<StereoDescriptor> {
    let orientation = stereo
        .orientation
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let mut priority_positions = Vec::new();
    for carrier in &ranked.carriers {
        let Some(position) = stereo
            .carriers
            .iter()
            .position(|candidate| candidate == carrier)
        else {
            return Err(CipAssignmentFailure::UnresolvedPriority { element });
        };
        priority_positions.push(position);
    }
    let even = permutation_is_even(&priority_positions);
    let descriptor_is_r = matches!(orientation, TetrahedralOrientation::Clockwise) != even;
    let descriptor = match (descriptor_is_r, ranked.pseudo_asymmetric_ordering) {
        (true, true) => StereoDescriptor::LowerR,
        (false, true) => StereoDescriptor::LowerS,
        (true, false) => StereoDescriptor::R,
        (false, false) => StereoDescriptor::S,
    };
    Ok(descriptor)
}

fn assign_double_bond_descriptor(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &DoubleBondStereo,
    options: CipAssignmentOptions,
) -> CipResult<StereoDescriptor> {
    let orientation = stereo
        .orientation
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let left_carriers = double_bond_endpoint_carriers(mol, stereo.left, stereo.right, stereo.bond);
    let right_carriers = double_bond_endpoint_carriers(mol, stereo.right, stereo.left, stereo.bond);
    let left_ranked = ranked_carriers(
        mol,
        element,
        stereo.left,
        &left_carriers,
        options,
        true,
        false,
    )?;
    let right_ranked = ranked_carriers(
        mol,
        element,
        stereo.right,
        &right_carriers,
        options,
        true,
        false,
    )?;
    double_bond_descriptor_from_ranked(
        element,
        orientation,
        (stereo.left_carrier, stereo.right_carrier),
        &left_ranked,
        &right_ranked,
    )
}

fn assign_axis_descriptor(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &AxisStereo,
    options: CipAssignmentOptions,
) -> CipResult<StereoDescriptor> {
    let orientation = stereo
        .orientation
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let bond = mol
        .bond(stereo.axis)
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let (left, right) = bond.endpoints();
    let (left_reference, right_reference) =
        axis_reference_carriers(&mol, element, stereo, left, right)?;
    let left_ranked = ranked_carriers(
        mol,
        element,
        left,
        &axis_endpoint_carriers(mol, left, right, stereo.axis),
        options,
        true,
        true,
    )?;
    let right_ranked = ranked_carriers(
        mol,
        element,
        right,
        &axis_endpoint_carriers(mol, right, left, stereo.axis),
        options,
        true,
        true,
    )?;
    axis_descriptor_from_ranked(
        element,
        orientation,
        (left_reference, right_reference),
        &left_ranked,
        &right_ranked,
    )
}

/// An allene's descriptor (IUPAC 2013, P-93.5.1.1): the substituents of
/// each end are ranked from that end, with auxiliary descriptors when
/// constitution ties, and the turn from the higher-ranked near substituent
/// to the higher-ranked far one names the helix, M or P (m or p when the
/// ends' orderings are pseudoasymmetric).
fn assign_allene_descriptor(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &AlleneStereo,
    options: CipAssignmentOptions,
) -> CipResult<StereoDescriptor> {
    let orientation = stereo
        .orientation
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let [left_carriers, right_carriers] = allene_end_carriers(mol, element, stereo)?;
    let left_ranked = ranked_carriers(
        mol,
        element,
        stereo.left,
        &left_carriers,
        options,
        true,
        false,
    )?;
    let right_ranked = ranked_carriers(
        mol,
        element,
        stereo.right,
        &right_carriers,
        options,
        true,
        false,
    )?;
    axis_descriptor_from_ranked(
        element,
        orientation,
        (stereo.left_carrier, stereo.right_carrier),
        &left_ranked,
        &right_ranked,
    )
}

/// The two substituents of each end of an allene's chain, outside the
/// chain.
pub(super) fn allene_end_carriers(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &AlleneStereo,
) -> CipResult<[Vec<StereoCarrier>; 2]> {
    let [(left, left_inner), (right, right_inner)] = mol
        .allene_stereo_ends(stereo)
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let carriers = |end, inner| {
        mol.bond_between(end, inner)
            .map(|bond| double_bond_endpoint_carriers(mol, end, inner, bond))
            .filter(|carriers| carriers.len() == 2)
            .ok_or(CipAssignmentFailure::UnresolvedPriority { element })
    };
    Ok([carriers(left, left_inner)?, carriers(right, right_inner)?])
}

fn ranked_endpoint_relation(
    element: StereoElementId,
    (left_reference, right_reference): (StereoCarrier, StereoCarrier),
    left: &RankedCarriers,
    right: &RankedCarriers,
) -> CipResult<(bool, bool)> {
    let left_top = left
        .carriers
        .first()
        .copied()
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let right_top = right
        .carriers
        .first()
        .copied()
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    Ok((
        (left_reference != left_top) != (right_reference != right_top),
        left.pseudo_asymmetric_ordering != right.pseudo_asymmetric_ordering,
    ))
}

pub(super) fn double_bond_descriptor_from_ranked(
    element: StereoElementId,
    mut orientation: DoubleBondOrientation,
    references: (StereoCarrier, StereoCarrier),
    left: &RankedCarriers,
    right: &RankedCarriers,
) -> CipResult<StereoDescriptor> {
    let (inverted, pseudo) = ranked_endpoint_relation(element, references, left, right)?;
    if inverted {
        orientation = orientation.inverted();
    }
    Ok(match (orientation, pseudo) {
        (DoubleBondOrientation::Together, true) => StereoDescriptor::SeqCis,
        (DoubleBondOrientation::Opposite, true) => StereoDescriptor::SeqTrans,
        (DoubleBondOrientation::Together, false) => StereoDescriptor::Z,
        (DoubleBondOrientation::Opposite, false) => StereoDescriptor::E,
    })
}

pub(super) fn axis_descriptor_from_ranked(
    element: StereoElementId,
    mut orientation: AxisOrientation,
    references: (StereoCarrier, StereoCarrier),
    left: &RankedCarriers,
    right: &RankedCarriers,
) -> CipResult<StereoDescriptor> {
    let (inverted, pseudo) = ranked_endpoint_relation(element, references, left, right)?;
    if inverted {
        orientation = orientation.inverted();
    }
    Ok(match (orientation, pseudo) {
        (AxisOrientation::CounterClockwise, true) => StereoDescriptor::LowerM,
        (AxisOrientation::Clockwise, true) => StereoDescriptor::LowerP,
        (AxisOrientation::CounterClockwise, false) => StereoDescriptor::M,
        (AxisOrientation::Clockwise, false) => StereoDescriptor::P,
    })
}

pub(super) fn axis_reference_carriers(
    mol: &Topology,
    element: StereoElementId,
    stereo: &AxisStereo,
    left: AtomIndex,
    right: AtomIndex,
) -> CipResult<(StereoCarrier, StereoCarrier)> {
    if stereo.carriers.len() != 2 {
        return Err(CipAssignmentFailure::UnresolvedPriority { element });
    }
    let mut left_reference = None;
    let mut right_reference = None;
    for carrier in &stereo.carriers {
        let StereoCarrier::Atom(atom) = carrier else {
            return Err(CipAssignmentFailure::UnresolvedPriority { element });
        };
        let adjacent_left = mol.bond_between(left, *atom).is_some();
        let adjacent_right = mol.bond_between(right, *atom).is_some();
        match (adjacent_left, adjacent_right) {
            (true, false) if left_reference.is_none() => left_reference = Some(*carrier),
            (false, true) if right_reference.is_none() => right_reference = Some(*carrier),
            _ => return Err(CipAssignmentFailure::UnresolvedPriority { element }),
        }
    }
    match (left_reference, right_reference) {
        (Some(left), Some(right)) => Ok((left, right)),
        _ => Err(CipAssignmentFailure::UnresolvedPriority { element }),
    }
}

pub(super) fn axis_endpoint_carriers(
    mol: Perceived<'_>,
    endpoint: AtomIndex,
    other_endpoint: AtomIndex,
    axis: BondIndex,
) -> Vec<StereoCarrier> {
    let mut carriers = Vec::new();
    if let Some(incident) = mol.incident_bonds(endpoint) {
        for (bond_id, bond) in incident {
            if bond_id != axis {
                carriers.push(StereoCarrier::Atom(
                    bond.other_atom(endpoint).expect("the bond joins the atom"),
                ));
            }
        }
    }
    if atom_hydrogen_count(mol, endpoint) > 0
        && mol.bond_between(endpoint, other_endpoint).is_some()
    {
        carriers.push(StereoCarrier::ImplicitHydrogen);
    }
    carriers
}

fn ranked_carriers(
    mol: Perceived<'_>,
    element: StereoElementId,
    root: AtomIndex,
    carriers: &[StereoCarrier],
    options: CipAssignmentOptions,
    allow_auxiliary_descriptors: bool,
    atropisomer_mode: bool,
) -> CipResult<RankedCarriers> {
    if allow_auxiliary_descriptors {
        let constitutional = carrier_signatures(
            mol,
            element,
            root,
            carriers,
            options,
            false,
            atropisomer_mode,
        )?;
        if let Ok(ranked) = rank_carrier_signatures(element, &constitutional, None) {
            return Ok(ranked);
        }
    }
    let signatures = carrier_signatures(
        mol,
        element,
        root,
        carriers,
        options,
        allow_auxiliary_descriptors,
        atropisomer_mode,
    )?;
    rank_carrier_signatures(element, &signatures, None)
}

fn ranked_tetrahedral_carriers(
    mol: Perceived<'_>,
    element: StereoElementId,
    root: AtomIndex,
    carriers: &[StereoCarrier],
    options: CipAssignmentOptions,
    allow_auxiliary_descriptors: bool,
) -> CipResult<RankedCarriers> {
    let signatures = carrier_signatures(
        mol,
        element,
        root,
        carriers,
        options,
        allow_auxiliary_descriptors,
        false,
    )?;
    match rank_carrier_signatures(element, &signatures, None) {
        Ok(ranked) => Ok(ranked),
        Err(CipAssignmentFailure::UnresolvedPriority { .. })
            if allow_auxiliary_descriptors && carriers.len() == 4 =>
        {
            rank_tetrahedral_signatures_with_rule6(element, &signatures)
        }
        Err(issue) => Err(issue),
    }
}

pub(super) fn element_is_finally_nonstereogenic(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo_element: &StereoElement,
    options: CipAssignmentOptions,
) -> CipResult<bool> {
    if !stereo_element.is_specified() {
        return Ok(false);
    }
    match &stereo_element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            tetrahedral_final_tie_is_nonstereogenic(mol, element, stereo, options)
        }
        StereoElementKind::DoubleBond(stereo) => {
            double_bond_final_tie_is_nonstereogenic(mol, element, stereo, options)
        }
        StereoElementKind::Axis(stereo) => {
            axis_final_tie_is_nonstereogenic(mol, element, stereo, options)
        }
        StereoElementKind::Allene(stereo) => {
            let [left_carriers, right_carriers] = allene_end_carriers(mol, element, stereo)?;
            Ok(endpoint_final_tie_is_nonstereogenic(
                mol,
                element,
                stereo.left,
                &left_carriers,
                options,
                false,
            )? || endpoint_final_tie_is_nonstereogenic(
                mol,
                element,
                stereo.right,
                &right_carriers,
                options,
                false,
            )?)
        }
    }
}

fn tetrahedral_final_tie_is_nonstereogenic(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &TetrahedralStereo,
    options: CipAssignmentOptions,
) -> CipResult<bool> {
    let signatures = carrier_signatures(
        mol,
        element,
        stereo.center,
        &stereo.carriers,
        options,
        true,
        false,
    )?;
    match rank_tetrahedral_signatures_with_rule6(element, &signatures) {
        Ok(_) => Ok(false),
        Err(CipAssignmentFailure::UnresolvedPriority { .. }) => {
            Ok(grouped_signature_indices(&signatures)
                .iter()
                .any(|group| group.len() > 1))
        }
        Err(issue) => Err(issue),
    }
}

fn double_bond_final_tie_is_nonstereogenic(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &DoubleBondStereo,
    options: CipAssignmentOptions,
) -> CipResult<bool> {
    let left_carriers = double_bond_endpoint_carriers(mol, stereo.left, stereo.right, stereo.bond);
    let right_carriers = double_bond_endpoint_carriers(mol, stereo.right, stereo.left, stereo.bond);
    Ok(endpoint_final_tie_is_nonstereogenic(
        mol,
        element,
        stereo.left,
        &left_carriers,
        options,
        false,
    )? || endpoint_final_tie_is_nonstereogenic(
        mol,
        element,
        stereo.right,
        &right_carriers,
        options,
        false,
    )?)
}

fn axis_final_tie_is_nonstereogenic(
    mol: Perceived<'_>,
    element: StereoElementId,
    stereo: &AxisStereo,
    options: CipAssignmentOptions,
) -> CipResult<bool> {
    let bond = mol
        .bond(stereo.axis)
        .ok_or(CipAssignmentFailure::UnresolvedPriority { element })?;
    let (left, right) = bond.endpoints();
    axis_reference_carriers(&mol, element, stereo, left, right)?;
    let left_carriers = axis_endpoint_carriers(mol, left, right, stereo.axis);
    let right_carriers = axis_endpoint_carriers(mol, right, left, stereo.axis);
    Ok(
        endpoint_final_tie_is_nonstereogenic(mol, element, left, &left_carriers, options, true)?
            || endpoint_final_tie_is_nonstereogenic(
                mol,
                element,
                right,
                &right_carriers,
                options,
                true,
            )?,
    )
}

fn endpoint_final_tie_is_nonstereogenic(
    mol: Perceived<'_>,
    element: StereoElementId,
    root: AtomIndex,
    carriers: &[StereoCarrier],
    options: CipAssignmentOptions,
    atropisomer_mode: bool,
) -> CipResult<bool> {
    if carriers.len() < 2 {
        return Ok(false);
    }
    let signatures = carrier_signatures(
        mol,
        element,
        root,
        carriers,
        options,
        true,
        atropisomer_mode,
    )?;
    match rank_carrier_signatures(element, &signatures, None) {
        Ok(_) => Ok(false),
        Err(CipAssignmentFailure::UnresolvedPriority { .. }) => {
            Ok(grouped_signature_indices(&signatures)
                .iter()
                .any(|group| group.len() > 1))
        }
        Err(issue) => Err(issue),
    }
}

fn carrier_signatures(
    mol: Perceived<'_>,
    element: StereoElementId,
    root: AtomIndex,
    carriers: &[StereoCarrier],
    options: CipAssignmentOptions,
    allow_auxiliary_descriptors: bool,
    atropisomer_mode: bool,
) -> CipResult<Vec<(StereoCarrier, LigandSignature)>> {
    let mancude_atoms = cip_mancude_atoms(mol);
    if allow_auxiliary_descriptors
        && mol
            .stereo_elements()
            .any(|(id, stereo)| id != element && stereo.is_specified())
    {
        let (_, descriptor_context) = auxiliary_descriptors(
            mol,
            element,
            root,
            options,
            &mancude_atoms,
            atropisomer_mode,
        )?;
        let build_context = LigandBuildContext {
            mol,
            descriptor_context: &descriptor_context,
            options,
            mancude_atoms: &mancude_atoms,
            atropisomer_mode,
        };
        let signatures = build_carrier_signatures(&build_context, root, carriers)
            .map_err(|issue| issue.for_element(element))?;
        return Ok(signatures);
    }
    let descriptor_context = DescriptorContext::new(element);
    let build_context = LigandBuildContext {
        mol,
        descriptor_context: &descriptor_context,
        options,
        mancude_atoms: &mancude_atoms,
        atropisomer_mode,
    };
    expansion::carrier_signatures(
        &build_context,
        carriers
            .iter()
            .copied()
            .map(|carrier| (carrier, carrier_node(carrier, root))),
        |node| {
            let priority = node.priority(&build_context);
            let mut children = Vec::new();
            node.extend(mol, &mancude_atoms, atropisomer_mode, &mut children);
            (priority, children)
        },
    )
    .map_err(|issue| issue.for_element(element))
}

/// The digraph rooted at `root`, with the auxiliary descriptors of every
/// stereo element in it but `element`.
fn auxiliary_descriptors(
    mol: Perceived<'_>,
    element: StereoElementId,
    root: AtomIndex,
    options: CipAssignmentOptions,
    mancude_atoms: &[Option<MancudeAtom>],
    atropisomer_mode: bool,
) -> CipResult<(AuxiliaryGraph, DescriptorContext)> {
    let mut descriptors = DescriptorContext::new(element);
    let graph = build_auxiliary_graph(mol, root, options, mancude_atoms, atropisomer_mode)
        .map_err(|issue| issue.for_element(element))?;
    precompute_auxiliary_descriptors(
        mol,
        &mut descriptors,
        &graph,
        options,
        mancude_atoms,
        atropisomer_mode,
    );
    Ok((graph, descriptors))
}

/// Whether the ranking of `element` used the absence of an auxiliary
/// descriptor of one of `unranked`. The sequence rules read an absent
/// descriptor as that of a nonstereogenic unit, which is not known of an
/// element that could not be ranked.
///
/// Constitution alone ranks most ends, and an auxiliary descriptor is worked
/// out in the digraph of `element`, so one can be known although the element
/// itself could not be ranked.
pub(super) fn ranking_rests_on(
    mol: Perceived<'_>,
    element: StereoElementId,
    options: CipAssignmentOptions,
    unranked: &HashSet<StereoElementId>,
) -> bool {
    // Every end of a ranked element expands again as it did before.
    ranking_ends(mol, element).is_none_or(|ends| {
        ends.iter().any(|(root, carriers, atropisomer_mode)| {
            end_rests_on(
                mol,
                element,
                (*root, carriers),
                options,
                *atropisomer_mode,
                unranked,
            )
            .unwrap_or(true)
        })
    })
}

/// The atoms whose carriers rank `element`, the carriers of each, and
/// whether they rank in atropisomer mode.
fn ranking_ends(
    mol: Perceived<'_>,
    element: StereoElementId,
) -> Option<Vec<(AtomIndex, Vec<StereoCarrier>, bool)>> {
    Some(match &mol.stereo_element(element)?.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            vec![(stereo.center, stereo.carriers.to_vec(), false)]
        }
        StereoElementKind::DoubleBond(stereo) => {
            [(stereo.left, stereo.right), (stereo.right, stereo.left)]
                .map(|(end, other)| {
                    let carriers = double_bond_endpoint_carriers(mol, end, other, stereo.bond);
                    (end, carriers, false)
                })
                .into()
        }
        StereoElementKind::Axis(stereo) => {
            let (left, right) = mol.bond(stereo.axis)?.endpoints();
            [(left, right), (right, left)]
                .map(|(end, other)| {
                    let carriers = axis_endpoint_carriers(mol, end, other, stereo.axis);
                    (end, carriers, true)
                })
                .into()
        }
        StereoElementKind::Allene(stereo) => {
            let [left, right] = allene_end_carriers(mol, element, stereo).ok()?;
            vec![(stereo.left, left, false), (stereo.right, right, false)]
        }
    })
}

fn end_rests_on(
    mol: Perceived<'_>,
    element: StereoElementId,
    (root, carriers): (AtomIndex, &[StereoCarrier]),
    options: CipAssignmentOptions,
    atropisomer_mode: bool,
    unranked: &HashSet<StereoElementId>,
) -> CipResult<bool> {
    let constitutional = carrier_signatures(
        mol,
        element,
        root,
        carriers,
        options,
        false,
        atropisomer_mode,
    )?;
    if rank_carrier_signatures(element, &constitutional, None).is_ok() {
        return Ok(false);
    }
    let (graph, descriptors) = auxiliary_descriptors(
        mol,
        element,
        root,
        options,
        &cip_mancude_atoms(mol),
        atropisomer_mode,
    )?;
    Ok(
        collect_auxiliary_occurrences_from_molecule(&mol, &descriptors, &graph)
            .iter()
            .any(|occurrence| {
                unranked.contains(&occurrence.key.element)
                    && !descriptors.aux_labels.contains_key(&occurrence.key)
            }),
    )
}

fn build_carrier_signatures(
    context: &LigandBuildContext<'_>,
    root: AtomIndex,
    carriers: &[StereoCarrier],
) -> RankingResult<Vec<(StereoCarrier, LigandSignature)>> {
    carriers
        .iter()
        .copied()
        .map(|carrier| {
            carrier_signature(context, carrier, root).map(|signature| (carrier, signature))
        })
        .collect::<RankingResult<Vec<_>>>()
}

pub(super) fn rank_carrier_signatures(
    element: StereoElementId,
    signatures: &[(StereoCarrier, LigandSignature)],
    rule6_reference: Option<AtomIndex>,
) -> CipResult<RankedCarriers> {
    let mut pseudo_asymmetric_pair_count = 0usize;
    for left in 0..signatures.len() {
        for right in (left + 1)..signatures.len() {
            let comparison = signatures[left]
                .1
                .compare_with_rule6_reference(&signatures[right].1, rule6_reference);
            if comparison.ordering == Ordering::Equal {
                return Err(CipAssignmentFailure::UnresolvedPriority { element });
            }
            if comparison.pseudo_asymmetric {
                pseudo_asymmetric_pair_count += 1;
            }
        }
    }
    // Sorting only needs an order of carriers, not copies of their expanded
    // ligand trees (each can contain up to max_nodes nodes).
    let mut signatures = signatures.iter().collect::<Vec<_>>();
    signatures.sort_by(|left, right| {
        right
            .1
            .compare_with_rule6_reference(&left.1, rule6_reference)
            .ordering
    });
    Ok(RankedCarriers {
        carriers: signatures
            .into_iter()
            .map(|(carrier, _)| *carrier)
            .collect(),
        pseudo_asymmetric_ordering: pseudo_asymmetric_pair_count == 1,
    })
}

pub(super) fn rank_tetrahedral_signatures_with_rule6(
    element: StereoElementId,
    signatures: &[(StereoCarrier, LigandSignature)],
) -> CipResult<RankedCarriers> {
    let groups = grouped_signature_indices(signatures);
    match groups.len() {
        2 => {
            let Some(reference_index) = groups.iter().flatten().copied().nth(1) else {
                return Err(CipAssignmentFailure::UnresolvedPriority { element });
            };
            let Some(reference) = carrier_rule6_atom(signatures[reference_index].0) else {
                return Err(CipAssignmentFailure::UnresolvedPriority { element });
            };
            let ranked = rank_carrier_signatures(element, signatures, Some(reference))?;
            reject_rule6_parity_unstable_references(element, signatures, &ranked)?;
            Ok(ranked)
        }
        1 => rank_s4_tetrahedral_signatures_with_rule6(element, signatures, &groups[0]),
        _ => Err(CipAssignmentFailure::UnresolvedPriority { element }),
    }
}

fn rank_s4_tetrahedral_signatures_with_rule6(
    element: StereoElementId,
    signatures: &[(StereoCarrier, LigandSignature)],
    group: &[usize],
) -> CipResult<RankedCarriers> {
    let mut stable_ranking: Option<RankedCarriers> = None;
    for index in group {
        let Some(reference) = carrier_rule6_atom(signatures[*index].0) else {
            continue;
        };
        let ranking = match rank_carrier_signatures(element, signatures, Some(reference)) {
            Ok(ranking) => ranking,
            Err(CipAssignmentFailure::UnresolvedPriority { .. }) => continue,
            Err(issue) => return Err(issue),
        };
        if let Some(stable) = &stable_ranking {
            if carrier_permutation_is_odd(&stable.carriers, &ranking.carriers).unwrap_or(true) {
                return Err(CipAssignmentFailure::UnresolvedPriority { element });
            }
        } else {
            stable_ranking = Some(ranking);
        }
    }
    stable_ranking.ok_or(CipAssignmentFailure::UnresolvedPriority { element })
}

fn reject_rule6_parity_unstable_references(
    element: StereoElementId,
    signatures: &[(StereoCarrier, LigandSignature)],
    stable: &RankedCarriers,
) -> CipResult<()> {
    for (carrier, _) in signatures {
        let Some(reference) = carrier_rule6_atom(*carrier) else {
            continue;
        };
        let ranking = match rank_carrier_signatures(element, signatures, Some(reference)) {
            Ok(ranking) => ranking,
            Err(CipAssignmentFailure::UnresolvedPriority { .. }) => continue,
            Err(issue) => return Err(issue),
        };
        if carrier_permutation_is_odd(&stable.carriers, &ranking.carriers).unwrap_or(true) {
            return Err(CipAssignmentFailure::UnresolvedPriority { element });
        }
    }
    Ok(())
}

fn grouped_signature_indices(signatures: &[(StereoCarrier, LigandSignature)]) -> Vec<Vec<usize>> {
    let mut indices = (0..signatures.len()).collect::<Vec<_>>();
    indices.sort_by(|left, right| signatures[*right].1.compare(&signatures[*left].1));
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for index in indices {
        if let Some(last) = groups.last_mut() {
            if signatures[last[0]].1.compare(&signatures[index].1) == Ordering::Equal {
                last.push(index);
                continue;
            }
        }
        groups.push(vec![index]);
    }
    groups
}

fn carrier_rule6_atom(carrier: StereoCarrier) -> Option<AtomIndex> {
    match carrier {
        StereoCarrier::Atom(atom) => Some(atom),
        StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => None,
    }
}

fn carrier_permutation_is_odd(left: &[StereoCarrier], right: &[StereoCarrier]) -> Option<bool> {
    if left.len() != right.len() {
        return None;
    }
    let mut positions = Vec::with_capacity(left.len());
    for carrier in left {
        positions.push(right.iter().position(|candidate| candidate == carrier)?);
    }
    Some(!permutation_is_even(&positions))
}
