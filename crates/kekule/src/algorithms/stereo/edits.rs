//! Whether stored stereo still describes a stereo focus after an edit changed
//! the chemistry around it: the local candidate rules of perception, applied
//! to the assertion's own carriers, and the full symmetry analysis.
use super::eligibility::{
    has_repeated_terminal_ligands, tetrahedral_carriers, unclassified_tetrahedral_geometry,
};
use super::perception::{prepared, StereoSearchOptions};
use super::StereoCandidate;
use super::{
    axis_candidate, cumulene_candidate, double_bond_endpoint_carriers,
    double_bond_geometry_is_supported, stereogenic_axis_candidates,
};
use std::collections::BTreeMap;

use crate::molecule::*;
use crate::topology::Topology;

/// What the chemistry of a molecule makes of one stored stereo element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Standing {
    /// Its focus is a stereo focus with its carriers, or lies outside the
    /// models that could say otherwise.
    Stereogenic,
    /// Its focus is not a stereo focus: the local candidate rules refuse it
    /// with its carriers, or the full symmetry analysis proves it
    /// degenerate.
    Degenerate,
    /// Its implicit-hydrogen carriers do not match the hydrogens of their
    /// atoms, so the molecule cannot hold it.
    Unrepresentable,
    /// A focus atom is in no valence state its element and charge allow, as
    /// in the middle of a conversion.
    OutsideValence,
    /// The valence of the molecule cannot be perceived, though the focus
    /// atoms are within their allowed valences, so its chemistry says
    /// nothing yet.
    Undecided,
}

/// The standing of each element of `elements` in `mol`, a dense copy of a
/// draft, in the same order.
///
/// An element is [`Standing::Unrepresentable`] when its implicit-hydrogen
/// carriers do not match their atoms' implicit hydrogens, else
/// [`Standing::OutsideValence`] when a focus atom is outside its allowed
/// valences, else [`Standing::Undecided`] when the valence of its molecule
/// cannot be perceived. Otherwise it is
/// [`Standing::Degenerate`] when the local candidate rules no longer admit it
/// with its own carriers: a tetrahedral element needs its center's local
/// carriers ([`tetrahedral_carriers`]: ligand directions, at most one
/// implicit hydrogen, a lone pair where the center's element and
/// environment make one stereogenic) to be exactly its carriers, no two of
/// them the same terminal ligand, or, at a center outside the tetrahedral
/// model with a bond neither single nor double, implicit hydrogens that
/// match its carriers; a double-bond element needs its bond to be a
/// candidate before symmetry analysis (supported geometry, not aromatic, one
/// or two carriers at each endpoint, no repeated terminal ligand) and each
/// endpoint's carrier among that endpoint's carriers; an axis needs its bond
/// to be an axis candidate ([`axis_candidate`]: single, both ends trigonal
/// with two atom substituents) holding its carriers, no end bearing two
/// identical terminal ligands. It is degenerate too when the full symmetry
/// analysis ([`super::detect_stereo_candidates`], and for an axis the same
/// analysis with the axis as a candidate) finds its focus degenerate.
/// Centers outside the tetrahedral model and elements whose analysis exceeds
/// its default bounds are [`Standing::Stereogenic`].
///
/// Each molecule is judged on its own, so a molecule whose valence cannot be
/// perceived leaves the elements of the others decided.
pub(crate) fn stereo_standing(mol: &Topology, elements: &[StereoElementId]) -> Vec<Standing> {
    if mol.molecule_count() <= 1 {
        return molecule_standing(mol, elements);
    }
    let mut standing = vec![Standing::Undecided; elements.len()];
    let mut by_molecule = BTreeMap::<usize, Vec<usize>>::new();
    for (position, &id) in elements.iter().enumerate() {
        let Some(element) = mol.stereo_element(id) else {
            continue;
        };
        let atom = match element.kind.focus() {
            StereoFocus::Atom(atom) => atom,
            StereoFocus::Bond(bond) => mol.bond(bond).expect("a live focus bond").a(),
        };
        let molecule = mol.molecule_of(atom).expect("a live focus atom").index();
        by_molecule.entry(molecule).or_default().push(position);
    }
    for (molecule, positions) in by_molecule {
        let (copy, map) = mol
            .molecule(molecule)
            .expect("a molecule of the topology")
            .to_topology();
        let by_focus = copy
            .stereo_elements()
            .map(|(id, element)| (element.kind.focus(), id))
            .collect::<BTreeMap<_, _>>();
        let local = positions
            .iter()
            .map(|&position| {
                let element = mol
                    .stereo_element(elements[position])
                    .expect("a live element");
                let focus = match element.kind.focus() {
                    StereoFocus::Atom(atom) => StereoFocus::Atom(map.atom(atom).expect("kept")),
                    StereoFocus::Bond(bond) => StereoFocus::Bond(map.bond(bond).expect("kept")),
                };
                by_focus[&focus]
            })
            .collect::<Vec<_>>();
        for (&position, value) in positions.iter().zip(molecule_standing(&copy, &local)) {
            standing[position] = value;
        }
    }
    standing
}

/// [`stereo_standing`] within one molecule.
fn molecule_standing(mol: &Topology, elements: &[StereoElementId]) -> Vec<Standing> {
    let mut standing = elements
        .iter()
        .map(|&id| match mol.stereo_element(id) {
            Some(element) if !implicit_carriers_match(mol, element) => Standing::Unrepresentable,
            Some(_) => Standing::Stereogenic,
            None => Standing::Undecided,
        })
        .collect::<Vec<_>>();
    let Ok(perceived) = prepared(mol) else {
        // Valence that cannot be perceived decides nothing, unless a focus
        // atom is the one outside its allowed valences.
        for (value, &id) in standing.iter_mut().zip(elements) {
            if *value == Standing::Stereogenic {
                let element = mol.stereo_element(id).expect("a live element");
                *value = if foci_within_valence(mol, element) {
                    Standing::Undecided
                } else {
                    Standing::OutsideValence
                };
            }
        }
        return standing;
    };
    let perceived = perceived.as_ref();
    let mut analyzed = Vec::new();
    for (index, &id) in elements.iter().enumerate() {
        if standing[index] != Standing::Stereogenic {
            continue;
        }
        let element = perceived.stereo_element(id).expect("a live element");
        standing[index] = if !foci_within_valence(perceived, element) {
            Standing::OutsideValence
        } else if !locally_eligible(perceived, element) {
            Standing::Degenerate
        } else {
            if symmetry_classifies(perceived, element) {
                analyzed.push(index);
            }
            Standing::Stereogenic
        };
    }
    if analyzed.is_empty() {
        return standing;
    }
    // The symmetry analysis needs valid stereo, so it runs without the
    // elements the molecule cannot hold.
    let unrepresentable = elements
        .iter()
        .zip(&standing)
        .filter_map(|(&id, value)| (*value == Standing::Unrepresentable).then_some(id))
        .collect::<Vec<_>>();
    let held;
    let analyzed_mol = if unrepresentable.is_empty() {
        perceived
    } else {
        let mut editor = perceived.edit();
        for &id in &unrepresentable {
            editor
                .remove_stereo_element(id)
                .expect("a live stereo element");
        }
        // Only stereo goes, so atom and bond IDs stay.
        held = editor.snapshot().0;
        &held
    };
    let Ok(candidates) =
        super::detect_stereo_candidates(analyzed_mol, StereoSearchOptions::default())
    else {
        return standing;
    };
    // The analysis holds a stored axis's frame fixed, so each axis is
    // analyzed without its own element; other axes stay fixed.
    let mut axes = Vec::new();
    for &index in &analyzed {
        let id = elements[index];
        let Some(StereoElementKind::Axis(stereo)) =
            analyzed_mol.stereo_element(id).map(|element| &element.kind)
        else {
            continue;
        };
        let Some(candidate) = axis_candidate(analyzed_mol, stereo.axis) else {
            continue;
        };
        let mut editor = analyzed_mol.edit();
        editor
            .remove_stereo_element(id)
            .expect("a live stereo element");
        // Only stereo goes, so atom and bond IDs stay.
        let without = editor.snapshot().0;
        match stereogenic_axis_candidates(&without, vec![candidate], StereoSearchOptions::default())
        {
            Ok(kept) if kept.is_empty() => {}
            // Kept, or beyond the analysis's bounds.
            _ => axes.push(stereo.axis),
        }
    }
    for index in analyzed {
        let element = perceived
            .stereo_element(elements[index])
            .expect("a live element");
        if let StereoElementKind::Axis(stereo) = &element.kind {
            if !axes.contains(&stereo.axis) {
                standing[index] = Standing::Degenerate;
            }
            continue;
        }
        let found = candidates
            .iter()
            .any(|candidate| match (&element.kind, candidate) {
                (
                    StereoElementKind::Tetrahedral(stereo),
                    StereoCandidate::Tetrahedral { center, .. },
                ) => *center == stereo.center,
                (
                    StereoElementKind::DoubleBond(stereo),
                    StereoCandidate::DoubleBond { bond, .. },
                ) => *bond == stereo.bond,
                (StereoElementKind::Allene(stereo), StereoCandidate::Allene { center, .. }) => {
                    *center == stereo.center
                }
                _ => false,
            });
        if !found {
            standing[index] = Standing::Degenerate;
        }
    }
    standing
}

/// Whether the symmetry analysis classifies `element`: a tetrahedral element
/// inside its model, a double-bond, an allene or an axis element.
fn symmetry_classifies(mol: &Topology, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            !unclassified_tetrahedral_geometry(mol, stereo.center)
                && tetrahedral_carriers(mol, stereo.center).is_some()
        }
        StereoElementKind::DoubleBond(_)
        | StereoElementKind::Allene(_)
        | StereoElementKind::Axis(_) => true,
    }
}

/// Whether a cumulated chain through `bond` is a cumulene candidate whose
/// ends are `ends` and whose carriers include `carriers`.
fn cumulene_eligible(
    mol: &Topology,
    bond: Option<BondIndex>,
    ends: [AtomIndex; 2],
    carriers: [StereoCarrier; 2],
) -> bool {
    let Some(chain) = bond.and_then(|bond| mol.cumulated_chain(bond)) else {
        return false;
    };
    let (left_carriers, right_carriers, left, right) = match cumulene_candidate(mol, &chain) {
        Some(StereoCandidate::DoubleBond {
            left,
            right,
            left_carriers,
            right_carriers,
            ..
        })
        | Some(StereoCandidate::Allene {
            left,
            right,
            left_carriers,
            right_carriers,
            ..
        }) => (left_carriers, right_carriers, left, right),
        _ => return false,
    };
    let (left_carriers, right_carriers) = if [left, right] == ends {
        (left_carriers, right_carriers)
    } else if [right, left] == ends {
        (right_carriers, left_carriers)
    } else {
        return false;
    };
    left_carriers.contains(&carriers[0]) && right_carriers.contains(&carriers[1])
}

fn locally_eligible(mol: &Topology, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => match tetrahedral_carriers(mol, stereo.center) {
            Some(carriers) => {
                same_carriers(&carriers, &stereo.carriers)
                    && !has_repeated_terminal_ligands(mol, stereo.center, &carriers)
            }
            None => {
                outside_tetrahedral_model(mol, stereo.center)
                    && implicit_carriers_match(mol, element)
            }
        },
        StereoElementKind::Allene(stereo) => cumulene_eligible(
            mol,
            mol.incident_bonds(stereo.center)
                .and_then(|mut bonds| bonds.next())
                .map(|(bond, _)| bond),
            [stereo.left, stereo.right],
            [stereo.left_carrier, stereo.right_carrier],
        ),
        StereoElementKind::DoubleBond(stereo) => {
            let Some(bond) = mol.bond(stereo.bond) else {
                return false;
            };
            if !bond.connects(stereo.left, stereo.right) {
                return cumulene_eligible(
                    mol,
                    Some(stereo.bond),
                    [stereo.left, stereo.right],
                    [stereo.left_carrier, stereo.right_carrier],
                );
            }
            let aromatic = mol
                .perception()
                .aromaticity()
                .is_some_and(|aromaticity| aromaticity.bond_is_aromatic(stereo.bond));
            if aromatic || !double_bond_geometry_is_supported(mol.graph(), stereo.bond, bond) {
                return false;
            }
            [
                (stereo.left, stereo.right, stereo.left_carrier),
                (stereo.right, stereo.left, stereo.right_carrier),
            ]
            .into_iter()
            .all(|(endpoint, other, carrier)| {
                let carriers = double_bond_endpoint_carriers(mol, endpoint, other, stereo.bond);
                (1..=2).contains(&carriers.len())
                    && carriers.contains(&carrier)
                    && !has_repeated_terminal_ligands(mol, endpoint, &carriers)
            })
        }
        StereoElementKind::Axis(stereo) => {
            let Some(StereoCandidate::DoubleBond {
                left,
                right,
                left_carriers,
                right_carriers,
                ..
            }) = axis_candidate(mol, stereo.axis)
            else {
                return false;
            };
            stereo
                .carriers
                .iter()
                .all(|carrier| left_carriers.contains(carrier) || right_carriers.contains(carrier))
                && !has_repeated_terminal_ligands(mol, left, &left_carriers)
                && !has_repeated_terminal_ligands(mol, right, &right_carriers)
        }
    }
}

/// Whether the center and both endpoints of `element` are in a valence
/// state their element and charge allow, hydrogens included, or carry
/// radical electrons.
fn foci_within_valence(mol: &Topology, element: &StereoElement) -> bool {
    let within = |atom: AtomIndex| {
        let Some(value) = mol.atom(atom) else {
            return false;
        };
        let Some(allowed) = crate::molecule::valence_model::allowed_valences(value) else {
            return true;
        };
        let valence = crate::molecule::valence_model::explicit_valence(mol.graph(), atom)
            + implicit_hydrogens(mol, atom).unwrap_or(0);
        value.radical.is_some()
            || allowed
                .iter()
                .any(|&allowed| usize::from(allowed) == valence)
    };
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => within(stereo.center),
        StereoElementKind::DoubleBond(stereo) => within(stereo.left) && within(stereo.right),
        StereoElementKind::Allene(stereo) => {
            within(stereo.left) && within(stereo.center) && within(stereo.right)
        }
        StereoElementKind::Axis(_) => true,
    }
}

fn same_carriers(local: &[StereoCarrier], stored: &[StereoCarrier]) -> bool {
    local.len() == stored.len() && local.iter().all(|carrier| stored.contains(carrier))
}

/// Whether `center` has a bond that the tetrahedral model leaves out, as a
/// dative or triple bond.
fn outside_tetrahedral_model(mol: &Topology, center: AtomIndex) -> bool {
    mol.incident_bonds(center).is_some_and(|mut bonds| {
        bonds.any(|(_, bond)| !matches!(bond.order, BondOrder::Single | BondOrder::Double))
    })
}

/// Whether the implicit-hydrogen carriers of `element` match the implicit
/// hydrogens of their atoms: as many carriers as hydrogens at a tetrahedral
/// center, exactly one hydrogen behind a double-bond endpoint's carrier.
fn implicit_carriers_match(mol: &Topology, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let carried = stereo
                .carriers
                .iter()
                .filter(|carrier| **carrier == StereoCarrier::ImplicitHydrogen)
                .count();
            implicit_hydrogens(mol, stereo.center) == Some(carried)
        }
        StereoElementKind::DoubleBond(DoubleBondStereo {
            left,
            right,
            left_carrier,
            right_carrier,
            ..
        })
        | StereoElementKind::Allene(AlleneStereo {
            left,
            right,
            left_carrier,
            right_carrier,
            ..
        }) => [(*left, *left_carrier), (*right, *right_carrier)]
            .into_iter()
            .all(|(endpoint, carrier)| {
                carrier != StereoCarrier::ImplicitHydrogen
                    || implicit_hydrogens(mol, endpoint) == Some(1)
            }),
        StereoElementKind::Axis(_) => true,
    }
}

/// The carrier `element`'s center traded, as `(had, holds)`, when it has
/// `implicit_hydrogens` implicit hydrogens now: an implicit
/// hydrogen it gained where it had a lone pair carrier stands there, as a
/// new bond at a lone pair does, and a lone pair stands where the implicit
/// hydrogen it lost was. `None` when its implicit-hydrogen carriers match or
/// no such trade makes them match.
pub(crate) fn traded_carrier(
    element: &StereoElement,
    implicit_hydrogens: usize,
) -> Option<(StereoCarrier, StereoCarrier)> {
    let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
        return None;
    };
    let count = |carrier: StereoCarrier| {
        stereo
            .carriers
            .iter()
            .filter(|held| **held == carrier)
            .count()
    };
    let hydrogens = count(StereoCarrier::ImplicitHydrogen);
    let lone_pairs = count(StereoCarrier::ImplicitLonePair);
    match (implicit_hydrogens, hydrogens, lone_pairs) {
        (1, 0, 1) => Some((
            StereoCarrier::ImplicitLonePair,
            StereoCarrier::ImplicitHydrogen,
        )),
        (0, 1, 0) => Some((
            StereoCarrier::ImplicitHydrogen,
            StereoCarrier::ImplicitLonePair,
        )),
        _ => None,
    }
}

/// The implicit hydrogens of `atom`: installed, else its fixed count or the
/// valence model's inference on the graph.
fn implicit_hydrogens(mol: &Topology, atom: AtomIndex) -> Option<usize> {
    mol.implicit_hydrogens(atom).or_else(|| {
        let value = mol.atom(atom)?;
        Some(match value.hydrogens {
            ImplicitHydrogens::Fixed(count) => usize::from(count),
            ImplicitHydrogens::Inferred => usize::from(
                crate::molecule::valence_model::rdkit_inferred_hydrogen_count(
                    mol.graph(),
                    atom,
                    value,
                ),
            ),
        })
    })
}
