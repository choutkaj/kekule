//! Whether stored stereo still describes a stereo focus after an edit changed
//! the chemistry around it: the local candidate rules of perception, applied
//! to the assertion's own carriers.
use super::eligibility::{has_repeated_terminal_ligands, tetrahedral_carriers};
use super::perception::prepared;
use super::{double_bond_endpoint_carriers, double_bond_geometry_is_supported};
use crate::molecule::*;

/// The elements of `elements` that the local candidate rules no longer admit
/// in `mol`, a dense copy of an edited draft.
///
/// A tetrahedral element stays when its center's local carriers
/// ([`tetrahedral_carriers`]: ligand directions, at most one implicit
/// hydrogen, a lone pair where the center's element and environment make one
/// stereogenic) are exactly its carriers and no two of them are the same
/// terminal ligand. A center outside the tetrahedral model, with a bond
/// neither single nor double, stays when its implicit hydrogens match its
/// implicit-hydrogen carriers. A double-bond element stays when its bond is a
/// candidate before symmetry analysis (supported geometry, not aromatic, one
/// or two carriers at each endpoint, no repeated terminal ligand) and each
/// endpoint's carrier is one of that endpoint's carriers. Axes are left to
/// the reference checks of graph edits.
///
/// Without the default perception, as for a draft over its valence, an
/// element goes when its center or an endpoint is itself over its valence,
/// as a carbinol carbon whose C-O bond became double with its hydrogen kept,
/// or when its implicit-hydrogen carriers do not match the counts the valence
/// model gives the graph.
pub(crate) fn ineligible_stereo_elements(
    mol: &Molecule,
    elements: &[StereoElementId],
) -> Vec<StereoElementId> {
    let Ok(perceived) = prepared(mol) else {
        return elements
            .iter()
            .copied()
            .filter(|&id| {
                mol.stereo_element(id).is_some_and(|element| {
                    !foci_within_valence(mol, element) || !implicit_carriers_match(mol, element)
                })
            })
            .collect();
    };
    let mol = perceived.as_ref();
    elements
        .iter()
        .copied()
        .filter(|&id| {
            mol.stereo_element(id)
                .is_some_and(|element| !locally_eligible(mol, element))
        })
        .collect()
}

fn locally_eligible(mol: &Molecule, element: &StereoElement) -> bool {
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
        StereoElementKind::DoubleBond(stereo) => {
            let Some(bond) = mol.bond(stereo.bond) else {
                return false;
            };
            let aromatic = mol
                .perception()
                .aromaticity()
                .is_some_and(|aromaticity| aromaticity.bond_is_aromatic(stereo.bond));
            if aromatic || !double_bond_geometry_is_supported(mol, stereo.bond, bond) {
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
        StereoElementKind::Axis(_) => true,
    }
}

/// Whether the center or both endpoints of `element` are within the valence
/// model's rules, hydrogens included.
fn foci_within_valence(mol: &Molecule, element: &StereoElement) -> bool {
    let within = |atom: AtomId| {
        mol.atom(atom).is_some_and(|value| {
            crate::algorithms::rdkit_strict_inferred_hydrogen_count(mol, atom, value).is_some()
        })
    };
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => within(stereo.center),
        StereoElementKind::DoubleBond(stereo) => within(stereo.left) && within(stereo.right),
        StereoElementKind::Axis(_) => true,
    }
}

fn same_carriers(local: &[StereoCarrier], stored: &[StereoCarrier]) -> bool {
    local.len() == stored.len() && local.iter().all(|carrier| stored.contains(carrier))
}

/// Whether `center` has a bond that the tetrahedral model leaves out, as a
/// dative or triple bond.
fn outside_tetrahedral_model(mol: &Molecule, center: AtomId) -> bool {
    mol.incident_bonds(center).is_some_and(|mut bonds| {
        bonds.any(|(_, bond)| !matches!(bond.order, BondOrder::Single | BondOrder::Double))
    })
}

/// Whether the implicit-hydrogen carriers of `element` match the implicit
/// hydrogens of their atoms: as many carriers as hydrogens at a tetrahedral
/// center, exactly one hydrogen behind a double-bond endpoint's carrier.
fn implicit_carriers_match(mol: &Molecule, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let carried = stereo
                .carriers
                .iter()
                .filter(|carrier| **carrier == StereoCarrier::ImplicitHydrogen)
                .count();
            implicit_hydrogens(mol, stereo.center) == Some(carried)
        }
        StereoElementKind::DoubleBond(stereo) => [
            (stereo.left, stereo.left_carrier),
            (stereo.right, stereo.right_carrier),
        ]
        .into_iter()
        .all(|(endpoint, carrier)| {
            carrier != StereoCarrier::ImplicitHydrogen
                || implicit_hydrogens(mol, endpoint) == Some(1)
        }),
        StereoElementKind::Axis(_) => true,
    }
}

/// The implicit hydrogens of `atom`: installed, else its fixed count or the
/// valence model's inference on the graph.
fn implicit_hydrogens(mol: &Molecule, atom: AtomId) -> Option<usize> {
    mol.implicit_hydrogens(atom).or_else(|| {
        let value = mol.atom(atom)?;
        Some(match value.hydrogens {
            ImplicitHydrogens::Fixed(count) => usize::from(count),
            ImplicitHydrogens::Inferred => usize::from(
                crate::algorithms::rdkit_inferred_hydrogen_count(mol, atom, value),
            ),
        })
    })
}
