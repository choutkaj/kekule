//! The canonical labeling of a molecule as SMILES writes it: its atoms,
//! bonds and stereo projected onto the labeling graph of
//! [`crate::algorithms`], which resolves SMILES traversal ties.

use super::*;
use crate::descriptors::{canonical_labels, dense_ranks, LabelStereo, LabelingGraph};
use crate::perception::Perceived;
use kekule_core::stereo::AxisOrientation;
use kekule_core::stereo::DoubleBondOrientation;
use kekule_core::stereo::StereoCarrier;
use kekule_core::stereo::StereoElementKind;
use kekule_core::stereo::StereoGroupKind;
use kekule_core::stereo::TetrahedralOrientation;

/// Maximum search states of complete canonical SMILES labeling.
const MAX_CANONICAL_SEARCH_STATES: usize = 100_000;
/// Maximum atom, edge and twin visits of canonical SMILES refinement.
const MAX_CANONICAL_REFINEMENT_WORK: usize = 50_000_000;

pub(super) struct CanonicalOrder {
    // Writer priorities are ordered initial classes, not chemical symmetries.
    initial_classes: Vec<u32>,
    labels: Vec<usize>,
}

impl CanonicalOrder {
    pub(super) fn new(
        molecule: Perceived<'_>,
        style: CanonicalAtomStyle,
    ) -> Result<Self, FormatError> {
        Self::with_limits(
            molecule,
            style,
            MAX_CANONICAL_SEARCH_STATES,
            MAX_CANONICAL_REFINEMENT_WORK,
        )
    }

    fn with_limits(
        molecule: Perceived<'_>,
        style: CanonicalAtomStyle,
        max_states: usize,
        max_work: usize,
    ) -> Result<Self, FormatError> {
        let atoms = molecule.atom_indices().collect::<Vec<_>>();
        let slots = molecule.atom_count();
        let mut dense = vec![usize::MAX; slots];
        for (index, atom) in atoms.iter().enumerate() {
            dense[atom.index()] = index;
        }
        let keys = atoms
            .iter()
            .map(|atom| {
                (
                    writer_atom_priority(molecule, *atom),
                    molecule
                        .atom(*atom)
                        .expect("canonical atom is live")
                        .radical()
                        .map(|radical| (radical.electron_count(), radical.spin_multiplicity())),
                    canonical_smiles_atom_for_sort(molecule, *atom, style),
                )
            })
            .collect::<Vec<_>>();
        let initial = dense_ranks(&keys);
        let mut initial_classes = vec![u32::MAX; slots];
        for (atom, color) in atoms.iter().zip(&initial) {
            initial_classes[atom.index()] = *color as u32;
        }
        let adjacency = atoms
            .iter()
            .map(|atom| {
                let mut neighbors = smiles_incident_bonds_for_style(molecule, *atom, style)?
                    .into_iter()
                    .map(|(_, order, other)| (dense[other.index()], order.code()))
                    .collect::<Vec<_>>();
                neighbors.sort_unstable();
                Ok(neighbors)
            })
            .collect::<Result<Vec<_>, FormatError>>()?;
        let element_indices: BTreeMap<_, _> = molecule
            .stereo_elements()
            .enumerate()
            .map(|(i, (id, _))| (id, i))
            .collect();
        let mut groups: Vec<_> = molecule
            .stereo_groups()
            .filter(|(_, group)| group.kind != StereoGroupKind::Absolute)
            .map(|(_, group)| {
                (
                    group.kind,
                    group.members.iter().map(|id| element_indices[id]).collect(),
                )
            })
            .collect();
        // Match the emitted projection: CX has one absolute set, and `r`
        // requires explicit shielding of otherwise ungrouped tetrahedra.
        let relative = groups
            .iter()
            .any(|(kind, _)| *kind == StereoGroupKind::Relative);
        let absolute: Vec<_> = molecule
            .stereo_elements()
            .filter_map(|(id, element)| {
                let is_absolute = element.group().is_some_and(|g| {
                    molecule
                        .stereo_group(g)
                        .expect("a stereo element's group is in its molecule")
                        .kind
                        == StereoGroupKind::Absolute
                });
                (is_absolute
                    || (relative
                        && element.group().is_none()
                        && matches!(
                            &element.kind,
                            StereoElementKind::Tetrahedral(_) | StereoElementKind::Allene(_)
                        )))
                .then_some(element_indices[&id])
            })
            .collect();
        if !absolute.is_empty() {
            groups.push((StereoGroupKind::Absolute, absolute));
        }
        let stereo = molecule
            .stereo_elements()
            .map(|(_, element)| {
                let carrier = |c| match c {
                    StereoCarrier::Atom(a) => dense[a.index()],
                    StereoCarrier::ImplicitHydrogen => atoms.len(),
                    StereoCarrier::ImplicitLonePair => atoms.len() + 1,
                };
                match &element.kind {
                    StereoElementKind::Tetrahedral(value) => LabelStereo::Tetrahedral {
                        center: dense[value.center.index()],
                        carriers: value.carriers.iter().copied().map(carrier).collect(),
                        clockwise: value.orientation == Some(TetrahedralOrientation::Clockwise),
                    },
                    StereoElementKind::DoubleBond(value) => LabelStereo::DoubleBond {
                        left: dense[value.left.index()],
                        right: dense[value.right.index()],
                        left_carrier: carrier(value.left_carrier),
                        right_carrier: carrier(value.right_carrier),
                        together: value.orientation == Some(DoubleBondOrientation::Together),
                    },
                    StereoElementKind::Allene(value) => LabelStereo::Allene {
                        center: dense[value.center.index()],
                        left: dense[value.left.index()],
                        right: dense[value.right.index()],
                        left_carrier: carrier(value.left_carrier),
                        right_carrier: carrier(value.right_carrier),
                        clockwise: value.orientation == Some(AxisOrientation::Clockwise),
                    },
                    StereoElementKind::Axis(_) => {
                        unreachable!("unsupported SMILES geometry is rejected before labeling")
                    }
                }
            })
            .collect();
        let stereo_atoms = atoms
            .iter()
            .map(|atom| {
                molecule
                    .stereo_elements()
                    .any(|(_, element)| element.references_atom(*atom))
            })
            .collect();
        let graph = LabelingGraph {
            adjacency,
            stereo,
            groups,
            stereo_atoms,
            initial,
        };
        let order = canonical_labels(graph, max_states, max_work).map_err(|limit| {
            SMILES_WRITE.resource_limit("Canonical labeling of the molecule", limit)
        })?;
        let mut labels = vec![usize::MAX; slots];
        for (label, index) in order.into_iter().enumerate() {
            labels[atoms[index].index()] = label;
        }
        Ok(Self {
            initial_classes,
            labels,
        })
    }

    pub(super) fn rank(&self, atom: AtomIndex) -> (u32, usize) {
        (
            self.initial_classes[atom.index()],
            self.labels[atom.index()],
        )
    }
}

/// Writer-local priorities follow RDKit's map/degree/element/isotope/H/charge
/// ordering. Keep this separate from the public symmetry-class algorithm: the
/// writer orders classes, while canonical labeling still proves all remaining
/// ties using the complete adjacency/stereo certificate. This is not a claim of
/// exact RDKit stereo ranking or tie-breaking compatibility.
fn writer_atom_priority(
    molecule: Perceived<'_>,
    id: AtomIndex,
) -> (u32, usize, u8, u16, usize, u32) {
    let atom = molecule.atom(id).expect("canonical atom is live");
    (
        atom.atom_map().map_or(0, std::num::NonZero::get),
        molecule
            .incident_bonds(id)
            .expect("canonical atom is live")
            .count(),
        atom.element().atomic_number(),
        atom.isotope().map_or(0, std::num::NonZero::get),
        molecule.implicit_hydrogens(id).unwrap_or(0),
        // RDKit compares formal charge through an unsigned 32-bit value.
        // Sign-extend before conversion so negative charges follow neutral
        // and positive atoms while retaining their order among themselves.
        i32::from(atom.formal_charge()) as u32,
    )
}

#[cfg(test)]
mod tests;
