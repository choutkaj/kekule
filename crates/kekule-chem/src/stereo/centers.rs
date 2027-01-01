//! [`stereocenters`]: every tetrahedral stereocenter, assigned or not.

use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use crate::stereo::cip::assign_rankable_cip_descriptors;
use crate::stereo::cleanup::{
    detect_stereo_candidates_with, StereoCandidate, StereoDetectionOptions,
};
use kekule_core::stereo::{StereoDescriptor, StereoElementKind};
use kekule_core::topology::{AtomIndex, Topology};
use std::collections::BTreeMap;

/// One tetrahedral stereocenter of a topology, from [`stereocenters`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Stereocenter {
    /// The center atom.
    pub atom: AtomIndex,
    /// Whether the topology states the center's configuration.
    pub specified: bool,
    /// The CIP descriptor of a specified center (`R`, `S`, `r`, or `s`),
    /// or `None` for a center whose configuration is not stated or cannot
    /// be ranked.
    pub descriptor: Option<StereoDescriptor>,
}

/// Every tetrahedral stereocenter of `topology` in atom order: the atoms
/// stereo perception finds stereogenic, whether or not their configuration
/// is stated, with the CIP descriptor of each stated one. A stated center
/// that perception does not find stereogenic is listed too, as its
/// assertion stands.
///
/// ```
/// use kekule::stereo::{stereocenters, StereoDescriptor};
///
/// // One stated center (S) and one left open.
/// let topology = kekule::smiles::read("C[C@H](N)C(F)CCl")?;
/// let centers = stereocenters(&topology)?;
/// assert_eq!(centers.len(), 2);
/// assert_eq!(centers[0].descriptor, Some(StereoDescriptor::S));
/// assert!(!centers[1].specified && centers[1].descriptor.is_none());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of
/// [`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates),
/// of [`Perception::perceive`], and of
/// [`assign_rankable_cip_descriptors`].
pub fn stereocenters(topology: &Topology) -> Result<Vec<Stereocenter>, ChemistryError> {
    let mut perception = Perception::perceive(topology)?;
    let candidates = detect_stereo_candidates_with(
        topology,
        &StereoDetectionOptions {
            perception: Some(&perception),
            ..StereoDetectionOptions::default()
        },
    )?;
    let mut centers = BTreeMap::new();
    for candidate in candidates {
        if let StereoCandidate::Tetrahedral { center, .. } = candidate {
            centers.insert(
                center,
                Stereocenter {
                    atom: center,
                    specified: false,
                    descriptor: None,
                },
            );
        }
    }
    let report = assign_rankable_cip_descriptors(topology, &mut perception)?;
    let descriptors = report
        .assigned
        .iter()
        .map(|assignment| (assignment.element, assignment.descriptor))
        .collect::<BTreeMap<_, _>>();
    for (id, element) in topology.stereo_elements() {
        let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
            continue;
        };
        if stereo.orientation.is_none() {
            continue;
        }
        centers.insert(
            stereo.center,
            Stereocenter {
                atom: stereo.center,
                specified: true,
                descriptor: descriptors.get(&id).copied(),
            },
        );
    }
    Ok(centers.into_values().collect())
}
