//! Represented stereochemistry, its validation, and stereo algorithms.
//!
//! The root holds the stereo elements and groups a
//! [`Topology`](crate::topology::Topology) represents and the issues their
//! one validator reports. [`cip`] assigns CIP descriptors, [`coordinates`]
//! infers stereo from coordinates and materializes it, and [`cleanup`]
//! detects stereogenic candidates and removes ineligible assertions.
//!
//! ```
//! use kekule::smiles;
//! use kekule::stereo::{cip, StereoDescriptor};
//!
//! // L-alanine.
//! let alanine = smiles::to_topology("C[C@H](N)C(=O)O")?;
//! assert_eq!(alanine.stereo_elements().count(), 1);
//!
//! let mut perception = kekule::perception::Perception::of(&alanine)?;
//! cip::assign_cip_descriptors(&alanine, &mut perception, Default::default())?;
//! let (center, _) = alanine.stereo_elements().next().unwrap();
//! let cip_state = perception.cip().expect("assigned");
//! assert_eq!(cip_state.cip_descriptor(center), Some(StereoDescriptor::S));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::algorithms::{StereoError, StereoSearchOptions};
pub use crate::molecule::ids::{StereoElementId, StereoGroupId};
pub use crate::molecule::stereo::{
    AlleneStereo, AxisOrientation, AxisStereo, CumulatedChain, CumulatedChainCenter,
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
    StereoElementKind, StereoGroup, StereoGroupKind, StereoValidationError, StereoViolation,
    TetrahedralOrientation, TetrahedralStereo,
};

/// CIP descriptor assignment and its installed perception state.
///
/// CIP descriptors remain opt-in derived state. Assignment requires known
/// implicit hydrogen counts: run valence perception first, or it reports
/// [`CipAssignmentFailure::UnknownHydrogenCount`](crate::stereo::cip::CipAssignmentFailure::UnknownHydrogenCount)
/// instead of ranking with
/// none.
pub mod cip {
    pub use crate::algorithms::{
        assign_cip_descriptors, assign_rankable_cip_descriptors, CipAssignment,
        CipAssignmentFailure, CipAssignmentOptions, CipAssignmentReport, CipSkipped,
        CipSkippedReason,
    };
    pub use crate::molecule::perception::CipPerception;
}

pub mod coordinates;
pub mod marks;

/// Stereogenic candidate detection and chemical cleanup of represented
/// stereo assertions.
pub mod cleanup {
    pub use crate::algorithms::{
        cleanup_stereo, detect_stereo_candidates, plan_stereo_cleanup, StereoCandidate,
        StereoCleanupReport, StereoDetectionOptions,
    };
}
