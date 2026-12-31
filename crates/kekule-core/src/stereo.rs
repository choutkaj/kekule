//! Represented stereochemistry, its validation, and stereo algorithms.
//!
//! The root holds the stereo elements and groups a
//! [`Topology`](crate::topology::Topology) represents and the issues their
//! one validator reports. The stereo algorithms are `kekule-chem`'s:
//! `kekule::stereo::cip` assigns CIP descriptors, `kekule::stereo::coordinates`
//! infers stereo from coordinates and materializes it, and
//! `kekule::stereo::cleanup` detects stereogenic candidates and removes
//! ineligible assertions.
//!
//! ```
//! use kekule::smiles;
//! use kekule::stereo::{cip, StereoDescriptor};
//!
//! // L-alanine.
//! let alanine = smiles::read("C[C@H](N)C(=O)O", &Default::default())?.topology;
//! assert_eq!(alanine.stereo_elements().count(), 1);
//!
//! let mut perception = kekule::perception::Perception::of(&alanine)?;
//! cip::assign_cip_descriptors(&alanine, &mut perception, Default::default())?;
//! let (center, _) = alanine.stereo_elements().next().unwrap();
//! let cip_state = perception.cip().expect("assigned");
//! assert_eq!(cip_state.cip_descriptor(center), Some(StereoDescriptor::S));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod ids;
mod represented;

pub use ids::{StereoElementId, StereoGroupId};
pub use represented::{
    has_allene_stereo, has_axis_stereo, has_double_bond_stereo, has_tetrahedral_stereo,
    AlleneStereo, AxisOrientation, AxisStereo, CumulatedChain, CumulatedChainCenter,
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
    StereoElementKind, StereoFocus, StereoGroup, StereoGroupKind, StereoViolation,
    TetrahedralOrientation, TetrahedralStereo,
};
