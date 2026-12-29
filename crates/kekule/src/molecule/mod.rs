//! Atoms, bonds, elements, and the represented and perceived chemistry they
//! carry.
//!
//! An [`Atom`] holds element, isotope, formal charge, [`AtomRadical`],
//! [`ImplicitHydrogens`], and atom map; a [`Bond`] joins two atoms with a
//! localized [`BondOrder`]. A [`Topology`](crate::topology::Topology) stores
//! them in flat columns addressed by
//! [`AtomIndex`](crate::topology::AtomIndex) and
//! [`BondIndex`](crate::topology::BondIndex), and its connected components
//! are [`Topology`](crate::topology::Topology) views. [`Element`] provides
//! element identity and reference data, including van der Waals radii
//! selected by [`VanDerWaalsRadiusSource`]; unknown symbols and atomic
//! numbers are reported as [`ElementError`].
//!
//! ```
//! use kekule::molecule::{BondOrder, Element};
//! use kekule::topology::{AtomIndex, BondIndex};
//!
//! let phenol = kekule::smiles::to_topology("Oc1ccccc1")?;
//! assert_eq!(phenol.atom_count(), 7);
//! assert_eq!(phenol.atom(AtomIndex::new(0)).unwrap().element(), Element::O);
//! assert_eq!(phenol.bond(BondIndex::new(0)).unwrap().order(), BondOrder::Single);
//! // Aromaticity is perceived state, not a represented bond order.
//! assert_eq!(phenol.atom_is_aromatic(AtomIndex::new(1)), None);
//! let phenol = phenol.perceived()?;
//! assert_eq!(phenol.atom_is_aromatic(AtomIndex::new(1)), Some(true));
//! assert_eq!(phenol.implicit_hydrogens(AtomIndex::new(0)), Some(1));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod atom_bond;
pub(crate) mod delocalization;
mod element;
mod element_reference;
pub(crate) mod error;
pub(crate) mod ids;
pub(crate) mod perception;
pub(crate) mod stereo;
pub(crate) mod valence_model;

pub use atom_bond::{Atom, AtomRadical, Bond, BondOrder, ImplicitHydrogens};
pub(crate) use delocalization::{
    ConjugationModel, ConjugationPerception, ResonanceGroup, ResonanceModel, ResonancePerception,
};
pub use element::{Element, ElementError};
pub use element_reference::VanDerWaalsRadiusSource;
pub(crate) use error::UnknownHydrogenCount;
pub(crate) use ids::{StereoElementId, StereoGroupId};
pub(crate) use perception::{
    AromaticityModel, AromaticityPerception, Ring, RingBasisModel, RingBasisState, RingMembership,
    RingPerception, RingSet, ValenceModel, ValencePerception, ValenceValidation,
};
pub(crate) use perception::{
    CipPerception, Perception, PerceptionError, PerceptionErrorKind, PerceptionSection,
    PerceptionStep,
};
pub(crate) use crate::topology::graph::{DraftGraph, Graph, SlotCompaction, SlotLiveness, Slots};
pub(crate) use crate::topology::{AtomIndex, BondIndex};
pub(crate) use stereo::{
    has_allene_stereo, has_axis_stereo, has_double_bond_stereo, has_tetrahedral_stereo,
};
pub(crate) use stereo::{
    AlleneStereo, AxisOrientation, AxisStereo, CumulatedChain, CumulatedChainCenter,
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
    StereoElementKind, StereoFocus, StereoGroup, StereoGroupKind, StereoValidationError,
    StereoViolation, TetrahedralOrientation, TetrahedralStereo,
};
pub(crate) use crate::topology::{stereo_violations, validate_represented_stereo};
