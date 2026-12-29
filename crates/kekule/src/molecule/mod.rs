//! Connected molecular graphs and their represented and perceived chemistry.
//!
//! [`Molecule`] is the foundational chemical object: one published, non-empty,
//! connected, geometry-independent molecular entity. Its graph stores
//! authoritative represented chemistry: [`Atom`]s (element, isotope, formal
//! charge, [`AtomRadical`], [`ImplicitHydrogens`], atom map) and [`Bond`]s
//! with a localized [`BondOrder`], addressed by molecule-local [`AtomIndex`] and
//! [`BondIndex`], plus represented stereochemistry (whose types live in
//! [`crate::stereo`]). Derived chemistry, such as valence, rings, and
//! aromaticity, is reconstructible [`Perception`] installed by
//! [`Molecule::perceive`].
//!
//! A published molecule's structure never changes in place. Construction and
//! structural mutation happen on a [`MoleculeEditor`], whose draft may
//! be empty, disconnected, or hold deleted slots; publication checks the
//! non-empty, connected invariant transactionally and renumbers IDs densely.
//! [`AtomMut`] and [`BondMut`] are the editor's checked mutable views, and
//! [`MoleculeCorrespondence`] maps IDs across appends and publication.
//! Operations fail with [`MoleculeError`] or, at publication,
//! [`MoleculePublicationError`].
//! [`Element`] provides element identity and reference data, including
//! van der Waals radii selected by [`VanDerWaalsRadiusSource`]; unknown
//! symbols and atomic numbers are reported as [`ElementError`].
//!
//! Coordinates and residue/chain hierarchy deliberately do not live here. See
//! [`crate::structure`] and [`crate::topology`] for those layers.
//!
//! ```
//! use kekule::molecule::{AtomIndex, BondIndex, BondOrder, Element};
//!
//! let mut phenol = kekule::smiles::to_molecules("Oc1ccccc1")?.pop().unwrap();
//! assert_eq!(phenol.atom_count(), 7);
//! assert_eq!(phenol.atom(AtomIndex::new(0)).unwrap().element(), Element::O);
//! assert_eq!(phenol.bond(BondIndex::new(0)).unwrap().order(), BondOrder::Single);
//! // Aromaticity is perceived state, not a represented bond order.
//! assert!(phenol.perception().aromaticity().is_none());
//! phenol.perceive()?;
//! let aromaticity = phenol.perception().aromaticity().expect("perceived");
//! assert!(aromaticity.atom_is_aromatic(AtomIndex::new(1)));
//! assert_eq!(phenol.implicit_hydrogens(AtomIndex::new(0)), Some(1));
//! let rings = phenol.perception().rings().and_then(|rings| rings.ring_set());
//! assert_eq!(rings.map(|rings| rings.len()), Some(1));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod atom_bond;
pub(crate) mod delocalization;
mod editor;
mod element;
mod element_reference;
pub(crate) mod error;
mod graph;
pub(crate) mod ids;
mod owner;
pub(crate) mod perception;
mod properties;
mod reads;
pub(crate) mod stereo;
pub(crate) mod valence_model;

pub use atom_bond::{Atom, AtomRadical, Bond, BondOrder, ImplicitHydrogens};
pub(crate) use delocalization::{
    ConjugationModel, ConjugationPerception, ResonanceGroup, ResonanceModel, ResonancePerception,
};
pub(crate) use editor::{stereo_violations, validate_represented_stereo};
pub use editor::{AtomMut, BondMut, MoleculeCorrespondence, MoleculeEditor, RepeatedSeparation};
pub use element::{Element, ElementError};
pub use element_reference::VanDerWaalsRadiusSource;
pub(crate) use error::UnknownHydrogenCount;
pub use error::{MoleculeError, MoleculePublicationError};
pub(crate) use graph::{DraftGraph, Graph, SlotCompaction, SlotLiveness, Slots};
pub use ids::{AtomIndex, BondIndex};
pub(crate) use ids::{StereoElementId, StereoGroupId};
pub use owner::Molecule;
pub(crate) use owner::{explicit_hydrogen_count, implicit_hydrogen_count};
use perception::validate_perception;
pub(crate) use perception::{
    AromaticityModel, AromaticityPerception, Ring, RingBasisModel, RingBasisState, RingMembership,
    RingPerception, RingSet, ValenceModel, ValencePerception, ValenceValidation,
};
pub(crate) use perception::{
    CipPerception, Perception, PerceptionError, PerceptionErrorKind, PerceptionSection,
    PerceptionStep,
};
pub use properties::{MoleculeProperties, MoleculePropertiesMut};
use std::num::{NonZeroU16, NonZeroU32};
pub(crate) use stereo::{
    has_allene_stereo, has_axis_stereo, has_double_bond_stereo, has_tetrahedral_stereo,
};
pub(crate) use stereo::{
    AlleneStereo, AxisOrientation, AxisStereo, CumulatedChain, CumulatedChainCenter,
    DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
    StereoElementKind, StereoGroup, StereoGroupKind, StereoValidationError, StereoViolation,
    TetrahedralOrientation, TetrahedralStereo,
};

#[cfg(test)]
mod tests;
