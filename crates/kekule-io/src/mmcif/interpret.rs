//! The interpretation of a document or one of its blocks as macromolecular
//! structures.
use crate::formats::macromolecular::{
    alternate_location_inventory, interpret_mmcif, interpret_mmcif_block,
    interpret_mmcif_structure_set, interpret_mmcif_structure_set_block, AltLocResidue,
    StructureInterpretOptions, StructureInterpretation, StructureSetInterpretOptions,
    StructureSetInterpretation,
};
use crate::mmcif::cif::{MmcifBlock, MmcifDocument};
#[cfg(doc)]
use kekule_core::diagnostics::DiagnosticKind;
use kekule_core::diagnostics::FormatError;

impl MmcifDocument {
    /// Interprets the exactly one structural block as one selected coordinate
    /// model under the model, alternate-location, and connectivity policy of
    /// the options.
    ///
    /// Uses the default options; [`Self::interpret_with`] takes others.
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] of kind
    /// [`Inconsistent`](DiagnosticKind::Inconsistent) when no block or more
    /// than one block has `_atom_site` rows, when the model or
    /// alternate-location selection does not match the source, or when
    /// records contradict each other;
    /// [`InvalidValue`](DiagnosticKind::InvalidValue) or
    /// [`InvalidReference`](DiagnosticKind::InvalidReference) for malformed or
    /// dangling atom-site, entity, or connection fields;
    /// [`Unsupported`](DiagnosticKind::Unsupported) for content outside the
    /// supported model, such as alternate locations under
    /// [`AltLocPolicy::ErrorOnAlternateLocations`](crate::formats::macromolecular::AltLocPolicy::ErrorOnAlternateLocations)
    /// or a residue without bond evidence when distance inference is off;
    /// [`Limit`](DiagnosticKind::Limit) for coordinates outside the supported
    /// range; and [`Chemistry`](DiagnosticKind::Chemistry) when the molecules
    /// cannot be published.
    pub fn interpret(&self) -> Result<StructureInterpretation, FormatError> {
        self.interpret_with(&Default::default())
    }

    /// [`Self::interpret`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::interpret`].
    pub fn interpret_with(
        &self,
        options: &StructureInterpretOptions,
    ) -> Result<StructureInterpretation, FormatError> {
        let options = options.clone();
        interpret_mmcif(self, options)
    }

    /// Interprets the coordinate models that the options select, by default all
    /// of them, in the exactly one structural block as an unordered structure
    /// set with one provenance and one report per geometry. The set has no
    /// weights or clusters; without log weights, a set reduction weighs its
    /// models the same.
    ///
    /// Uses the default options; [`Self::interpret_structure_set_with`] takes others.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::interpret`] for each geometry, with
    /// [`FormatErrorDetail::Model`](kekule_core::diagnostics::FormatErrorDetail::Model)
    /// naming the failing model, and
    /// [`Inconsistent`](DiagnosticKind::Inconsistent) errors whose
    /// [`detail`](FormatError::detail) is
    /// [`NoCoordinateModels`](kekule_core::diagnostics::FormatErrorDetail::NoCoordinateModels),
    /// [`MultipleAtomSiteBlocks`](kekule_core::diagnostics::FormatErrorDetail::MultipleAtomSiteBlocks),
    /// [`EmptyModelSelection`](kekule_core::diagnostics::FormatErrorDetail::EmptyModelSelection)
    /// or
    /// [`EmptyConformationSelection`](kekule_core::diagnostics::FormatErrorDetail::EmptyConformationSelection)
    /// when the options select an empty list,
    /// [`UnknownRequestedModel`](kekule_core::diagnostics::FormatErrorDetail::UnknownRequestedModel),
    /// [`DuplicateRequestedModel`](kekule_core::diagnostics::FormatErrorDetail::DuplicateRequestedModel),
    /// or, when geometries disagree,
    /// [`InconsistentAtomSet`](kekule_core::diagnostics::FormatErrorDetail::InconsistentAtomSet),
    /// [`InconsistentDenseAtomOrder`](kekule_core::diagnostics::FormatErrorDetail::InconsistentDenseAtomOrder),
    /// or
    /// [`InconsistentTopology`](kekule_core::diagnostics::FormatErrorDetail::InconsistentTopology).
    pub fn interpret_structure_set(&self) -> Result<StructureSetInterpretation, FormatError> {
        self.interpret_structure_set_with(&Default::default())
    }

    /// [`Self::interpret_structure_set`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::interpret_structure_set`].
    pub fn interpret_structure_set_with(
        &self,
        options: &StructureSetInterpretOptions,
    ) -> Result<StructureSetInterpretation, FormatError> {
        let options = options.clone();
        interpret_mmcif_structure_set(self, options)
    }
}

impl MmcifBlock {
    /// Inventories alternate labels and stable residue identities without
    /// selecting coordinates or changing the source document. Identities can be
    /// used in [`crate::formats::macromolecular::AltLocSelection`] overrides
    /// and residue groups.
    ///
    /// # Errors
    ///
    /// As [`MmcifDocument::interpret`] for reading the block's atom sites,
    /// entities, and declared alternate-location combinations; a block
    /// without `_atom_site` rows is
    /// [`Inconsistent`](DiagnosticKind::Inconsistent).
    pub fn alternate_locations(&self) -> Result<Vec<AltLocResidue>, FormatError> {
        alternate_location_inventory(self)
    }

    /// Interprets one selected coordinate model of this block under the
    /// policy of the options.
    ///
    /// Uses the default options; [`Self::interpret_with`] takes others.
    ///
    /// # Errors
    ///
    /// As [`MmcifDocument::interpret`], except that this block is
    /// interpreted whatever the other blocks contain.
    pub fn interpret(&self) -> Result<StructureInterpretation, FormatError> {
        self.interpret_with(&Default::default())
    }

    /// [`Self::interpret`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::interpret`].
    pub fn interpret_with(
        &self,
        options: &StructureInterpretOptions,
    ) -> Result<StructureInterpretation, FormatError> {
        let options = options.clone();
        interpret_mmcif_block(self, options)
    }

    /// Interprets the coordinate models that the options select, by default
    /// all of them, in this block as a structure set, as
    /// [`MmcifDocument::interpret_structure_set`] does.
    ///
    /// Uses the default options; [`Self::interpret_structure_set_with`] takes others.
    ///
    /// # Errors
    ///
    /// As [`MmcifDocument::interpret_structure_set`], except that this block is
    /// interpreted whatever the other blocks contain.
    pub fn interpret_structure_set(&self) -> Result<StructureSetInterpretation, FormatError> {
        self.interpret_structure_set_with(&Default::default())
    }

    /// [`Self::interpret_structure_set`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::interpret_structure_set`].
    pub fn interpret_structure_set_with(
        &self,
        options: &StructureSetInterpretOptions,
    ) -> Result<StructureSetInterpretation, FormatError> {
        let options = options.clone();
        interpret_mmcif_structure_set_block(self, options)
    }
}
