//! The interpretation of a document or one of its blocks as macromolecular
//! structures.
use crate::cif::{MmcifBlock, MmcifDocument};
#[cfg(doc)]
use crate::diagnostics::DiagnosticKind;
use crate::diagnostics::FormatError;
use crate::io::macromolecular::{
    alternate_location_inventory, interpret_mmcif, interpret_mmcif_block,
    interpret_mmcif_conformations, interpret_mmcif_conformations_block,
    interpret_mmcif_structure_set, interpret_mmcif_structure_set_block, AltLocResidue,
    StructureInterpretOptions, StructureInterpretation, StructureSetInterpretOptions,
    StructureSetInterpretation,
};

impl MmcifDocument {
    /// Interprets caller-supplied selections as an unordered structure set, one
    /// geometry per selection in the supplied order. Repeated selections
    /// are retained. Exactly one atom-site
    /// block is required; atom identities, chemistry and topology layout must
    /// agree between selections. No combinations or statistical weights are inferred.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::interpret`] for each selection, with
    /// [`FormatErrorDetail::Conformation`](crate::diagnostics::FormatErrorDetail::Conformation)
    /// naming the failing one, and
    /// [`Inconsistent`](DiagnosticKind::Inconsistent) errors whose
    /// [`detail`](FormatError::detail) is
    /// [`EmptyConformationSelection`](crate::diagnostics::FormatErrorDetail::EmptyConformationSelection)
    /// for no selections,
    /// [`NoCoordinateModels`](crate::diagnostics::FormatErrorDetail::NoCoordinateModels)
    /// or
    /// [`MultipleAtomSiteBlocks`](crate::diagnostics::FormatErrorDetail::MultipleAtomSiteBlocks)
    /// without exactly one atom-site block, or, when selections disagree,
    /// [`InconsistentAtomSet`](crate::diagnostics::FormatErrorDetail::InconsistentAtomSet),
    /// [`InconsistentDenseAtomOrder`](crate::diagnostics::FormatErrorDetail::InconsistentDenseAtomOrder),
    /// or [`InconsistentTopology`](crate::diagnostics::FormatErrorDetail::InconsistentTopology).
    pub fn interpret_conformations(
        &self,
        selections: &[StructureInterpretOptions],
    ) -> Result<StructureSetInterpretation, FormatError> {
        interpret_mmcif_conformations(self, selections)
    }

    /// Interprets the exactly one structural block as one selected coordinate
    /// model under the model, alternate-location, and connectivity policy of
    /// `options`.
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
    /// [`AltLocPolicy::ErrorOnAlternateLocations`](crate::io::AltLocPolicy::ErrorOnAlternateLocations)
    /// or a residue without bond evidence when distance inference is off;
    /// [`Limit`](DiagnosticKind::Limit) for coordinates outside the supported
    /// range; and [`Chemistry`](DiagnosticKind::Chemistry) when the molecules
    /// cannot be published.
    pub fn interpret(
        &self,
        options: StructureInterpretOptions,
    ) -> Result<StructureInterpretation, FormatError> {
        interpret_mmcif(self, options)
    }

    /// Interprets the coordinate models that `options` selects, by default
    /// all of them, in the exactly one structural block as an unordered
    /// structure set with one provenance and one report per geometry. The set has no weights or
    /// clusters; [`Weights::equal`](crate::statistics::Weights::equal) weighs
    /// its models the same.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::interpret`] for each geometry, with
    /// [`FormatErrorDetail::Model`](crate::diagnostics::FormatErrorDetail::Model)
    /// naming the failing model, and
    /// [`Inconsistent`](DiagnosticKind::Inconsistent) errors whose
    /// [`detail`](FormatError::detail) is
    /// [`NoCoordinateModels`](crate::diagnostics::FormatErrorDetail::NoCoordinateModels),
    /// [`MultipleAtomSiteBlocks`](crate::diagnostics::FormatErrorDetail::MultipleAtomSiteBlocks),
    /// [`UnknownRequestedModel`](crate::diagnostics::FormatErrorDetail::UnknownRequestedModel),
    /// [`DuplicateRequestedModel`](crate::diagnostics::FormatErrorDetail::DuplicateRequestedModel),
    /// or, when geometries disagree,
    /// [`InconsistentAtomSet`](crate::diagnostics::FormatErrorDetail::InconsistentAtomSet),
    /// [`InconsistentDenseAtomOrder`](crate::diagnostics::FormatErrorDetail::InconsistentDenseAtomOrder),
    /// or [`InconsistentTopology`](crate::diagnostics::FormatErrorDetail::InconsistentTopology).
    pub fn interpret_structure_set(
        &self,
        options: StructureSetInterpretOptions,
    ) -> Result<StructureSetInterpretation, FormatError> {
        interpret_mmcif_structure_set(self, options)
    }
}

impl MmcifBlock {
    /// Interprets explicit selections from this block as a structure set, as
    /// [`MmcifDocument::interpret_conformations`] does.
    /// See [`MmcifDocument::interpret_conformations`] for compatibility
    /// requirements.
    ///
    /// # Errors
    ///
    /// As [`MmcifDocument::interpret_conformations`], except that this block
    /// is interpreted whatever the other blocks contain.
    pub fn interpret_conformations(
        &self,
        selections: &[StructureInterpretOptions],
    ) -> Result<StructureSetInterpretation, FormatError> {
        interpret_mmcif_conformations_block(self, selections)
    }

    /// Inventories alternate labels and stable residue identities without
    /// selecting coordinates or changing the source document. Identities can be
    /// used in [`crate::io::AltLocSelection`] overrides and residue groups.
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
    /// policy of `options`.
    ///
    /// # Errors
    ///
    /// As [`MmcifDocument::interpret`], except that this block is
    /// interpreted whatever the other blocks contain.
    pub fn interpret(
        &self,
        options: StructureInterpretOptions,
    ) -> Result<StructureInterpretation, FormatError> {
        interpret_mmcif_block(self, options)
    }

    /// Interprets the coordinate models that `options` selects, by default
    /// all of them, in this block as a structure set, as
    /// [`MmcifDocument::interpret_structure_set`] does.
    ///
    /// # Errors
    ///
    /// As [`MmcifDocument::interpret_structure_set`], except that this block is
    /// interpreted whatever the other blocks contain.
    pub fn interpret_structure_set(
        &self,
        options: StructureSetInterpretOptions,
    ) -> Result<StructureSetInterpretation, FormatError> {
        interpret_mmcif_structure_set_block(self, options)
    }
}
