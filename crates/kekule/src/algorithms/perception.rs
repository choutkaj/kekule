use std::fmt;

use crate::algorithms::{
    perceive_aromaticity_in_place, perceive_rings_cancellable, perceive_valence, AromaticityError,
    RingPerceptionError, RingPerceptionOptions, ValenceError, ValenceOptions,
};
use crate::algorithms::{
    perceive_conjugation, perceive_resonance_cancellable, ConjugationError,
    ResonancePerceptionError,
};
use crate::diagnostics::Cancelled;
use crate::molecule::{AromaticityModel, Molecule, Perception, RingBasisModel, RingSet};
use crate::molecule::{ConjugationModel, ResonanceModel, ValenceModel, ValenceValidation};
use crate::parallel::{Progress, Run};

/// Failure from the default discrete chemical perception profile.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PerceptionError {
    /// Conjugation perception failed; see the source.
    Conjugation(ConjugationError),
    /// Resonance perception failed; see the source.
    Resonance(ResonancePerceptionError),
    /// Valence perception failed; see the source.
    Valence(ValenceError),
    /// Ring perception failed; see the source.
    Rings(RingPerceptionError),
    /// Aromaticity perception failed; see the source.
    Aromaticity(AromaticityError),
    /// The run's [`Cancellation`](crate::diagnostics::Cancellation) stopped
    /// perception, as a `perceive_with` form such as
    /// [`Molecule::perceive_with`] reports.
    Cancelled(Cancelled),
}

impl fmt::Display for PerceptionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Conjugation(_) => f.write_str("Cannot perceive conjugation."),
            Self::Resonance(_) => f.write_str("Cannot perceive resonance."),
            Self::Valence(_) => f.write_str("Cannot perceive valence."),
            Self::Rings(_) => f.write_str("Cannot perceive rings."),
            Self::Aromaticity(_) => f.write_str("Cannot perceive aromaticity."),
            Self::Cancelled(_) => f.write_str("Perception stopped."),
        }
    }
}

impl std::error::Error for PerceptionError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Conjugation(error) => Some(error),
            Self::Resonance(error) => Some(error),
            Self::Valence(error) => Some(error),
            Self::Rings(error) => Some(error),
            Self::Aromaticity(error) => Some(error),
            Self::Cancelled(cancelled) => Some(cancelled),
        }
    }
}

/// Install the default discrete perception state on canonical chemistry.
///
/// The fixed profile is RDKit-like valence and implicit hydrogens, followed by
/// the default deterministic ring set, RDKit-like aromaticity and conjugation,
/// and charge-move resonance delocalization. The complete
/// operation is transactional and never rewrites represented chemistry.
pub(crate) fn perceive_molecule(molecule: &mut Molecule) -> Result<(), PerceptionError> {
    perceive_molecule_with(molecule, Run::default())
}

/// Whether `perception` is exactly what [`perceive_molecule`] installs: its
/// sections and no others, each from the default profile's model and policy
/// at this Kekule's revision.
pub(crate) fn is_default_profile(perception: &Perception) -> bool {
    let valence = has_default_valence(perception);
    let rings = perception
        .rings()
        .and_then(|rings| rings.basis())
        .is_some_and(|basis| {
            basis.model() == RingBasisModel::FiguerasSssrLike
                && basis.revision() == RingBasisModel::FiguerasSssrLike.revision()
        });
    let aromaticity = has_default_aromaticity(perception);
    let conjugation = perception.conjugation().is_some_and(|conjugation| {
        conjugation.model() == ConjugationModel::RdkitLike
            && conjugation.revision() == ConjugationModel::RdkitLike.revision()
    });
    let resonance = perception.resonance().is_some_and(|resonance| {
        resonance.model() == ResonanceModel::ChargeMoves
            && resonance.revision() == ResonanceModel::ChargeMoves.revision()
    });
    valence && rings && aromaticity && conjugation && resonance && perception.cip().is_none()
}

/// Whether installed valence is what the default profile perceives:
/// RDKit-like and strict, at this Kekule's revision.
pub(crate) fn has_default_valence(perception: &Perception) -> bool {
    perception.valence().is_some_and(|valence| {
        valence.model() == ValenceModel::RdkitLike
            && valence.validation() == ValenceValidation::Strict
            && valence.revision() == ValenceModel::RdkitLike.revision()
    })
}

/// Whether installed aromaticity is what the default profile perceives:
/// RDKit-like, at this Kekule's revision.
pub(crate) fn has_default_aromaticity(perception: &Perception) -> bool {
    perception.aromaticity().is_some_and(|aromaticity| {
        aromaticity.model() == AromaticityModel::RdkitLike
            && aromaticity.revision() == AromaticityModel::RdkitLike.revision()
    })
}

/// The installed ring set when ring perception would select it again: a
/// Figueras selection from a complete candidate search, at this Kekule's
/// revision. A depth-first fallback depends on the search bounds, so it is
/// not reused.
pub(crate) fn default_ring_set(perception: &Perception) -> Option<&RingSet> {
    perception
        .rings()
        .and_then(|rings| rings.basis())
        .filter(|basis| {
            basis.is_sssr_like() && basis.revision() == RingBasisModel::FiguerasSssrLike.revision()
        })
        .map(|basis| basis.ring_set())
}

/// The stages of [`perceive_molecule_with`]: valence, rings, aromaticity,
/// conjugation, and resonance.
const STAGES: usize = 5;

/// [`perceive_molecule`] under `run`, polling its cancellation between
/// stages and during ring and resonance perception, which dominate on large
/// molecules, and reporting the stages done.
pub(crate) fn perceive_molecule_with(
    molecule: &mut Molecule,
    run: Run<'_>,
) -> Result<(), PerceptionError> {
    let previous = molecule.perception().clone();
    if let Err(error) = perceive_molecule_in_place(molecule, run) {
        molecule
            .install_perception(previous)
            .expect("previous perception state must remain valid");
        return Err(error);
    }
    run.report(Progress::of(STAGES, STAGES));
    Ok(())
}

fn perceive_molecule_in_place(
    molecule: &mut Molecule,
    run: Run<'_>,
) -> Result<(), PerceptionError> {
    let cancellation = run.cancellation();
    let stage = |done: usize| {
        run.report(Progress::of(done, STAGES));
        run.check().map_err(PerceptionError::Cancelled)
    };
    stage(0)?;
    perceive_valence(molecule, ValenceModel::RdkitLike, ValenceOptions::default())
        .map_err(PerceptionError::Valence)?;
    stage(1)?;
    let ring_options = RingPerceptionOptions::for_molecule(molecule);
    perceive_rings_cancellable(molecule, ring_options, cancellation).map_err(
        |error| match error {
            RingPerceptionError::Cancelled(cancelled) => PerceptionError::Cancelled(cancelled),
            error => PerceptionError::Rings(error),
        },
    )?;
    stage(2)?;
    perceive_aromaticity_in_place(molecule, AromaticityModel::RdkitLike)
        .map_err(PerceptionError::Aromaticity)?;
    stage(3)?;
    perceive_conjugation(molecule, ConjugationModel::RdkitLike)
        .map_err(PerceptionError::Conjugation)?;
    stage(4)?;
    perceive_resonance_cancellable(molecule, ResonanceModel::ChargeMoves, cancellation).map_err(
        |error| match error {
            ResonancePerceptionError::Cancelled(cancelled) => PerceptionError::Cancelled(cancelled),
            error => PerceptionError::Resonance(error),
        },
    )
}

#[cfg(test)]
mod tests;
