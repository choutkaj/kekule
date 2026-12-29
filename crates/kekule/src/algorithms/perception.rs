use crate::algorithms::{
    perceive_aromaticity_in_place, perceive_conjugation, perceive_resonance_cancellable,
    perceive_rings_cancellable, perceive_valence, RingPerceptionOptions, ValenceOptions,
};
use crate::molecule::{AromaticityModel, Perception, RingBasisModel, RingSet};
use crate::topology::Topology;
use crate::molecule::{ConjugationModel, ResonanceModel, ValenceModel, ValenceValidation};
use crate::molecule::{PerceptionError, PerceptionStep};
use crate::parallel::{Progress, Run};

/// Install the default discrete perception state on canonical chemistry.
///
/// The fixed profile is RDKit-like valence and implicit hydrogens, followed by
/// the default deterministic ring set, RDKit-like aromaticity and conjugation,
/// and charge-move resonance delocalization. The complete
/// operation is transactional and never rewrites represented chemistry.
pub(crate) fn perceive_molecule(molecule: &mut Topology) -> Result<(), PerceptionError> {
    perceive_molecule_with(molecule, Run::default())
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
    molecule: &mut Topology,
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
    molecule: &mut Topology,
    run: Run<'_>,
) -> Result<(), PerceptionError> {
    let cancellation = run.cancellation();
    let stage = |done: usize, next: PerceptionStep| {
        run.report(Progress::of(done, STAGES));
        run.check().map_err(|_| PerceptionError::cancelled(next))
    };
    stage(0, PerceptionStep::Valence)?;
    perceive_valence(molecule, ValenceModel::RdkitLike, ValenceOptions::default())?;
    stage(1, PerceptionStep::Rings)?;
    let ring_options = RingPerceptionOptions::for_molecule(molecule);
    perceive_rings_cancellable(molecule, ring_options, cancellation)?;
    stage(2, PerceptionStep::Aromaticity)?;
    perceive_aromaticity_in_place(molecule, AromaticityModel::RdkitLike)?;
    stage(3, PerceptionStep::Conjugation)?;
    perceive_conjugation(molecule, ConjugationModel::RdkitLike)?;
    stage(4, PerceptionStep::Resonance)?;
    perceive_resonance_cancellable(molecule, ResonanceModel::ChargeMoves, cancellation)
}

#[cfg(test)]
mod tests;
