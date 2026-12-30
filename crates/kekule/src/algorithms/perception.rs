use crate::algorithms::{
    perceive_aromaticity_in_place, perceive_conjugation, perceive_resonance_cancellable,
    perceive_rings_cancellable, perceive_valence, RingPerceptionOptions, ValenceOptions,
};
use crate::molecule::{AromaticityModel, Perception, RingBasisModel, RingSet};
use crate::molecule::{ConjugationModel, ResonanceModel, ValenceModel};
use crate::molecule::{PerceptionError, PerceptionStep};
use crate::parallel::{Progress, Run};
use crate::topology::Topology;

/// The default discrete perception of canonical chemistry, as
/// [`Perception::of`] computes it for one molecule.
pub(crate) fn perceive_molecule(molecule: &Topology) -> Result<Perception, PerceptionError> {
    perceive_molecule_with(molecule, Run::default())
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
    molecule: &Topology,
    run: Run<'_>,
) -> Result<Perception, PerceptionError> {
    let mut perception = Perception::empty(molecule);
    perceive_molecule_into(molecule, &mut perception, run)?;
    run.report(Progress::of(STAGES, STAGES));
    Ok(perception)
}

fn perceive_molecule_into(
    molecule: &Topology,
    perception: &mut Perception,
    run: Run<'_>,
) -> Result<(), PerceptionError> {
    let cancellation = run.cancellation();
    let stage = |done: usize, next: PerceptionStep| {
        run.report(Progress::of(done, STAGES));
        run.check().map_err(|_| PerceptionError::cancelled(next))
    };
    stage(0, PerceptionStep::Valence)?;
    perceive_valence(
        molecule,
        perception,
        ValenceModel::RdkitLike,
        ValenceOptions::default(),
    )?;
    stage(1, PerceptionStep::Rings)?;
    let ring_options = RingPerceptionOptions::for_molecule(molecule);
    perceive_rings_cancellable(molecule, perception, ring_options, cancellation)?;
    stage(2, PerceptionStep::Aromaticity)?;
    perceive_aromaticity_in_place(molecule, perception, AromaticityModel::RdkitLike)?;
    stage(3, PerceptionStep::Conjugation)?;
    perceive_conjugation(molecule, perception, ConjugationModel::RdkitLike)?;
    stage(4, PerceptionStep::Resonance)?;
    perceive_resonance_cancellable(
        molecule,
        perception,
        ResonanceModel::ChargeMoves,
        cancellation,
    )
}

#[cfg(test)]
mod tests;
