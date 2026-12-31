use crate::algorithms::{
    perceive_aromaticity_in_place, perceive_conjugation, perceive_resonance_cancellable,
    perceive_rings_cancellable, perceive_valence, RingPerceptionOptions, ValenceOptions,
};
use crate::diagnostics::ChemistryError;
use crate::molecule::PerceptionStep;
use crate::molecule::{AromaticityModel, Perception, RingBasisModel, RingSet, ValenceModel};
use crate::parallel::{Progress, Run};
use crate::topology::Topology;

/// The models [`Perception::of_with`] perceives under. [`Default`] is the
/// profile [`Perception::of`] computes: RDKit-like valence with strict
/// validation, the RDKit-like Figueras ring set, and RDKit-like aromaticity.
/// Conjugation and resonance have one model each, which every profile uses.
///
/// ```
/// use kekule::perception::{aromaticity::AromaticityModel, Perception, PerceptionOptions};
/// use kekule::parallel::Run;
///
/// let azulene = kekule::smiles::read("c1cc2cccccc2c1", &Default::default())?.topology;
/// let options = PerceptionOptions {
///     aromaticity: AromaticityModel::Mdl,
///     ..PerceptionOptions::default()
/// };
/// let mdl = Perception::of_with(&azulene, &options, Run::default())?;
/// assert!(mdl.aromaticity().is_some());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PerceptionOptions {
    /// The valence model that infers implicit hydrogens.
    pub valence: ValenceModel,
    /// The ring-set selection.
    pub rings: RingBasisModel,
    /// The aromaticity model.
    pub aromaticity: AromaticityModel,
}

/// The default discrete perception of canonical chemistry, as
/// [`Perception::of`] computes it for one molecule.
pub(crate) fn perceive_molecule(molecule: &Topology) -> Result<Perception, ChemistryError> {
    perceive_molecule_with(molecule, &PerceptionOptions::default(), Run::default())
}

/// The installed ring set unless the depth-first fallback chose it: a
/// fallback depends on the search bounds, so callers whose result must not
/// depend on them perceive the rings again.
pub(crate) fn complete_ring_set(perception: &Perception) -> Option<&RingSet> {
    perception
        .rings()
        .and_then(|rings| rings.basis())
        .filter(|basis| basis.is_sssr_like())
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
    options: &PerceptionOptions,
    run: Run<'_>,
) -> Result<Perception, ChemistryError> {
    let mut perception = Perception::empty(molecule);
    perceive_molecule_into(molecule, &mut perception, options, run)?;
    run.report(Progress::of(STAGES, STAGES));
    Ok(perception)
}

fn perceive_molecule_into(
    molecule: &Topology,
    perception: &mut Perception,
    options: &PerceptionOptions,
    run: Run<'_>,
) -> Result<(), ChemistryError> {
    let cancellation = run.cancellation();
    let stage = |done: usize, next: PerceptionStep| {
        run.report(Progress::of(done, STAGES));
        run.check().map_err(|_| next.cancelled())
    };
    stage(0, PerceptionStep::Valence)?;
    let valence = ValenceOptions {
        model: options.valence,
        ..ValenceOptions::default()
    };
    perceive_valence(molecule, perception, valence)?;
    stage(1, PerceptionStep::Rings)?;
    match options.rings {
        RingBasisModel::FiguerasSssrLike => {
            let ring_options = RingPerceptionOptions::for_molecule(molecule);
            perceive_rings_cancellable(molecule, perception, ring_options, cancellation)?;
        }
    }
    stage(2, PerceptionStep::Aromaticity)?;
    perceive_aromaticity_in_place(molecule, perception, options.aromaticity)?;
    stage(3, PerceptionStep::Conjugation)?;
    perceive_conjugation(molecule, perception)?;
    stage(4, PerceptionStep::Resonance)?;
    perceive_resonance_cancellable(molecule, perception, cancellation)
}

#[cfg(test)]
mod tests;
