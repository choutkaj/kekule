use crate::diagnostics::ChemistryError;
use crate::perception::{AromaticityModel, Perception, RingBasisModel, RingSet, ValenceModel};
use crate::{
    perception::aromaticity::perceive_aromaticity_in_place,
    perception::conjugation::perceive_conjugation,
    perception::resonance::perceive_resonance_unchecked,
    perception::rings::{perceive_rings_unchecked, RingPerceptionOptions},
    perception::valence::{perceive_valence, ValenceOptions},
};
use kekule_core::topology::Topology;

/// The models [`Perception::perceive_with`] perceives under. [`Default`] is the
/// profile [`Perception::perceive`] computes: RDKit-like valence with strict
/// validation, the RDKit-like Figueras ring set, and RDKit-like aromaticity.
/// Conjugation and resonance have one model each, which every profile uses.
///
/// ```
/// use kekule::perception::{aromaticity::AromaticityModel, Perception, PerceptionOptions};
///
/// let azulene = kekule::smiles::read("c1cc2cccccc2c1")?;
/// let options = PerceptionOptions {
///     aromaticity: AromaticityModel::Mdl,
///     ..PerceptionOptions::default()
/// };
/// let mdl = Perception::perceive_with(&azulene, &options)?;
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
/// [`Perception::perceive`] computes it for one molecule.
#[doc(hidden)]
pub fn perceive_molecule(molecule: &Topology) -> Result<Perception, ChemistryError> {
    perceive_molecule_under(molecule, &PerceptionOptions::default())
}

/// The installed ring set unless the depth-first fallback chose it: a
/// fallback depends on the search bounds, so callers whose result must not
/// depend on them perceive the rings again.
#[doc(hidden)]
pub fn complete_ring_set(perception: &Perception) -> Option<&RingSet> {
    perception
        .rings()
        .and_then(|rings| rings.basis())
        .filter(|basis| basis.is_sssr_like())
        .map(|basis| basis.ring_set())
}

/// [`perceive_molecule`] under `options`.
pub(crate) fn perceive_molecule_under(
    molecule: &Topology,
    options: &PerceptionOptions,
) -> Result<Perception, ChemistryError> {
    let mut perception = Perception::empty(molecule);
    let valence = ValenceOptions {
        model: options.valence,
        ..ValenceOptions::default()
    };
    perceive_valence(molecule, &mut perception, &valence)?;
    match options.rings {
        RingBasisModel::FiguerasSssrLike => {
            let ring_options = RingPerceptionOptions::for_molecule(molecule);
            perceive_rings_unchecked(molecule, &mut perception, ring_options)?;
        }
    }
    perceive_aromaticity_in_place(molecule, &mut perception, options.aromaticity)?;
    perceive_conjugation(molecule, &mut perception)?;
    perceive_resonance_unchecked(molecule, &mut perception)?;
    Ok(perception)
}

#[cfg(test)]
mod tests;
