//! The failures of the perception area, as [`ChemistryError`]s.

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::UnknownHydrogenCount;
use kekule_core::diagnostics::{Cancelled, IndexOutOfRange, LimitExceeded, TopologyMismatch};
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::topology::{AtomIndex, BondIndex};

/// A perception step: the step a perception failure names, and the step it
/// needs, in [`ChemistryErrorKind::MissingPerception`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PerceptionStep {
    /// Valence and inferred hydrogens.
    Valence,
    /// Ring membership and the ring set.
    Rings,
    /// Aromaticity.
    Aromaticity,
    /// Conjugation.
    Conjugation,
    /// Resonance delocalization.
    Resonance,
    /// Hybridization, which is computed on request and is not a section of a
    /// perception.
    Hybridization,
    /// Explicit enumeration of resonance contributors, and building one of
    /// them as a molecule.
    ResonanceStructures,
}

/// Every step, for finding the step a message names.
const STEPS: [PerceptionStep; 7] = [
    PerceptionStep::Valence,
    PerceptionStep::Rings,
    PerceptionStep::Aromaticity,
    PerceptionStep::Conjugation,
    PerceptionStep::Resonance,
    PerceptionStep::Hybridization,
    PerceptionStep::ResonanceStructures,
];

/// The lead of the message of an MDL aromaticity failure.
const MDL_LEAD: &str = "Cannot perceive MDL aromaticity";

impl PerceptionStep {
    /// The verb and object of the step's leading sentence.
    fn lead(self) -> &'static str {
        match self {
            Self::Valence => "Cannot perceive valence",
            Self::Rings => "Cannot perceive rings",
            Self::Aromaticity => "Cannot perceive aromaticity",
            Self::Conjugation => "Cannot perceive conjugation",
            Self::Resonance => "Cannot perceive resonance",
            Self::Hybridization => "Cannot assign hybridization",
            Self::ResonanceStructures => "Cannot enumerate resonance structures",
        }
    }

    /// The step as the subject of a sentence.
    fn operation(self) -> &'static str {
        match self {
            Self::Valence => "Valence perception",
            Self::Rings => "Ring perception",
            Self::Aromaticity => "Aromaticity perception",
            Self::Conjugation => "Conjugation perception",
            Self::Resonance => "Resonance perception",
            Self::Hybridization => "Hybridization assignment",
            Self::ResonanceStructures => "Resonance enumeration",
        }
    }

    /// The step's result as a noun.
    fn noun(self) -> &'static str {
        match self {
            Self::Valence => "valence",
            Self::Rings => "rings",
            Self::Aromaticity => "aromaticity",
            Self::Conjugation => "conjugation",
            Self::Resonance => "resonance",
            Self::Hybridization => "hybridization",
            Self::ResonanceStructures => "resonance structures",
        }
    }

    /// This step needs the section of `prerequisite`, which has not been
    /// perceived.
    pub(crate) fn missing(self, prerequisite: Self) -> ChemistryError {
        let noun = prerequisite.noun();
        ChemistryError::new(
            ChemistryErrorKind::MissingPerception(prerequisite),
            format!("{} without {noun}. Perceive {noun} first.", self.lead()),
        )
    }

    /// This step read the unknown implicit hydrogen count of `atom`.
    pub(crate) fn unknown_hydrogens(self, atom: AtomIndex) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::UnknownHydrogenCount(UnknownHydrogenCount::new(atom)),
            format!(
                "{} because the {}",
                self.lead(),
                unknown_hydrogens_text(atom)
            ),
        )
    }

    /// This step exceeded `limit`.
    pub(crate) fn limit(self, limit: LimitExceeded) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::Limit(limit),
            format!("{} exceeded its {}.", self.operation(), limit.describe()),
        )
    }

    /// The options' cancellation stopped this step.
    pub(crate) fn cancelled(self) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::Cancelled,
            format!("{} stopped.", self.operation()),
        )
        .with_source(Cancelled)
    }

    /// The perception this step reads or completes was computed for a
    /// topology of another layout.
    pub(crate) fn topology_mismatch(self, mismatch: TopologyMismatch) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::TopologyMismatch(mismatch),
            format!("{}. {mismatch}", self.lead()),
        )
    }

    /// The dative `bond` between `atoms` does not join exactly one metal.
    pub(crate) fn undirected_dative_bond(
        self,
        bond: BondIndex,
        atoms: [AtomIndex; 2],
    ) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::UndirectedDativeBond { bond, atoms },
            format!("{}{}", self.lead(), undirected_dative_text(bond, atoms)),
        )
    }

    /// This step does not support `bond`.
    pub(crate) fn unsupported_bond(self, bond: BondIndex) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::UnsupportedBond(bond),
            format!("{}{}", self.operation(), unsupported_bond_text(bond)),
        )
    }

    /// This step reached an impossible electron count.
    pub(crate) fn invalid_electron_count(self) -> ChemistryError {
        ChemistryError::new(
            ChemistryErrorKind::InvalidElectronCount,
            format!("{} reached an impossible electron count.", self.operation()),
        )
    }

    /// This step's leading clause, then `because` and `message` with its
    /// first letter in lower case, so the first sentence says what failed.
    fn because(self, message: &str) -> String {
        let mut chars = message.chars();
        match chars.next() {
            Some(first) => format!(
                "{} because {}{}",
                self.lead(),
                first.to_lowercase(),
                chars.as_str()
            ),
            None => format!("{} because ", self.lead()),
        }
    }
}

/// Strict valence validation found `violations`, one per atom.
pub(crate) fn invalid_valence(violations: Vec<ValenceViolation>) -> ChemistryError {
    let text = invalid_valence_text(&violations);
    ChemistryError::new(
        ChemistryErrorKind::InvalidValence(violations.into_boxed_slice()),
        format!("{}{text}", PerceptionStep::Valence.lead()),
    )
}

/// The candidate ring basis missed the cyclic `bonds`.
pub(crate) fn incomplete_ring_coverage(bonds: Vec<BondIndex>) -> ChemistryError {
    let text = ring_coverage_text(&bonds);
    ChemistryError::new(
        ChemistryErrorKind::IncompleteRingCoverage(bonds.into_boxed_slice()),
        format!("{}{text}", PerceptionStep::Rings.operation()),
    )
}

/// MDL aromaticity found a ring set that is the depth-first fallback.
pub(crate) fn incompatible_ring_basis() -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::IncompatibleRingBasis,
        format!("{MDL_LEAD}. The installed rings are not an SSSR ring set."),
    )
}

/// The resonance structure limit is 1.
pub(crate) fn invalid_structure_limit() -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::InvalidOption,
        PerceptionStep::ResonanceStructures
            .because("The resonance structure limit is 1. Use 0 or at least 2."),
    )
}

/// No resonance contributor has the index of `error`.
pub(crate) fn contributor_out_of_range(error: IndexOutOfRange) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::IndexOutOfRange(error),
        PerceptionStep::ResonanceStructures.because(&error.to_string()),
    )
}

/// Publishing a resonance contributor failed with `error`.
pub(crate) fn contributor_publication(
    error: impl std::error::Error + Send + Sync + 'static,
) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Edit,
        PerceptionStep::ResonanceStructures
            .because("The resonance contributor cannot be published."),
    )
    .with_source(error)
}

/// The end of a message that names the unknown hydrogen count of `atom`.
pub(crate) fn unknown_hydrogens_text(atom: AtomIndex) -> String {
    format!(
        "hydrogen count of {atom} is unknown. Perceive valence first, with permissive validation \
         if strict validation fails."
    )
}

/// The end of a message, after the step, that names invalid `violations`.
pub(crate) fn invalid_valence_text(violations: &[ValenceViolation]) -> String {
    match violations {
        [] => ". The valence state is invalid.".to_owned(),
        [issue] => format!(". {issue}"),
        [issue, ..] => format!(
            " because {} atoms have an invalid valence state. {issue}",
            violations.len()
        ),
    }
}

/// The end of a message, after the step, that names the uncovered `bonds`.
pub(crate) fn ring_coverage_text(bonds: &[BondIndex]) -> String {
    match bonds {
        [] => " missed cyclic bonds.".to_owned(),
        [bond] => format!(" missed cyclic {bond}."),
        [first, ..] => format!(
            " missed {} cyclic bonds. The first is {first}.",
            bonds.len()
        ),
    }
}

/// The end of a message, after the step, that names an undirected dative
/// bond.
pub(crate) fn undirected_dative_text(bond: BondIndex, [a, b]: [AtomIndex; 2]) -> String {
    format!(". The dative {bond} between {a} and {b} does not join exactly one metal.")
}

/// The end of a message, after the step, that names an unsupported bond.
pub(crate) fn unsupported_bond_text(bond: BondIndex) -> String {
    format!(" does not support {bond}.")
}

impl ChemistryError {
    /// The same perception failure, in the molecule of index `molecule` of
    /// a topology whose atoms and bonds `atoms` and `bonds` are, by this
    /// failure's indices: the message names the molecule after the step.
    pub(crate) fn in_molecule(
        self,
        molecule: usize,
        atoms: &[AtomIndex],
        bonds: &[BondIndex],
    ) -> Self {
        let error = self.mapped(atoms, bonds);
        let Ok(molecule) = u32::try_from(molecule) else {
            return error;
        };
        let Some(end) = step_end(error.message()) else {
            debug_assert!(false, "a perception message starts with its step");
            return error;
        };
        let (step, rest) = error.message().split_at(end);
        let message = format!("{step} in molecule {molecule}{rest}");
        let kind = error.kind().clone();
        error.rewritten(kind, message)
    }
}

/// The length of the step a perception message starts with.
fn step_end(message: &str) -> Option<usize> {
    STEPS
        .iter()
        .flat_map(|step| [step.lead(), step.operation()])
        .chain([MDL_LEAD])
        .filter(|lead| {
            message
                .strip_prefix(lead)
                .is_some_and(|rest| rest.starts_with([' ', '.']))
        })
        .map(str::len)
        .max()
}

#[cfg(test)]
mod tests;
