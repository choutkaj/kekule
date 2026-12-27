//! The one error of the perception area.

use std::fmt;

use crate::failure::{Cancelled, Capitalized, IndexOutOfRange, LimitExceeded};
use crate::molecule::valence_model::ValenceViolation;
use crate::molecule::{
    AtomId, BondId, MoleculeError, MoleculePublicationError, StereoDescriptor, StereoElementId,
    UnknownHydrogenCount,
};

use super::{DelocalizationViolation, MalformedRingReason, PerceptionComponent};

/// The perception step that failed.
#[non_exhaustive]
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
    /// Hybridization, which is computed on request and never installed.
    Hybridization,
    /// Explicit enumeration of resonance contributors, and building one of
    /// them as a molecule.
    ResonanceStructures,
    /// Building a detached [`Perception`](crate::perception::Perception) or
    /// installing one on a molecule.
    Install,
}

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
            Self::Install => "Cannot install perception",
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
            Self::Install => "Perception installation",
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
            Self::Install => "perception",
        }
    }
}

/// What went wrong in a [`PerceptionError`].
///
/// A kind that names one atom, bond or limit carries it. A kind whose data
/// is a list reads it from the error: [`PerceptionError::violations`] and
/// [`PerceptionError::uncovered_bonds`].
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PerceptionErrorKind {
    /// The step needs another step's section, which is not installed.
    /// [`Molecule::perceive`](crate::molecule::Molecule::perceive) installs
    /// every section.
    Missing(PerceptionStep),
    /// An atom's implicit hydrogen count is inferred and not perceived.
    /// Valence perception infers it.
    UnknownHydrogenCount(UnknownHydrogenCount),
    /// Strict valence validation found atoms whose valence state is invalid,
    /// one [`ValenceViolation`] per atom in
    /// [`PerceptionError::violations`].
    InvalidValence,
    /// A resource bound of the step was exceeded. No partial result is
    /// installed.
    LimitExceeded(LimitExceeded),
    /// The run's [`Cancellation`](crate::diagnostics::Cancellation) stopped
    /// the step. Only a cancellable form, such as
    /// [`Molecule::perceive_with`](crate::molecule::Molecule::perceive_with),
    /// reports it. The error keeps `Cancelled` as its source.
    Cancelled(Cancelled),
    /// The candidate ring basis did not cover every cyclic bond;
    /// [`PerceptionError::uncovered_bonds`] lists those it missed.
    IncompleteRingCoverage,
    /// MDL aromaticity needs an identified SSSR-like ring set, not fallback
    /// cycles.
    IncompatibleRingBasis,
    /// A dative bond joins two metals or two non-metals, so hybridization
    /// cannot tell its acceptor. Draw a dative bond only to a metal; a donor
    /// bond between non-metals, such as an amine-borane's, is drawn charge
    /// separated, as `[NH3+][BH3-]`.
    UndirectedDativeBond {
        /// The dative bond.
        bond: BondId,
        /// Its endpoints, in the bond's order.
        atoms: [AtomId; 2],
    },
    /// A resonance group contains a bond that enumeration does not support.
    UnsupportedBond(BondId),
    /// Enumeration reached an impossible electron count, or a contributor's
    /// implicit hydrogen count does not fit a fixed count.
    InvalidElectronCount,
    /// [`ResonanceOptions::max_structures`](crate::perception::resonance::ResonanceOptions::max_structures)
    /// is one; RDKit-compatible enumeration needs zero or at least two.
    InvalidStructureLimit,
    /// No resonance contributor has this index.
    ContributorOutOfRange(IndexOutOfRange),
    /// Editing a resonance contributor's molecule failed. The source is the
    /// [`MoleculeError`].
    ContributorEdit,
    /// Publishing a resonance contributor's molecule failed. The source is
    /// the [`MoleculePublicationError`].
    ContributorPublication,
    /// An atom or bond was repeated in conjugation membership.
    DuplicateConjugationMember,
    /// A component contains more entries than fixed-width stable IDs can
    /// address.
    ComponentCapacityExceeded(PerceptionComponent),
    /// One atom has more than one inferred-hydrogen assignment.
    DuplicateInferredHydrogen(AtomId),
    /// One aromatic atom is listed more than once.
    DuplicateAromaticAtom(AtomId),
    /// One aromatic bond is listed more than once.
    DuplicateAromaticBond(BondId),
    /// One stereo element has more than one CIP descriptor assignment.
    DuplicateCipDescriptor(StereoElementId),
    /// Conjugation or its group partition is structurally inconsistent.
    InvalidDelocalization(DelocalizationViolation),
    /// An atom reference is not live.
    InvalidAtomId(AtomId),
    /// Valence assigns inferred hydrogens to an atom whose implicit count is
    /// fixed.
    InferredHydrogensOnFixedAtom(AtomId),
    /// A bond reference is not live.
    InvalidBondId(BondId),
    /// A stereo-element reference is not live.
    InvalidStereoElementId(StereoElementId),
    /// A descriptor uses a different stereo geometry than its represented
    /// focus.
    IncompatibleStereoDescriptor {
        /// The stereo element being described.
        element: StereoElementId,
        /// The incompatible descriptor.
        descriptor: StereoDescriptor,
    },
    /// Ring atom flags do not cover the molecule's exact stable atom slots.
    RingAtomSlotCountMismatch {
        /// Required molecule atom-slot count.
        expected: usize,
        /// Supplied flag count.
        actual: usize,
    },
    /// Ring bond flags do not cover the molecule's exact stable bond slots.
    RingBondSlotCountMismatch {
        /// Required molecule bond-slot count.
        expected: usize,
        /// Supplied flag count.
        actual: usize,
    },
    /// An installed ring is not a coherent simple graph cycle.
    MalformedRing {
        /// Zero-based ring position in the detached basis.
        ring: usize,
        /// Structural failure.
        reason: MalformedRingReason,
    },
    /// A ring atom is absent from installed membership.
    InconsistentRingAtomMembership(AtomId),
    /// A ring bond is absent from installed membership.
    InconsistentRingBondMembership(BondId),
    /// Membership marks an atom not covered by the installed basis.
    RingAtomMissingFromBasis(AtomId),
    /// Membership marks a bond not covered by the installed basis.
    RingBondMissingFromBasis(BondId),
}

/// A perception step failed: valence, rings, aromaticity, conjugation,
/// resonance, hybridization, resonance enumeration, or building and
/// installing a detached [`Perception`](crate::perception::Perception).
///
/// [`Self::step`] names the step and [`Self::kind`] what went wrong. A
/// failure of perception over a topology, such as
/// [`Topology::perceived`](crate::topology::Topology::perceived), also names
/// the molecule definition, [`Self::definition`]. Every failed operation
/// leaves the installed perception as it was.
#[derive(Debug, Clone, PartialEq)]
pub struct PerceptionError {
    step: PerceptionStep,
    kind: PerceptionErrorKind,
    /// The raw [`MoleculeDefinitionId`](crate::topology::MoleculeDefinitionId)
    /// of the failed definition, which this layer cannot name.
    definition: Option<u32>,
    detail: Detail,
}

/// The data of a kind that a `Copy` kind cannot carry.
#[derive(Debug, Clone, PartialEq)]
enum Detail {
    None,
    Violations(Box<[ValenceViolation]>),
    Bonds(Box<[BondId]>),
    Edit(Box<MoleculeError>),
    Publication(Box<MoleculePublicationError>),
}

impl PerceptionError {
    pub(crate) const fn new(step: PerceptionStep, kind: PerceptionErrorKind) -> Self {
        Self {
            step,
            kind,
            definition: None,
            detail: Detail::None,
        }
    }

    /// `step` needs the section of `prerequisite`, which is not installed.
    pub(crate) const fn missing(step: PerceptionStep, prerequisite: PerceptionStep) -> Self {
        Self::new(step, PerceptionErrorKind::Missing(prerequisite))
    }

    /// `step` read the unknown implicit hydrogen count of `atom`.
    pub(crate) const fn unknown_hydrogens(step: PerceptionStep, atom: AtomId) -> Self {
        Self::new(
            step,
            PerceptionErrorKind::UnknownHydrogenCount(UnknownHydrogenCount::new(atom)),
        )
    }

    /// `step` exceeded `limit`.
    pub(crate) const fn limit(step: PerceptionStep, limit: LimitExceeded) -> Self {
        Self::new(step, PerceptionErrorKind::LimitExceeded(limit))
    }

    /// The run's cancellation stopped `step`.
    pub(crate) const fn cancelled(step: PerceptionStep) -> Self {
        Self::new(step, PerceptionErrorKind::Cancelled(Cancelled))
    }

    /// The step of an install or a build of a detached perception failed.
    pub(crate) const fn install(kind: PerceptionErrorKind) -> Self {
        Self::new(PerceptionStep::Install, kind)
    }

    /// Strict valence validation found `violations`, one per atom.
    pub(crate) fn invalid_valence(violations: Vec<ValenceViolation>) -> Self {
        Self {
            detail: Detail::Violations(violations.into_boxed_slice()),
            ..Self::new(PerceptionStep::Valence, PerceptionErrorKind::InvalidValence)
        }
    }

    /// The candidate ring basis missed the cyclic `bonds`.
    pub(crate) fn incomplete_ring_coverage(bonds: Vec<BondId>) -> Self {
        Self {
            detail: Detail::Bonds(bonds.into_boxed_slice()),
            ..Self::new(
                PerceptionStep::Rings,
                PerceptionErrorKind::IncompleteRingCoverage,
            )
        }
    }

    /// Editing a resonance contributor failed with `error`.
    pub(crate) fn contributor_edit(error: MoleculeError) -> Self {
        Self {
            detail: Detail::Edit(Box::new(error)),
            ..Self::new(
                PerceptionStep::ResonanceStructures,
                PerceptionErrorKind::ContributorEdit,
            )
        }
    }

    /// Publishing a resonance contributor failed with `error`.
    pub(crate) fn contributor_publication(error: MoleculePublicationError) -> Self {
        Self {
            detail: Detail::Publication(Box::new(error)),
            ..Self::new(
                PerceptionStep::ResonanceStructures,
                PerceptionErrorKind::ContributorPublication,
            )
        }
    }

    /// The same failure, in the molecule definition whose raw ID is `raw`.
    pub(crate) const fn in_definition_raw(mut self, raw: u32) -> Self {
        self.definition = Some(raw);
        self
    }

    pub(crate) const fn definition_raw(&self) -> Option<u32> {
        self.definition
    }

    /// The step that failed.
    pub const fn step(&self) -> PerceptionStep {
        self.step
    }

    /// What went wrong.
    pub const fn kind(&self) -> PerceptionErrorKind {
        self.kind
    }

    /// Whether the run's cancellation stopped the step.
    pub const fn is_cancelled(&self) -> bool {
        matches!(self.kind, PerceptionErrorKind::Cancelled(_))
    }

    /// The atoms whose valence state is invalid, one violation each, for
    /// [`PerceptionErrorKind::InvalidValence`]; empty for any other kind.
    pub fn violations(&self) -> &[ValenceViolation] {
        match &self.detail {
            Detail::Violations(violations) => violations,
            _ => &[],
        }
    }

    /// The cyclic bonds that no perceived ring covers, for
    /// [`PerceptionErrorKind::IncompleteRingCoverage`]; empty for any other
    /// kind.
    pub fn uncovered_bonds(&self) -> &[BondId] {
        match &self.detail {
            Detail::Bonds(bonds) => bonds,
            _ => &[],
        }
    }

    /// Writes the leading sentence's subject, with the definition if any.
    fn write_operation(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.step.operation())?;
        self.write_definition(formatter)
    }

    /// Writes the step's leading clause, with the definition if any.
    fn write_lead(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.step.lead())?;
        self.write_definition(formatter)
    }

    fn write_definition(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.definition {
            Some(raw) => write!(formatter, " in molecule definition {raw}"),
            None => Ok(()),
        }
    }

    /// Writes a message that names no step. With a definition, the step and
    /// the definition lead its first sentence, so the message stays within
    /// two sentences.
    fn write_own(
        &self,
        formatter: &mut fmt::Formatter<'_>,
        message: fmt::Arguments<'_>,
    ) -> fmt::Result {
        if self.definition.is_none() {
            return formatter.write_fmt(message);
        }
        self.write_lead(formatter)?;
        formatter.write_str(" because ")?;
        let message = message.to_string();
        let mut chars = message.chars();
        match chars.next() {
            Some(first) => write!(formatter, "{}{}", first.to_lowercase(), chars.as_str()),
            None => Ok(()),
        }
    }
}

impl fmt::Display for PerceptionError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        use PerceptionErrorKind as Kind;
        match self.kind {
            Kind::Missing(prerequisite) => {
                self.write_lead(formatter)?;
                let noun = prerequisite.noun();
                write!(formatter, " without {noun}. Perceive {noun} first.")
            }
            Kind::UnknownHydrogenCount(unknown) => {
                self.write_lead(formatter)?;
                write!(
                    formatter,
                    " because the hydrogen count of {} is unknown. Perceive valence first, with permissive validation if strict validation fails.",
                    unknown.atom()
                )
            }
            Kind::InvalidValence => {
                self.write_lead(formatter)?;
                match self.violations() {
                    [] => formatter.write_str(". The valence state is invalid."),
                    [issue] => write!(formatter, ". {issue}"),
                    [issue, ..] => write!(
                        formatter,
                        " because {} atoms have an invalid valence state. {issue}",
                        self.violations().len()
                    ),
                }
            }
            Kind::LimitExceeded(limit) => {
                self.write_operation(formatter)?;
                write!(formatter, " exceeded its {}.", limit.describe())
            }
            Kind::Cancelled(_) => {
                self.write_operation(formatter)?;
                formatter.write_str(" stopped.")
            }
            Kind::IncompleteRingCoverage => {
                self.write_operation(formatter)?;
                match self.uncovered_bonds() {
                    [] => formatter.write_str(" missed cyclic bonds."),
                    [bond] => write!(formatter, " missed cyclic {bond}."),
                    [first, ..] => write!(
                        formatter,
                        " missed {} cyclic bonds. The first is {first}.",
                        self.uncovered_bonds().len()
                    ),
                }
            }
            Kind::IncompatibleRingBasis => {
                formatter.write_str("Cannot perceive MDL aromaticity")?;
                self.write_definition(formatter)?;
                formatter.write_str(". The installed rings are not an SSSR ring set.")
            }
            Kind::UndirectedDativeBond {
                bond,
                atoms: [a, b],
            } => {
                self.write_lead(formatter)?;
                write!(
                    formatter,
                    ". The dative {bond} between {a} and {b} does not join exactly one metal."
                )
            }
            Kind::UnsupportedBond(bond) => {
                self.write_operation(formatter)?;
                write!(formatter, " does not support {bond}.")
            }
            Kind::InvalidElectronCount => {
                self.write_operation(formatter)?;
                formatter.write_str(" reached an impossible electron count.")
            }
            Kind::InvalidStructureLimit => self.write_own(
                formatter,
                format_args!("The resonance structure limit is 1. Use 0 or at least 2."),
            ),
            Kind::ContributorOutOfRange(error) => {
                self.write_own(formatter, format_args!("{error}"))
            }
            Kind::ContributorEdit => self.write_own(
                formatter,
                format_args!("The resonance contributor cannot be edited."),
            ),
            Kind::ContributorPublication => self.write_own(
                formatter,
                format_args!("The resonance contributor cannot be published."),
            ),
            Kind::DuplicateConjugationMember => self.write_own(
                formatter,
                format_args!("A conjugation member is listed twice."),
            ),
            Kind::ComponentCapacityExceeded(component) => {
                self.write_own(formatter, format_args!("There are too many {component}."))
            }
            Kind::DuplicateInferredHydrogen(atom) => self.write_own(
                formatter,
                format_args!("The inferred hydrogens of {atom} are assigned twice."),
            ),
            Kind::DuplicateAromaticAtom(atom) => {
                self.write_own(formatter, format_args!("Aromatic {atom} is listed twice."))
            }
            Kind::DuplicateAromaticBond(bond) => {
                self.write_own(formatter, format_args!("Aromatic {bond} is listed twice."))
            }
            Kind::DuplicateCipDescriptor(element) => self.write_own(
                formatter,
                format_args!("The CIP descriptor of {element} is assigned twice."),
            ),
            Kind::InvalidDelocalization(violation) => {
                self.write_own(formatter, format_args!("{violation}"))
            }
            Kind::InvalidAtomId(atom) => self.write_own(
                formatter,
                format_args!("Perception names a missing {atom}."),
            ),
            Kind::InferredHydrogensOnFixedAtom(atom) => self.write_own(
                formatter,
                format_args!(
                    "Perception infers hydrogens on {atom}. Its implicit hydrogen count is fixed."
                ),
            ),
            Kind::InvalidBondId(bond) => self.write_own(
                formatter,
                format_args!("Perception names a missing {bond}."),
            ),
            Kind::InvalidStereoElementId(element) => self.write_own(
                formatter,
                format_args!("Perception names a missing {element}."),
            ),
            Kind::IncompatibleStereoDescriptor {
                element,
                descriptor,
            } => self.write_own(
                formatter,
                format_args!("The CIP descriptor {descriptor} does not apply to {element}."),
            ),
            Kind::RingAtomSlotCountMismatch { expected, actual } => self.write_own(
                formatter,
                format_args!(
                    "Ring perception has {actual} atom slots. The molecule has {expected}."
                ),
            ),
            Kind::RingBondSlotCountMismatch { expected, actual } => self.write_own(
                formatter,
                format_args!(
                    "Ring perception has {actual} bond slots. The molecule has {expected}."
                ),
            ),
            Kind::MalformedRing { ring, reason } => self.write_own(
                formatter,
                format_args!("Installed ring {ring} is malformed: {reason}."),
            ),
            Kind::InconsistentRingAtomMembership(atom) => self.write_own(
                formatter,
                format_args!(
                    "{} is in an installed ring and not marked as a ring atom.",
                    Capitalized(atom)
                ),
            ),
            Kind::InconsistentRingBondMembership(bond) => self.write_own(
                formatter,
                format_args!(
                    "{} is in an installed ring and not marked as a ring bond.",
                    Capitalized(bond)
                ),
            ),
            Kind::RingAtomMissingFromBasis(atom) => self.write_own(
                formatter,
                format_args!(
                    "{} is marked as a ring atom and is in no installed ring.",
                    Capitalized(atom)
                ),
            ),
            Kind::RingBondMissingFromBasis(bond) => self.write_own(
                formatter,
                format_args!(
                    "{} is marked as a ring bond and is in no installed ring.",
                    Capitalized(bond)
                ),
            ),
        }
    }
}

impl std::error::Error for PerceptionError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match (&self.kind, &self.detail) {
            (PerceptionErrorKind::Cancelled(cancelled), _) => Some(cancelled),
            (_, Detail::Edit(error)) => Some(error.as_ref()),
            (_, Detail::Publication(error)) => Some(error.as_ref()),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{PerceptionError, PerceptionErrorKind as Kind};
    use crate::molecule::valence_model::ValenceViolation;
    use crate::molecule::AtomId;

    #[test]
    fn messages_with_a_definition_or_several_violations_keep_two_sentences() {
        let fixed = PerceptionError::install(Kind::InferredHydrogensOnFixedAtom(AtomId::new(2)));
        assert_eq!(
            fixed.clone().to_string(),
            "Perception infers hydrogens on atom 2. Its implicit hydrogen count is fixed."
        );
        assert_eq!(
            fixed.in_definition_raw(3).to_string(),
            "Cannot install perception in molecule definition 3 because perception infers \
             hydrogens on atom 2. Its implicit hydrogen count is fixed."
        );
        let exceeded = |atom| ValenceViolation::ValenceExceeded {
            atom: AtomId::new(atom),
            explicit_valence: 5,
            max_allowed: 3,
        };
        assert_eq!(
            PerceptionError::invalid_valence(vec![exceeded(4), exceeded(7)]).to_string(),
            "Cannot perceive valence because 2 atoms have an invalid valence state. \
             Atom 4 has valence 5, more than the allowed 3."
        );
    }
}
