//! The one error of the perception area.

use std::fmt;

use crate::failure::{Cancelled, IndexOutOfRange, LimitExceeded};
use crate::molecule::valence_model::ValenceViolation;
use crate::molecule::UnknownHydrogenCount;
use crate::topology::TopologyEditError;
use crate::topology::{AtomIndex, BondIndex};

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
    /// [`Topology::perceive`](crate::topology::Topology::perceive) installs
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
    /// [`Topology::perceive_with`](crate::topology::Topology::perceive_with),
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
        bond: BondIndex,
        /// Its endpoints, in the bond's order.
        atoms: [AtomIndex; 2],
    },
    /// A resonance group contains a bond that enumeration does not support.
    UnsupportedBond(BondIndex),
    /// Enumeration reached an impossible electron count, or a contributor's
    /// implicit hydrogen count does not fit a fixed count.
    InvalidElectronCount,
    /// [`ResonanceOptions::max_structures`](crate::perception::resonance::ResonanceOptions::max_structures)
    /// is one; RDKit-compatible enumeration needs zero or at least two.
    InvalidStructureLimit,
    /// No resonance contributor has this index.
    ContributorOutOfRange(IndexOutOfRange),
    /// Editing a resonance contributor's molecule failed. The source is the
    /// [`TopologyEditError`].
    ContributorEdit,
    /// Publishing a resonance contributor's molecule failed. The source is
    /// the [`TopologyEditError`].
    ContributorPublication,
}

/// A perception step failed: valence, rings, aromaticity, conjugation,
/// resonance, hybridization, or resonance enumeration.
///
/// [`Self::step`] names the step and [`Self::kind`] what went wrong. A
/// failure of perception over a topology, such as
/// [`Topology::perceived`](crate::topology::Topology::perceived), also names
/// the molecule, [`Self::molecule`]. Every failed operation
/// leaves the installed perception as it was.
#[derive(Debug, Clone, PartialEq)]
pub struct PerceptionError {
    step: PerceptionStep,
    kind: PerceptionErrorKind,
    /// The index of the failed molecule in its topology.
    molecule: Option<u32>,
    detail: Detail,
}

/// The data of a kind that a `Copy` kind cannot carry.
#[derive(Debug, Clone, PartialEq)]
enum Detail {
    None,
    Violations(Box<[ValenceViolation]>),
    Bonds(Box<[BondIndex]>),
    Edit(Box<TopologyEditError>),
    Publication(Box<TopologyEditError>),
}

impl PerceptionError {
    pub(crate) const fn new(step: PerceptionStep, kind: PerceptionErrorKind) -> Self {
        Self {
            step,
            kind,
            molecule: None,
            detail: Detail::None,
        }
    }

    /// `step` needs the section of `prerequisite`, which is not installed.
    pub(crate) const fn missing(step: PerceptionStep, prerequisite: PerceptionStep) -> Self {
        Self::new(step, PerceptionErrorKind::Missing(prerequisite))
    }

    /// `step` read the unknown implicit hydrogen count of `atom`.
    pub(crate) const fn unknown_hydrogens(step: PerceptionStep, atom: AtomIndex) -> Self {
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

    /// Strict valence validation found `violations`, one per atom.
    pub(crate) fn invalid_valence(violations: Vec<ValenceViolation>) -> Self {
        Self {
            detail: Detail::Violations(violations.into_boxed_slice()),
            ..Self::new(PerceptionStep::Valence, PerceptionErrorKind::InvalidValence)
        }
    }

    /// The candidate ring basis missed the cyclic `bonds`.
    pub(crate) fn incomplete_ring_coverage(bonds: Vec<BondIndex>) -> Self {
        Self {
            detail: Detail::Bonds(bonds.into_boxed_slice()),
            ..Self::new(
                PerceptionStep::Rings,
                PerceptionErrorKind::IncompleteRingCoverage,
            )
        }
    }

    /// Editing a resonance contributor failed with `error`.
    pub(crate) fn contributor_edit(error: TopologyEditError) -> Self {
        Self {
            detail: Detail::Edit(Box::new(error)),
            ..Self::new(
                PerceptionStep::ResonanceStructures,
                PerceptionErrorKind::ContributorEdit,
            )
        }
    }

    /// Publishing a resonance contributor failed with `error`.
    pub(crate) fn contributor_publication(error: TopologyEditError) -> Self {
        Self {
            detail: Detail::Publication(Box::new(error)),
            ..Self::new(
                PerceptionStep::ResonanceStructures,
                PerceptionErrorKind::ContributorPublication,
            )
        }
    }

    /// The same failure, in the molecule of index `molecule` of a topology
    /// whose atoms and bonds `atoms` and `bonds` are, by this failure's
    /// indices.
    pub(crate) fn in_molecule(
        self,
        molecule: usize,
        atoms: &[AtomIndex],
        bonds: &[BondIndex],
    ) -> Self {
        let mut error = self.mapped(atoms, bonds);
        error.molecule = u32::try_from(molecule).ok();
        error
    }

    /// The same failure with its atoms and bonds renamed: this failure's
    /// atom `k` is `atoms[k]` and its bond `k` is `bonds[k]`. A caller that
    /// perceives a copy, such as one from
    /// [`Molecule::to_topology`](crate::topology::Molecule::to_topology),
    /// renames its failures to the source's atoms with it.
    ///
    /// # Panics
    ///
    /// When the failure names an atom or bond beyond `atoms` or `bonds`.
    pub fn mapped(mut self, atoms: &[AtomIndex], bonds: &[BondIndex]) -> Self {
        self.detail = match self.detail {
            Detail::Violations(violations) => Detail::Violations(
                violations
                    .into_vec()
                    .into_iter()
                    .map(|violation| {
                        let atom = atoms[violation.atom().index()];
                        violation.with_atom(atom)
                    })
                    .collect(),
            ),
            Detail::Bonds(found) => {
                Detail::Bonds(found.iter().map(|bond| bonds[bond.index()]).collect())
            }
            other => other,
        };
        self.kind = match self.kind {
            PerceptionErrorKind::UnknownHydrogenCount(unknown) => {
                PerceptionErrorKind::UnknownHydrogenCount(UnknownHydrogenCount::new(
                    atoms[unknown.atom().index()],
                ))
            }
            PerceptionErrorKind::UndirectedDativeBond {
                bond,
                atoms: [a, b],
            } => PerceptionErrorKind::UndirectedDativeBond {
                bond: bonds[bond.index()],
                atoms: [atoms[a.index()], atoms[b.index()]],
            },
            PerceptionErrorKind::UnsupportedBond(bond) => {
                PerceptionErrorKind::UnsupportedBond(bonds[bond.index()])
            }
            other => other,
        };
        self
    }

    /// The molecule whose perception failed, by its index in the topology,
    /// when perception ran over a topology of several molecules; `None`
    /// otherwise.
    pub fn molecule(&self) -> Option<usize> {
        self.molecule.map(|molecule| molecule as usize)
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
    pub fn uncovered_bonds(&self) -> &[BondIndex] {
        match &self.detail {
            Detail::Bonds(bonds) => bonds,
            _ => &[],
        }
    }

    /// Writes the leading sentence's subject, with the molecule if any.
    fn write_operation(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.step.operation())?;
        self.write_molecule(formatter)
    }

    /// Writes the step's leading clause, with the molecule if any.
    fn write_lead(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.step.lead())?;
        self.write_molecule(formatter)
    }

    fn write_molecule(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.molecule {
            Some(raw) => write!(formatter, " in molecule {raw}"),
            None => Ok(()),
        }
    }

    /// Writes a message that names no step after the step's leading clause,
    /// so the first sentence says what failed with or without a molecule.
    fn write_own(
        &self,
        formatter: &mut fmt::Formatter<'_>,
        message: fmt::Arguments<'_>,
    ) -> fmt::Result {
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
                self.write_molecule(formatter)?;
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
mod tests;
