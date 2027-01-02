//! A failure of chemistry: perception, hydrogens, preparation, stereo, bond
//! orders, charges, descriptors, standardization, tautomers and substructure
//! queries.

use crate::charges::ChargeModelName;
use crate::perception::PerceptionStep;
use crate::query::{QueryAtomId, QueryBondId, QueryStereoViolation};
use crate::stereo::cip::CipAssignmentFailure;
use crate::stereo::marks::MarkIssue;
use crate::substructure::{QueryPerception, SubstructureMatchWork};
use kekule_core::diagnostics::error_type;
use kekule_core::diagnostics::{
    GeometryError, IndexOutOfRange, LengthMismatch, LimitExceeded, TopologyMismatch,
};
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::topology::{AtomIndex, BondIndex};
use kekule_core::units::Charge;
use kekule_core::{diagnostics::UnknownHydrogenCount, molecule::Element, stereo::StereoElementId};

error_type!(
    /// A failure of chemistry: perception, hydrogens, preparation, stereo, bond
    /// orders, charges, descriptors, standardization, tautomers and
    /// substructure queries. [`kind`](ChemistryError::kind) classifies what a
    /// caller can act on, the `Display` text is the message, and `source()` is
    /// the typed cause.
    ChemistryError,
    ChemistryErrorKind
);

/// What kind of chemistry failed.
///
/// A kind that names atoms, bonds, counts or limits carries them; the
/// message names the operation, the step and the molecule.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ChemistryErrorKind {
    /// A work limit was exceeded; nothing partial is returned.
    Limit(LimitExceeded),
    /// The [`Cancellation`](kekule_core::diagnostics::Cancellation) of the
    /// options stopped the operation; the source is
    /// [`Cancelled`](kekule_core::diagnostics::Cancelled).
    Cancelled,
    /// An input does not hold one item per atom, charge or molecule.
    LengthMismatch(LengthMismatch),
    /// A perception or input was computed for a topology of another layout.
    TopologyMismatch(TopologyMismatch),
    /// An index names no item, such as a resonance contributor.
    IndexOutOfRange(IndexOutOfRange),
    /// An atom's implicit hydrogen count is inferred and not perceived.
    UnknownHydrogenCount(UnknownHydrogenCount),
    /// An option value is invalid, such as a zero search limit.
    InvalidOption,
    /// Building or editing a topology failed; the source is the edit error.
    Edit,
    /// Perceiving a molecule failed; the source is the perception error.
    Perception,
    /// The operation needs a section the perception does not have.
    MissingPerception(PerceptionStep),
    /// Strict valence validation found atoms with an invalid valence state,
    /// one violation per atom.
    InvalidValence(Box<[ValenceViolation]>),
    /// The candidate ring basis missed these cyclic bonds.
    IncompleteRingCoverage(Box<[BondIndex]>),
    /// MDL aromaticity needs an SSSR-like ring set, not fallback cycles.
    IncompatibleRingBasis,
    /// A dative bond joins two metals or two non-metals, so its acceptor is
    /// unknown.
    UndirectedDativeBond {
        /// The dative bond.
        bond: BondIndex,
        /// Its endpoints, in the bond's order.
        atoms: [AtomIndex; 2],
    },
    /// Resonance enumeration does not support this bond of a resonance
    /// group.
    UnsupportedBond(BondIndex),
    /// Resonance enumeration reached an impossible electron count.
    InvalidElectronCount,
    /// The aromatic bonds of the component of this atom have no Kekulé form.
    NoKekuleForm(AtomIndex),
    /// An atom would need more hydrogens than its count can store.
    HydrogenCountOverflow {
        /// The atom.
        atom: AtomIndex,
        /// The required count.
        count: usize,
    },
    /// A stereo element names an implicit hydrogen that its atom's hydrogen
    /// count does not hold.
    InconsistentStereoHydrogen {
        /// The stereo element.
        element: StereoElementId,
        /// The atom.
        atom: AtomIndex,
    },
    /// An axis cannot make its implicit-hydrogen carrier explicit.
    UnsupportedImplicitAxisHydrogen {
        /// The stereo element.
        element: StereoElementId,
    },
    /// Charge separation changed the molecule's total charge.
    ChargeChanged {
        /// The input's total charge.
        before: i64,
        /// The separated copy's total charge.
        after: i64,
    },
    /// These atoms have implicit hydrogens; add them as explicit atoms.
    ImplicitHydrogens(Box<[AtomIndex]>),
    /// These atoms are radicals, which the policy rejects.
    Radicals(Box<[AtomIndex]>),
    /// The represented stereo is invalid; the source lists the violations.
    InvalidStereo,
    /// A structure's coordinates were rejected: an atom has none, or a
    /// measurement of them is undefined. The payload is that error.
    Geometry(GeometryError),
    /// CIP ranking cannot order the ligands.
    UnresolvedPriority,
    /// CIP assignment failed; every failure, the first in the message.
    CipAssignment(Vec<CipAssignmentFailure>),
    /// The atom at this 0-based place in the listed atoms is not in the
    /// topology, or is listed twice.
    InvalidListedAtom(usize),
    /// The charge of an atom is not finite.
    NonFiniteCharge(AtomIndex),
    /// The charges of a molecule do not sum to its formal charge.
    ChargeSum {
        /// The molecule, by its index in the topology.
        molecule: usize,
        /// The sum of its charges.
        sum: Charge,
        /// Its formal charge, in elementary charges.
        formal: i64,
    },
    /// A charge model failed; the source is the model's failure.
    ChargeModel {
        /// The molecule the model failed on, by its index in the topology.
        molecule: Option<usize>,
    },
    /// These atoms have no parameters in the charge model.
    Unparameterized {
        /// The model.
        model: ChargeModelName,
        /// The atoms, in index order.
        atoms: Box<[AtomIndex]>,
    },
    /// The molecule's charge model energy has no minimum.
    NoMinimum,
    /// AME 2020 has no atomic mass for an atom's isotope.
    UnknownIsotope {
        /// The labeled atom.
        atom: AtomIndex,
        /// The atom's element.
        element: Element,
        /// The asserted mass number.
        mass_number: u16,
    },
    /// CIAAW has no standard atomic weight for an atom's element.
    MissingStandardAtomicWeight {
        /// The atom.
        atom: AtomIndex,
        /// Its element.
        element: Element,
    },
    /// CIAAW lists no naturally occurring isotope of an atom's element.
    MissingNaturalIsotope {
        /// The atom.
        atom: AtomIndex,
        /// Its element.
        element: Element,
    },
    /// A formula count is too large.
    CountOverflow {
        /// The element whose count overflowed.
        element: Element,
        /// The isotope label counted, or `None` for unlabelled atoms.
        mass_number: Option<u16>,
    },
    /// The molecular mass is too large.
    MassOverflow,
    /// Matching substructure rules failed; the source is the match error.
    Match,
    /// The molecule names no such atom.
    MissingAtom(AtomIndex),
    /// Counting a molecule's hydrogens failed; the source is the hydrogen
    /// error.
    Hydrogens,
    /// A tautomer has no canonical SMILES to compare it by; the source is
    /// the format error.
    Identity,
    /// The query graph has no atoms.
    EmptyQuery,
    /// A query atom ID names no atom of the query.
    MissingQueryAtom(QueryAtomId),
    /// A query bond ID names no bond of the query.
    MissingQueryBond(QueryBondId),
    /// A query stereo constraint or group is invalid.
    InvalidQueryStereo(QueryStereoViolation),
    /// A query bond would join an atom to itself.
    QuerySelfBond(QueryAtomId),
    /// The two query atoms are already bonded.
    DuplicateQueryBond {
        /// The first atom.
        a: QueryAtomId,
        /// The second atom.
        b: QueryAtomId,
    },
    /// The target's perception lacks a section the query needs.
    MissingTargetPerception(QueryPerception),
    /// The target's perception cannot answer the query.
    IncompatiblePerception(QueryPerception),
    /// A substructure search exceeded a bound after this work.
    SubstructureLimit {
        /// The exceeded bound.
        limit: LimitExceeded,
        /// The work done before the bound was exceeded.
        work: SubstructureMatchWork,
    },
    /// A tagged query has no tagged atom.
    MissingTags,
    /// An atom tag is zero; tags are positive.
    ZeroTag,
    /// Two query atoms carry this tag.
    DuplicateTag(u32),
    /// A mapping does not have the query's atom count.
    MappingSize,
    /// Source stereo marks cannot be read; every issue, the first in the
    /// message.
    StereoMarks(Vec<MarkIssue>),
}

impl ChemistryError {
    /// A topology mismatch, with the payload's text.
    pub(crate) fn topology_mismatch(mismatch: TopologyMismatch) -> Self {
        Self::new(
            ChemistryErrorKind::TopologyMismatch(mismatch),
            mismatch.to_string(),
        )
    }

    /// A rejected geometry, with the payload's text and cause.
    pub(crate) fn geometry(error: GeometryError) -> Self {
        let message = error.to_string();
        Self::new(ChemistryErrorKind::Geometry(error.clone()), message).with_source(error)
    }

    /// A length mismatch, with the payload's text.
    pub(crate) fn length_mismatch(mismatch: LengthMismatch) -> Self {
        Self::new(
            ChemistryErrorKind::LengthMismatch(mismatch),
            mismatch.to_string(),
        )
    }

    /// An unknown implicit hydrogen count, with the payload's text.
    pub(crate) fn unknown_hydrogen_count(unknown: UnknownHydrogenCount) -> Self {
        Self::new(
            ChemistryErrorKind::UnknownHydrogenCount(unknown),
            unknown.to_string(),
        )
    }

    /// The message, which `Display` writes.
    pub(crate) fn message(&self) -> &str {
        &self.0.message
    }

    /// The same error, with its kind and message replaced and its source
    /// kept.
    pub(crate) fn rewritten(mut self, kind: ChemistryErrorKind, message: String) -> Self {
        self.0.kind = kind;
        self.0.message = message;
        self
    }

    /// The same failure with its atoms and bonds renamed: this failure's
    /// atom `k` is `atoms[k]` and its bond `k` is `bonds[k]`. A caller that
    /// perceives or prepares a copy, such as one from
    /// [`Molecule::to_topology`](kekule_core::topology::Molecule::to_topology),
    /// renames its failures to the source's atoms with it. The kind's atoms
    /// and bonds and the message change; the source does not.
    ///
    /// # Panics
    ///
    /// When the failure names an atom or bond beyond `atoms` or `bonds`.
    #[must_use]
    pub fn mapped(self, atoms: &[AtomIndex], bonds: &[BondIndex]) -> Self {
        let Some(old) = index_text(self.kind()) else {
            return self;
        };
        let kind = mapped_kind(self.kind().clone(), atoms, bonds);
        let new = index_text(&kind).expect("a renamed kind still names atoms or bonds");
        let Some(lead) = self.message().strip_suffix(old.as_str()) else {
            debug_assert!(false, "a message ends with its kind's atoms and bonds");
            return self;
        };
        let message = format!("{lead}{new}");
        self.rewritten(kind, message)
    }
}

/// The part of a message that names the kind's atoms and bonds, through its
/// end; `None` for a kind that names none.
fn index_text(kind: &ChemistryErrorKind) -> Option<String> {
    use crate::perception::error as perception;
    use ChemistryErrorKind as Kind;
    Some(match kind {
        Kind::UnknownHydrogenCount(unknown) => perception::unknown_hydrogens_text(unknown.atom()),
        Kind::InvalidValence(violations) => perception::invalid_valence_text(violations),
        Kind::IncompleteRingCoverage(bonds) => perception::ring_coverage_text(bonds),
        Kind::UndirectedDativeBond { bond, atoms } => {
            perception::undirected_dative_text(*bond, *atoms)
        }
        Kind::UnsupportedBond(bond) => perception::unsupported_bond_text(*bond),
        Kind::ImplicitHydrogens(atoms) => crate::perception::implicit_hydrogens_message(atoms),
        Kind::Radicals(atoms) => crate::perception::radicals_message(atoms),
        Kind::Unparameterized { model, atoms } => {
            crate::charges::unparameterized_message(model, atoms)
        }
        _ => return None,
    })
}

/// `kind` with its atom `k` renamed `atoms[k]` and its bond `k` renamed
/// `bonds[k]`.
fn mapped_kind(
    kind: ChemistryErrorKind,
    atoms: &[AtomIndex],
    bonds: &[BondIndex],
) -> ChemistryErrorKind {
    use ChemistryErrorKind as Kind;
    let atom = |atom: AtomIndex| atoms[atom.index()];
    let bond = |bond: BondIndex| bonds[bond.index()];
    let all =
        |local: Box<[AtomIndex]>| -> Box<[AtomIndex]> { local.iter().map(|&a| atom(a)).collect() };
    match kind {
        Kind::UnknownHydrogenCount(unknown) => {
            Kind::UnknownHydrogenCount(UnknownHydrogenCount::new(atom(unknown.atom())))
        }
        Kind::InvalidValence(violations) => Kind::InvalidValence(
            violations
                .into_vec()
                .into_iter()
                .map(|violation| {
                    let renamed = atom(violation.atom());
                    violation.with_atom(renamed)
                })
                .collect(),
        ),
        Kind::IncompleteRingCoverage(found) => {
            Kind::IncompleteRingCoverage(found.iter().map(|&b| bond(b)).collect())
        }
        Kind::UndirectedDativeBond {
            bond: dative,
            atoms: [a, b],
        } => Kind::UndirectedDativeBond {
            bond: bond(dative),
            atoms: [atom(a), atom(b)],
        },
        Kind::UnsupportedBond(unsupported) => Kind::UnsupportedBond(bond(unsupported)),
        Kind::ImplicitHydrogens(local) => Kind::ImplicitHydrogens(all(local)),
        Kind::Radicals(local) => Kind::Radicals(all(local)),
        Kind::Unparameterized {
            model,
            atoms: local,
        } => Kind::Unparameterized {
            model,
            atoms: all(local),
        },
        other => other,
    }
}
