use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::topology::{AtomIndex, Topology};

mod labels;
mod sequence;

pub use labels::{AmbiguousLabel, AtomLabel, LabelCorrespondence, LabelScheme};
pub use sequence::SequenceCorrespondence;

/// Ordered, one-to-one atom pairs for comparing two topology layouts.
///
/// Pairs associate moving atoms with reference atoms. They may cover a subset
/// of either side and keep caller order, which weights follow. This is a
/// geometric correspondence, not chemical equivalence or a mapping for
/// transferring topology or annotations.
///
/// Pairs come from the caller ([`Self::from_pairs`]), from atom order when
/// both sides have one layout ([`Self::from_same_layout`]), from equal
/// hierarchy labels: chain, residue number, insertion code, and atom name
/// ([`Self::from_labels`]), or from aligned chain sequences and atom names
/// ([`Self::from_sequence`]).
///
/// Reuse it across structures or frames sharing its two topology layouts.
/// After an operation publishes a new topology (perception included), build a
/// new correspondence for it.
#[derive(Debug, Clone)]
pub struct AtomCorrespondence {
    moving: Arc<Topology>,
    reference: Arc<Topology>,
    pairs: Vec<(AtomIndex, AtomIndex)>,
}

impl AtomCorrespondence {
    /// Validates explicit moving/reference atom pairs without sorting them.
    ///
    /// Each atom must exist on its side and occur there at most once.
    /// Elements and bonding are not compared. Empty or short correspondences
    /// are allowed; each calculation enforces its own minimum.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::InvalidAtom`] when an atom is absent from its
    /// side's topology, and [`AnalysisErrorKind::DuplicateAtom`] when an
    /// atom repeats on its side; both name the first offending pair.
    pub fn from_pairs(
        moving: impl Into<Arc<Topology>>,
        reference: impl Into<Arc<Topology>>,
        pairs: impl IntoIterator<Item = (AtomIndex, AtomIndex)>,
    ) -> Result<Self, AnalysisError> {
        let moving = &moving.into();
        let reference = &reference.into();
        let mut moving_seen = BTreeSet::new();
        let mut reference_seen = BTreeSet::new();
        let mut indices = Vec::new();
        for (pair_index, (moving_atom, reference_atom)) in pairs.into_iter().enumerate() {
            let resolve = |side, topology: &Topology, atom, seen: &mut BTreeSet<_>| {
                if topology.atom(atom).is_none() {
                    return Err(AnalysisError::new(
                        AnalysisErrorKind::InvalidAtom {
                            side,
                            pair_index,
                            atom,
                        },
                        format!(
                            "Atom pair {pair_index} names {atom}. The {side} topology has no such atom."
                        ),
                    ));
                }
                if !seen.insert(atom) {
                    return Err(AnalysisError::new(
                        AnalysisErrorKind::DuplicateAtom {
                            side,
                            pair_index,
                            atom,
                        },
                        format!("Atom pair {pair_index} repeats the {side} {atom}."),
                    ));
                }
                Ok(atom)
            };
            let left = resolve(
                CorrespondenceSide::Moving,
                moving,
                moving_atom,
                &mut moving_seen,
            )?;
            let right = resolve(
                CorrespondenceSide::Reference,
                reference,
                reference_atom,
                &mut reference_seen,
            )?;
            indices.push((left, right));
        }
        Ok(Self {
            moving: Arc::clone(moving),
            reference: Arc::clone(reference),
            pairs: indices,
        })
    }

    /// Pairs all atoms by index when the topologies share a layout
    /// ([`Topology::shares_layout`]) or are equal: the same atoms, bonds,
    /// stereo, and hierarchy, in order.
    ///
    /// Suits independent imports of one record. It does not infer
    /// isomorphism, reorder atoms, or resolve symmetry. Perception, properties
    /// and coordinates do not affect layout matching.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::LayoutMismatch`] when the two topologies do
    /// not have the same layout.
    pub fn from_same_layout(
        moving: impl Into<Arc<Topology>>,
        reference: impl Into<Arc<Topology>>,
    ) -> Result<Self, AnalysisError> {
        let moving = &moving.into();
        let reference = &reference.into();
        if !moving.shares_layout(reference) && **moving != **reference {
            return Err(AnalysisError::new(
                AnalysisErrorKind::LayoutMismatch,
                "The moving and reference topologies have different layouts. Give explicit atom pairs.",
            ));
        }
        Ok(Self {
            moving: Arc::clone(moving),
            reference: Arc::clone(reference),
            pairs: moving.atom_indices().map(|atom| (atom, atom)).collect(),
        })
    }

    /// The topology the moving atoms belong to.
    pub fn moving_topology(&self) -> &Topology {
        &self.moving
    }

    /// The topology the reference atoms belong to.
    pub fn reference_topology(&self) -> &Topology {
        &self.reference
    }

    /// Number of atom pairs.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Whether there are no atom pairs.
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// Moving/reference atom pairs in caller order, bound to this value's
    /// topologies; check [`Self::ensure_compatible`] before indexing another
    /// owner's arrays.
    pub fn index_pairs(&self) -> &[(AtomIndex, AtomIndex)] {
        &self.pairs
    }

    /// Checks, independently on each side, that a topology shares the layout
    /// of the one this correspondence was built for
    /// ([`Topology::shares_layout`]).
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::TopologyMismatch`] naming the first side,
    /// [`TopologyMismatch::Moving`] then [`TopologyMismatch::Reference`],
    /// whose topology does not share the layout.
    pub fn ensure_compatible(
        &self,
        moving: &Topology,
        reference: &Topology,
    ) -> Result<(), AnalysisError> {
        for (side, expected, actual) in [
            (TopologyMismatch::Moving, self.moving.as_ref(), moving),
            (
                TopologyMismatch::Reference,
                self.reference.as_ref(),
                reference,
            ),
        ] {
            if !expected.shares_layout(actual) {
                return Err(AnalysisError::topology_mismatch(side));
            }
        }
        Ok(())
    }
}

/// The side of a correspondence an error names. Closed: there are exactly
/// two sides.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CorrespondenceSide {
    /// The moving side, whose coordinates are fitted.
    Moving,
    /// The reference side, which stays fixed.
    Reference,
}

/// The error of hierarchy labels of `side` that name more than one selected
/// atom: the first three labels, and how many more there are.
fn ambiguous_labels(side: CorrespondenceSide, labels: Vec<AmbiguousLabel>) -> AnalysisError {
    let mut message = match labels.len() {
        1 => format!("A {side} label names more than one selected atom:"),
        count => format!("{count} {side} labels name more than one selected atom:"),
    };
    for (position, label) in labels.iter().take(3).enumerate() {
        let separator = if position == 0 { " " } else { "; " };
        message.push_str(&format!("{separator}{label}"));
    }
    if labels.len() > 3 {
        message.push_str(&format!("; and {} more", labels.len() - 3));
    }
    message.push('.');
    AnalysisError::new(AnalysisErrorKind::AmbiguousLabels { side, labels }, message)
}

impl fmt::Display for CorrespondenceSide {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Moving => "moving",
            Self::Reference => "reference",
        })
    }
}
