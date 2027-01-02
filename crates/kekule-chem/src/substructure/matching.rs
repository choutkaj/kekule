//! Matching options, results and failures, and the matcher over one molecule
//! or a topology.
use std::fmt;

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use crate::query::{QueryAtomId, QueryGraph};
use kekule_core::diagnostics::{LimitExceeded, Resource};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::{LayoutId, Topology};

mod engine;
mod prepared;
mod selection;
mod stereo;
pub use prepared::{PreparedTarget, TaggedQuery, TupleMode};
pub use selection::selection_of_matches;

/// Absolute query-size ceiling for the recursive bounded matcher.
pub const MAX_SUBSTRUCTURE_QUERY_ATOMS: usize = 256;

/// Resource bounds and match semantics for substructure search.
///
/// [`Default`] gives fixed bounds, keeps one match per target atom set, and
/// matches stereo by local parity only. Every bound must be positive, and
/// [`Self::max_query_atoms`] at most [`MAX_SUBSTRUCTURE_QUERY_ATOMS`]; the
/// matching operations check this when they run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SubstructureMatchOptions {
    /// Maximum matches. Enumeration with `all`, `visit`, or
    /// [`TaggedQuery::find_matches`] reports exceeding it as
    /// [`SubstructureLimit`](ChemistryErrorKind::SubstructureLimit); `first`
    /// stops at one match.
    pub max_matches: usize,
    /// Maximum candidate assignments visited by backtracking.
    pub max_search_states: usize,
    /// Maximum query size accepted by the recursive search, at most
    /// [`MAX_SUBSTRUCTURE_QUERY_ATOMS`].
    pub max_query_atoms: usize,
    /// Maximum query-atom by target-atom compatibility matrix size.
    pub max_candidate_pairs: usize,
    /// Collapse query-automorphism duplicates by target atom set.
    pub uniquify: bool,
    /// Honor target enhanced groups as correlated configuration choices.
    /// Query stereo groups always enable this behavior. Plain SMARTS retains
    /// literal local-parity matching by default for backward compatibility.
    pub use_enhanced_stereo: bool,
}

impl SubstructureMatchOptions {
    /// The [`Default`] bound of [`Self::max_matches`].
    pub const DEFAULT_MAX_MATCHES: usize = 1_000;
    /// The [`Default`] bound of [`Self::max_search_states`].
    pub const DEFAULT_MAX_SEARCH_STATES: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_candidate_pairs`].
    pub const DEFAULT_MAX_CANDIDATE_PAIRS: usize = 2_000_000;

    /// Fails on the first bound that is zero or above its ceiling.
    pub(crate) fn check(&self) -> Result<(), ChemistryError> {
        let invalid = |resource, limit| Err(invalid_limit(resource, limit));
        if self.max_matches == 0 {
            return invalid(Resource::Matches, self.max_matches);
        }
        if self.max_search_states == 0 {
            return invalid(Resource::SearchStates, self.max_search_states);
        }
        if self.max_query_atoms == 0 || self.max_query_atoms > MAX_SUBSTRUCTURE_QUERY_ATOMS {
            return invalid(Resource::Atoms, self.max_query_atoms);
        }
        if self.max_candidate_pairs == 0 {
            return invalid(Resource::CandidatePairs, self.max_candidate_pairs);
        }
        Ok(())
    }
}

impl Default for SubstructureMatchOptions {
    fn default() -> Self {
        Self {
            max_matches: Self::DEFAULT_MAX_MATCHES,
            max_search_states: Self::DEFAULT_MAX_SEARCH_STATES,
            max_query_atoms: MAX_SUBSTRUCTURE_QUERY_ATOMS,
            max_candidate_pairs: Self::DEFAULT_MAX_CANDIDATE_PAIRS,
            uniquify: true,
            use_enhanced_stereo: false,
        }
    }
}

/// Work done by a substructure search, reported with
/// [`SubstructureLimit`](ChemistryErrorKind::SubstructureLimit).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SubstructureMatchWork {
    /// Atoms in the query.
    pub query_atoms: usize,
    /// Atoms in the target.
    pub target_atoms: usize,
    /// Query-atom by target-atom compatibility pairs evaluated, including
    /// those of recursive subqueries.
    pub candidate_pairs: usize,
    /// Candidate assignments visited by backtracking.
    pub search_states: usize,
    /// Matches found.
    pub matches: usize,
}

impl SubstructureMatchWork {
    pub(crate) const fn started(query_atoms: usize, target_atoms: usize) -> Self {
        Self {
            query_atoms,
            target_atoms,
            candidate_pairs: 0,
            search_states: 0,
            matches: 0,
        }
    }
}

/// One embedding of a query in a topology. It records the topology's layout,
/// which [`selection_of_matches`] checks.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryMatch {
    layout: LayoutId,
    atoms: Vec<AtomIndex>,
}

impl QueryMatch {
    /// The target atom matched by `query_atom`, or `None` when the query has
    /// no such atom.
    pub fn atom(&self, query_atom: QueryAtomId) -> Option<AtomIndex> {
        self.atoms.get(query_atom.index()).copied()
    }

    /// Target atoms in query-atom order.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }
}

/// Target perception a query predicate depends on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QueryPerception {
    /// Valence perception, for hydrogen counts, connectivity, and valence.
    Valence,
    /// Ring membership, for ring-membership and ring-bond-count predicates.
    RingMembership,
    /// An SSSR-like ring basis, for ring-count and smallest-ring-size
    /// predicates.
    RingBasis,
    /// Aromaticity perception, for aromatic atom and bond predicates.
    Aromaticity,
}

impl fmt::Display for QueryPerception {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Valence => f.write_str("valence"),
            Self::RingBasis => f.write_str("SSSR ring basis"),
            Self::RingMembership => f.write_str("ring membership"),
            Self::Aromaticity => f.write_str("aromaticity"),
        }
    }
}

/// A configured bound on `resource` is zero, or above its ceiling
/// ([`MAX_SUBSTRUCTURE_QUERY_ATOMS`] for query atoms).
fn invalid_limit(resource: Resource, limit: usize) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::InvalidOption,
        format!("The substructure search limit on {resource} is {limit}. Set a positive limit."),
    )
}

/// The query needs `perception`, which the target has not installed.
pub(crate) fn missing_perception(perception: QueryPerception) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::MissingTargetPerception(perception),
        format!("The target has no current {perception} perception. Perceive it before matching."),
    )
}

/// The target's `perception` cannot answer the query: its ring basis is the
/// depth-first fallback, not the SSSR-like one.
pub(crate) fn incompatible_perception(perception: QueryPerception) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::IncompatiblePerception(perception),
        format!("The target's {perception} perception is incompatible with the query."),
    )
}

/// A configured bound was exceeded after `work`.
pub(crate) fn search_limit(limit: LimitExceeded, work: SubstructureMatchWork) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::SubstructureLimit { limit, work },
        format!("The substructure search exceeded its {}.", limit.describe()),
    )
}

/// Whether a streaming traversal exhausted the search or was stopped by its visitor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchCompletion {
    /// Every match was delivered.
    Complete,
    /// The visitor stopped the traversal.
    Stopped,
}
