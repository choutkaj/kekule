use std::fmt;

use crate::failure::{Capitalized, Countable, LimitExceeded, Resource};
use crate::fixed_u32_id::checked_id;

/// Why a query stereo constraint or group is invalid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum QueryStereoViolation {
    /// An atom's carrier frame names a different tetrahedral focus.
    FrameFocusMismatch,
    /// Two constraints share one focus.
    DuplicateFocus,
    /// A tetrahedral predicate has no carrier frame.
    MissingCarrierFrame,
    /// A stereo group has no members.
    EmptyGroup,
    /// A stereo group lists a member twice.
    DuplicateGroupMember,
    /// A member already belongs to another group.
    MemberAlreadyGrouped,
    /// A group member has no tetrahedral carrier frame.
    GroupMemberWithoutFrame,
    /// Tetrahedral carriers do not cover every query neighbor, or exceed
    /// four.
    IncompleteTetrahedralCarriers,
    /// A tetrahedral carrier is repeated.
    DuplicateTetrahedralCarrier,
    /// Double-bond carriers are not distinct substituents at their
    /// endpoints.
    InvalidDoubleBondCarriers,
}

impl fmt::Display for QueryStereoViolation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::FrameFocusMismatch => {
                "A query atom's carrier frame names a different tetrahedral center."
            }
            Self::DuplicateFocus => "Two query stereo constraints share one focus.",
            Self::MissingCarrierFrame => "A tetrahedral query constraint has no carrier frame.",
            Self::EmptyGroup => "A query stereo group has no members.",
            Self::DuplicateGroupMember => "A query stereo group lists a member twice.",
            Self::MemberAlreadyGrouped => {
                "A query stereo constraint already belongs to another group."
            }
            Self::GroupMemberWithoutFrame => {
                "A query stereo group member has no tetrahedral carrier frame."
            }
            Self::IncompleteTetrahedralCarriers => {
                "The tetrahedral carriers do not cover every query neighbor, or exceed four."
            }
            Self::DuplicateTetrahedralCarrier => "A tetrahedral carrier is listed twice.",
            Self::InvalidDoubleBondCarriers => {
                "The double-bond carriers are not distinct substituents of their endpoints."
            }
        })
    }
}

/// Maximum nesting depth of recursive SMARTS queries in one query graph.
pub(crate) const MAX_QUERY_RECURSION_DEPTH: usize = 32;
/// Maximum atoms of one query graph, counting every recursive query.
pub(crate) const MAX_QUERY_TOTAL_ATOMS: usize = 4_096;
/// Maximum expression nodes of one query graph, counting every recursive
/// query.
pub(crate) const MAX_QUERY_TOTAL_EXPRESSION_NODES: usize = 65_536;

use super::{
    AtomExpression, AtomPredicate, BondExpression, QueryStereoConstraint, QueryStereoGroup,
};

fixed_u32_id!(
    /// A query-local atom ID, owned by one [`QueryGraph`] or its builder.
    ///
    /// IDs are dense indices `0..atom_count` in insertion order.
    QueryAtomId,
    "query atom"
);
fixed_u32_id!(
    /// A query-local bond ID, owned by one [`QueryGraph`] or its builder.
    ///
    /// IDs are dense indices `0..bond_count` in insertion order.
    QueryBondId,
    "query bond"
);

/// One query atom: a boolean expression over target-atom predicates and an
/// optional atom-map label.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryAtom {
    expression: AtomExpression,
    tag: Option<u32>,
    stereo_frame: Option<QueryStereoConstraint>,
}

impl QueryAtom {
    /// SMARTS atom-map label. This is output metadata, not a target predicate.
    pub const fn tag(&self) -> Option<u32> {
        self.tag
    }
    pub(crate) fn stereo_frame(&self) -> Option<&QueryStereoConstraint> {
        self.stereo_frame.as_ref()
    }

    /// The predicate expression a target atom must satisfy.
    pub const fn expression(&self) -> &AtomExpression {
        &self.expression
    }
}

/// One query bond: two endpoint query atoms and a boolean expression over
/// target-bond predicates. Endpoint order carries no matching meaning.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryBond {
    a: QueryAtomId,
    b: QueryAtomId,
    expression: BondExpression,
}

impl QueryBond {
    /// The first endpoint.
    pub const fn a(&self) -> QueryAtomId {
        self.a
    }

    /// The second endpoint.
    pub const fn b(&self) -> QueryAtomId {
        self.b
    }

    /// Both endpoints as `(a, b)`.
    pub const fn endpoints(&self) -> (QueryAtomId, QueryAtomId) {
        (self.a, self.b)
    }

    /// The predicate expression a target bond must satisfy.
    pub const fn expression(&self) -> &BondExpression {
        &self.expression
    }

    pub(crate) const fn other_atom(&self, atom: QueryAtomId) -> QueryAtomId {
        if self.a.0 == atom.0 {
            self.b
        } else {
            self.a
        }
    }

    fn connects(&self, a: QueryAtomId, b: QueryAtomId) -> bool {
        (self.a == a && self.b == b) || (self.a == b && self.b == a)
    }
}

/// An immutable graph whose vertices and edges carry boolean query expressions.
///
/// Query graphs describe matching predicates rather than represented molecular
/// chemistry. Construct one programmatically with [`QueryGraphBuilder`] or parse
/// SMARTS through [`crate::smarts::parse_str`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryGraph {
    atoms: Vec<QueryAtom>,
    bonds: Vec<QueryBond>,
    adjacency: Vec<Vec<QueryBondId>>,
    stereo: Vec<QueryStereoConstraint>,
    stereo_groups: Vec<QueryStereoGroup>,
}

impl QueryGraph {
    /// Enhanced stereo groups over tetrahedral query centers, in insertion
    /// order.
    pub fn stereo_groups(&self) -> &[QueryStereoGroup] {
        &self.stereo_groups
    }

    /// A detached builder preserving all query predicates and stereo relationships.
    pub fn to_builder(&self) -> QueryGraphBuilder {
        QueryGraphBuilder {
            atoms: self.atoms.clone(),
            bonds: self.bonds.clone(),
            adjacency: self.adjacency.clone(),
            stereo: self.stereo.clone(),
            stereo_groups: self.stereo_groups.clone(),
        }
    }
    /// Query atoms carrying a label, in query order (duplicates are retained).
    pub fn tagged_atoms(&self) -> impl Iterator<Item = (u32, QueryAtomId)> + '_ {
        self.atom_ids()
            .filter_map(|id| self.atoms[id.index()].tag.map(|tag| (tag, id)))
    }

    pub(crate) fn validate_complexity(&self) -> Result<(), QueryGraphError> {
        let mut pending = vec![(self, 0usize)];
        let mut atoms = 0usize;
        let mut nodes = 0usize;
        while let Some((query, depth)) = pending.pop() {
            LimitExceeded::check(Resource::RecursionDepth, MAX_QUERY_RECURSION_DEPTH, depth)?;
            atoms = atoms.saturating_add(query.atom_count());
            for atom in &query.atoms {
                nodes = nodes.saturating_add(atom.expression.node_count());
                for p in atom.expression.predicates() {
                    if let AtomPredicate::Recursive(q) = p {
                        pending.push((q, depth + 1));
                    }
                }
            }
            for bond in &query.bonds {
                nodes = nodes.saturating_add(bond.expression.node_count());
            }
            LimitExceeded::check(Resource::Atoms, MAX_QUERY_TOTAL_ATOMS, atoms)?;
            LimitExceeded::check(
                Resource::ExpressionNodes,
                MAX_QUERY_TOTAL_EXPRESSION_NODES,
                nodes,
            )?;
        }
        Ok(())
    }

    /// Whether all outer query atoms belong to one connected component.
    pub fn is_connected(&self) -> bool {
        let mut seen = vec![false; self.atom_count()];
        let mut stack = vec![QueryAtomId::new(0)];
        seen[0] = true;
        while let Some(a) = stack.pop() {
            for b in self.neighbors(a).expect("valid adjacency") {
                if !seen[b.index()] {
                    seen[b.index()] = true;
                    stack.push(b);
                }
            }
        }
        seen.into_iter().all(|s| s)
    }

    /// Whether every match lies in one connected component of a target:
    /// a connected query whose recursive predicates are component-local too.
    pub(crate) fn is_component_local(&self) -> bool {
        self.is_connected()
            && self.atoms.iter().all(|a| {
                a.expression.predicates().iter().all(|p| match p {
                    AtomPredicate::Recursive(q) => q.is_component_local(),
                    _ => true,
                })
            })
    }

    /// Local stereo constraints, ordered tetrahedral before double-bond and
    /// then by focus ID; at most one per focus.
    pub fn stereo_constraints(&self) -> &[QueryStereoConstraint] {
        &self.stereo
    }

    /// Starts an empty [`QueryGraphBuilder`].
    pub fn builder() -> QueryGraphBuilder {
        QueryGraphBuilder::new()
    }

    /// The number of outer query atoms, at least one. Atoms of recursive
    /// subqueries are not counted.
    pub fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    /// The number of outer query bonds.
    pub fn bond_count(&self) -> usize {
        self.bonds.len()
    }

    /// One query atom, or `None` when `id` names no atom of this query.
    pub fn atom(&self, id: QueryAtomId) -> Option<&QueryAtom> {
        self.atoms.get(id.index())
    }

    /// One query bond, or `None` when `id` names no bond of this query.
    pub fn bond(&self, id: QueryBondId) -> Option<&QueryBond> {
        self.bonds.get(id.index())
    }

    /// Query atom IDs in ascending order.
    pub fn atom_ids(&self) -> impl Iterator<Item = QueryAtomId> + '_ {
        (0..=u32::MAX).take(self.atoms.len()).map(QueryAtomId::new)
    }

    /// Query bond IDs in ascending order.
    pub fn bond_ids(&self) -> impl Iterator<Item = QueryBondId> + '_ {
        (0..=u32::MAX).take(self.bonds.len()).map(QueryBondId::new)
    }

    /// Bonds incident to one query atom, or `None` when `atom` names no atom
    /// of this query.
    pub fn incident_bonds(
        &self,
        atom: QueryAtomId,
    ) -> Option<impl Iterator<Item = (QueryBondId, &QueryBond)> + '_> {
        self.atom(atom)?;
        Some(
            self.adjacency[atom.index()]
                .iter()
                .map(|bond_id| (*bond_id, &self.bonds[bond_id.index()])),
        )
    }

    /// Neighbours of one query atom, or `None` when `atom` names no atom of
    /// this query.
    pub fn neighbors(&self, atom: QueryAtomId) -> Option<impl Iterator<Item = QueryAtomId> + '_> {
        Some(
            self.incident_bonds(atom)?
                .map(move |(_, bond)| bond.other_atom(atom)),
        )
    }

    /// The bond joining two query atoms, or `None` when they are not bonded or
    /// either names no atom of this query.
    pub fn bond_between(&self, a: QueryAtomId, b: QueryAtomId) -> Option<QueryBondId> {
        self.atom(b)?;
        self.incident_bonds(a)?
            .find(|(_, bond)| bond.connects(a, b))
            .map(|(id, _)| id)
    }
}

/// Transactional builder for an expression-bearing [`QueryGraph`].
///
/// Atoms must be added before bonds that reference them. [`Self::build`]
/// validates the final adjacency and rejects an empty query.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct QueryGraphBuilder {
    atoms: Vec<QueryAtom>,
    bonds: Vec<QueryBond>,
    adjacency: Vec<Vec<QueryBondId>>,
    stereo: Vec<QueryStereoConstraint>,
    stereo_groups: Vec<QueryStereoGroup>,
}

impl QueryGraphBuilder {
    /// An empty builder.
    pub const fn new() -> Self {
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            adjacency: Vec::new(),
            stereo: Vec::new(),
            stereo_groups: Vec::new(),
        }
    }

    /// An empty builder with room for `atoms` atoms and `bonds` bonds.
    pub fn with_capacity(atoms: usize, bonds: usize) -> Self {
        Self {
            atoms: Vec::with_capacity(atoms),
            bonds: Vec::with_capacity(bonds),
            adjacency: Vec::with_capacity(atoms),
            stereo: Vec::new(),
            stereo_groups: Vec::new(),
        }
    }

    /// Adds an untagged query atom and returns its ID.
    ///
    /// # Errors
    ///
    /// [`QueryGraphError::LimitExceeded`] when no query atom ID is left.
    pub fn add_atom(&mut self, expression: AtomExpression) -> Result<QueryAtomId, QueryGraphError> {
        let id = checked_id::<QueryAtomId>(self.atoms.len(), Countable::Atom).map_err(|_| {
            QueryGraphError::LimitExceeded(LimitExceeded::first_beyond(
                Resource::Atoms,
                u32::MAX as usize,
            ))
        })?;
        self.atoms.push(QueryAtom {
            expression,
            tag: None,
            stereo_frame: None,
        });
        self.adjacency.push(Vec::new());
        Ok(id)
    }

    /// Sets an optional atom-map label without imposing tagged-projection rules.
    pub fn set_atom_tag(
        &mut self,
        atom: QueryAtomId,
        tag: Option<u32>,
    ) -> Result<(), QueryGraphError> {
        self.validate_atom(atom)?;
        self.atoms[atom.index()].tag = tag;
        Ok(())
    }

    /// Sets the local carrier frame used by Boolean tetrahedral predicates.
    pub fn set_atom_stereo_frame(
        &mut self,
        atom: QueryAtomId,
        mut frame: QueryStereoConstraint,
    ) -> Result<(), QueryGraphError> {
        self.validate_atom(atom)?;
        if !matches!(&frame, QueryStereoConstraint::Tetrahedral { center, .. } if *center == atom) {
            return Err(QueryGraphError::InvalidStereo(
                QueryStereoViolation::FrameFocusMismatch,
            ));
        }
        frame.validate(self.atoms.len(), &self.bonds, &self.adjacency)?;
        frame.canonicalize();
        self.atoms[atom.index()].stereo_frame = Some(frame);
        Ok(())
    }

    /// Adds a query bond between two existing atoms and returns its ID.
    ///
    /// # Errors
    ///
    /// - [`QueryGraphError::InvalidAtomId`] when an endpoint names no atom.
    /// - [`QueryGraphError::SelfBond`] when `a == b`.
    /// - [`QueryGraphError::DuplicateBond`] when the atoms are already bonded.
    /// - [`QueryGraphError::LimitExceeded`] when no query bond ID is left.
    pub fn add_bond(
        &mut self,
        a: QueryAtomId,
        b: QueryAtomId,
        expression: BondExpression,
    ) -> Result<QueryBondId, QueryGraphError> {
        self.validate_atom(a)?;
        self.validate_atom(b)?;
        if a == b {
            return Err(QueryGraphError::SelfBond(a));
        }
        if self.adjacency[a.index()]
            .iter()
            .any(|bond_id| self.bonds[bond_id.index()].connects(a, b))
        {
            return Err(QueryGraphError::DuplicateBond { a, b });
        }
        let id = checked_id::<QueryBondId>(self.bonds.len(), Countable::Bond).map_err(|_| {
            QueryGraphError::LimitExceeded(LimitExceeded::first_beyond(
                Resource::Bonds,
                u32::MAX as usize,
            ))
        })?;
        self.bonds.push(QueryBond { a, b, expression });
        self.adjacency[a.index()].push(id);
        self.adjacency[b.index()].push(id);
        Ok(id)
    }

    /// Adds a checked local stereo constraint after its query bonds exist.
    /// Later graph additions are revalidated at publication.
    pub fn add_stereo_constraint(
        &mut self,
        mut constraint: QueryStereoConstraint,
    ) -> Result<(), QueryGraphError> {
        constraint.validate(self.atoms.len(), &self.bonds, &self.adjacency)?;
        if self
            .stereo
            .iter()
            .any(|existing| existing.focus() == constraint.focus())
        {
            return Err(QueryGraphError::InvalidStereo(
                QueryStereoViolation::DuplicateFocus,
            ));
        }
        constraint.canonicalize();
        self.stereo.push(constraint);
        self.stereo.sort_by_key(QueryStereoConstraint::focus);
        Ok(())
    }

    /// Validates and publishes the query graph.
    ///
    /// Stereo constraints and carrier frames are revalidated against the final
    /// adjacency. The query need not be connected.
    ///
    /// # Errors
    ///
    /// - [`QueryGraphError::EmptyGraph`] when no atom was added.
    /// - [`QueryGraphError::InvalidStereo`] when a constraint or frame no
    ///   longer covers its center's neighbors, or an atom with a tetrahedral
    ///   predicate has no carrier frame.
    /// - [`QueryGraphError::LimitExceeded`] when the query, counting recursive
    ///   subqueries, exceeds a recursion depth of 32, 4,096
    ///   atoms, or 65,536 expression nodes.
    pub fn build(self) -> Result<QueryGraph, QueryGraphError> {
        if self.atoms.is_empty() {
            return Err(QueryGraphError::EmptyGraph);
        }
        for constraint in &self.stereo {
            constraint.validate(self.atoms.len(), &self.bonds, &self.adjacency)?;
        }
        for atom in &self.atoms {
            if let Some(frame) = &atom.stereo_frame {
                frame.validate(self.atoms.len(), &self.bonds, &self.adjacency)?;
            }
            if atom
                .expression
                .contains_predicate(|p| matches!(p, AtomPredicate::Tetrahedral(_)))
                && atom.stereo_frame.is_none()
            {
                return Err(QueryGraphError::InvalidStereo(
                    QueryStereoViolation::MissingCarrierFrame,
                ));
            }
        }
        let graph = QueryGraph {
            atoms: self.atoms,
            bonds: self.bonds,
            adjacency: self.adjacency,
            stereo: self.stereo,
            stereo_groups: self.stereo_groups,
        };
        graph.validate_complexity()?;
        Ok(graph)
    }

    /// Adds one enhanced stereo relationship. No member may occur in two groups.
    pub fn add_stereo_group(&mut self, mut group: QueryStereoGroup) -> Result<(), QueryGraphError> {
        if group.members.is_empty() {
            return Err(QueryGraphError::InvalidStereo(
                QueryStereoViolation::EmptyGroup,
            ));
        }
        group.members.sort_unstable();
        if group.members.windows(2).any(|p| p[0] == p[1]) {
            return Err(QueryGraphError::InvalidStereo(
                QueryStereoViolation::DuplicateGroupMember,
            ));
        }
        for &member in &group.members {
            self.validate_atom(member)?;
            if self
                .stereo_groups
                .iter()
                .any(|g| g.members.contains(&member))
            {
                return Err(QueryGraphError::InvalidStereo(
                    QueryStereoViolation::MemberAlreadyGrouped,
                ));
            }
            let atom = &self.atoms[member.index()];
            let has_frame = atom.stereo_frame.is_some()
                && atom
                    .expression
                    .contains_predicate(|p| matches!(p, AtomPredicate::Tetrahedral(_)));
            let has_constraint = self.stereo.iter().any(|s| matches!(s, QueryStereoConstraint::Tetrahedral { center, .. } if *center == member));
            if !has_frame && !has_constraint {
                return Err(QueryGraphError::InvalidStereo(
                    QueryStereoViolation::GroupMemberWithoutFrame,
                ));
            }
        }
        self.stereo_groups.push(group);
        Ok(())
    }

    fn validate_atom(&self, id: QueryAtomId) -> Result<(), QueryGraphError> {
        if id.index() < self.atoms.len() {
            Ok(())
        } else {
            Err(QueryGraphError::InvalidAtomId(id))
        }
    }
}

/// A query graph edit or build was rejected.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum QueryGraphError {
    /// The graph has no atoms.
    EmptyGraph,
    /// An atom reference is not in the graph.
    InvalidAtomId(QueryAtomId),
    /// A bond reference is not in the graph.
    InvalidBondId(QueryBondId),
    /// A stereo constraint or group is invalid.
    InvalidStereo(QueryStereoViolation),
    /// A bond would connect an atom to itself.
    SelfBond(QueryAtomId),
    /// The two atoms are already bonded.
    DuplicateBond {
        /// The first atom.
        a: QueryAtomId,
        /// The second atom.
        b: QueryAtomId,
    },
    /// The query exceeds a built-in bound: a recursion depth of 32, 4,096
    /// atoms, 65,536 expression nodes, or the identifier range.
    LimitExceeded(LimitExceeded),
}

impl From<LimitExceeded> for QueryGraphError {
    fn from(limit: LimitExceeded) -> Self {
        Self::LimitExceeded(limit)
    }
}

impl fmt::Display for QueryGraphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyGraph => f.write_str("The query has no atoms."),
            Self::InvalidAtomId(id) => write!(f, "{} does not exist.", Capitalized(id)),
            Self::InvalidBondId(id) => write!(f, "{} does not exist.", Capitalized(id)),
            Self::InvalidStereo(issue) => write!(f, "{issue}"),
            Self::SelfBond(id) => write!(f, "Cannot bond {id} to itself."),
            Self::DuplicateBond { a, b } => {
                write!(f, "{} and {b} are already bonded.", Capitalized(a))
            }
            Self::LimitExceeded(limit) => {
                write!(f, "The query exceeded its {}.", limit.describe())
            }
        }
    }
}

impl std::error::Error for QueryGraphError {}
