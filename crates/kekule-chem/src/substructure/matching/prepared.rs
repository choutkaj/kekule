use super::*;
use crate::perception::Perceived;
use std::collections::BTreeSet;
use std::ops::ControlFlow;

/// Reusable facts borrowed from one exact molecule and its perception.
/// The borrow prevents chemical edits while this prepared target is live.
/// A parsed or built `QueryGraph` is already a reusable compiled query.
#[derive(Debug)]
pub struct PreparedTarget<'a> {
    data: engine::TargetData<'a>,
}
impl<'a> PreparedTarget<'a> {
    /// Prepares `target` for repeated queries. No perception is run.
    pub fn new(target: Perceived<'a>) -> Self {
        Self {
            data: engine::TargetData::new(target),
        }
    }

    pub(super) fn visit_atoms(
        &self,
        query: &QueryGraph,
        options: SubstructureMatchOptions,
        complete: bool,
        visitor: &mut dyn FnMut(&[AtomIndex]) -> bool,
    ) -> Result<MatchCompletion, ChemistryError> {
        options.check()?;
        engine::visit(&self.data, query, options, complete, &mut |indices| {
            let atoms = indices
                .iter()
                .map(|&i| self.data.atoms[i].local)
                .collect::<Vec<_>>();
            visitor(&atoms)
        })
    }
    /// The first match in search order, if any.
    ///
    /// Uses the default options; [`Self::first_with`] takes others.
    ///
    /// Stops at the first embedding, so the match cap never applies.
    ///
    /// # Errors
    ///
    /// [`InvalidOption`](crate::diagnostics::ChemistryErrorKind::InvalidOption) when a bound of the options is
    /// zero or above its ceiling,
    /// [`MissingTargetPerception`](crate::diagnostics::ChemistryErrorKind::MissingTargetPerception) or
    /// [`IncompatiblePerception`](crate::diagnostics::ChemistryErrorKind::IncompatiblePerception) when the query needs
    /// target perception that is not installed or whose ring basis is the
    /// depth-first fallback, and
    /// [`SubstructureLimit`](crate::diagnostics::ChemistryErrorKind::SubstructureLimit) when the query exceeds
    /// [`SubstructureMatchOptions::max_query_atoms`] or the search exceeds a
    /// bound of the options.
    pub fn first(&self, query: &QueryGraph) -> Result<Option<QueryMatch>, ChemistryError> {
        self.first_with(query, &Default::default())
    }

    /// [`Self::first`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::first`].
    pub fn first_with(
        &self,
        query: &QueryGraph,
        options: &SubstructureMatchOptions,
    ) -> Result<Option<QueryMatch>, ChemistryError> {
        let mut first = None;
        self.visit(query, options, |matched| {
            first = Some(matched.clone());
            ControlFlow::Break(())
        })?;
        Ok(first)
    }

    /// Every match, retaining every embedding unless `uniquify` is requested.
    ///
    /// Uses the default options; [`Self::all_with`] takes others.
    ///
    /// The match cap is a resource bound: exceeding it returns an error, never
    /// a partial list. To stop early, use [`Self::visit`].
    ///
    /// # Errors
    ///
    /// [`InvalidOption`](crate::diagnostics::ChemistryErrorKind::InvalidOption) when a bound of the options is
    /// zero or above its ceiling,
    /// [`MissingTargetPerception`](crate::diagnostics::ChemistryErrorKind::MissingTargetPerception) or
    /// [`IncompatiblePerception`](crate::diagnostics::ChemistryErrorKind::IncompatiblePerception) when the query needs
    /// target perception that is not installed or whose ring basis is the
    /// depth-first fallback, and
    /// [`SubstructureLimit`](crate::diagnostics::ChemistryErrorKind::SubstructureLimit) when the query exceeds
    /// [`SubstructureMatchOptions::max_query_atoms`] or the search exceeds a
    /// bound of the options, including
    /// [`SubstructureMatchOptions::max_matches`].
    pub fn all(&self, query: &QueryGraph) -> Result<Vec<QueryMatch>, ChemistryError> {
        self.all_with(query, &Default::default())
    }

    /// [`Self::all`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::all`].
    pub fn all_with(
        &self,
        query: &QueryGraph,
        options: &SubstructureMatchOptions,
    ) -> Result<Vec<QueryMatch>, ChemistryError> {
        let options = *options;
        let mut matches = Vec::new();
        self.visit_atoms(query, options, true, &mut |atoms| {
            matches.push(QueryMatch {
                atoms: atoms.to_vec(),
            });
            true
        })?;
        Ok(matches)
    }

    /// Streams matches until the visitor breaks. Delivered matches remain
    /// provisional until `Complete` is returned; a resource error may follow
    /// earlier callbacks.
    ///
    /// # Errors
    ///
    /// [`InvalidOption`](crate::diagnostics::ChemistryErrorKind::InvalidOption) when a bound of `options` is
    /// zero or above its ceiling,
    /// [`MissingTargetPerception`](crate::diagnostics::ChemistryErrorKind::MissingTargetPerception) or
    /// [`IncompatiblePerception`](crate::diagnostics::ChemistryErrorKind::IncompatiblePerception) when the query needs
    /// target perception that is not installed or whose ring basis is the
    /// depth-first fallback, and
    /// [`SubstructureLimit`](crate::diagnostics::ChemistryErrorKind::SubstructureLimit) when the query exceeds
    /// [`SubstructureMatchOptions::max_query_atoms`] or the search exceeds a
    /// bound of `options`, including
    /// [`SubstructureMatchOptions::max_matches`].
    pub fn visit(
        &self,
        query: &QueryGraph,
        options: &SubstructureMatchOptions,
        mut visitor: impl FnMut(&QueryMatch) -> ControlFlow<()>,
    ) -> Result<MatchCompletion, ChemistryError> {
        let options = *options;
        self.visit_atoms(query, options, true, &mut |atoms| {
            visitor(&QueryMatch {
                atoms: atoms.to_vec(),
            })
            .is_continue()
        })
    }
}

fn tag_error(kind: ChemistryErrorKind, message: &str) -> ChemistryError {
    ChemistryError::new(kind, message)
}

/// A mapping does not have the query's atom count.
pub(super) fn mapping_size() -> ChemistryError {
    tag_error(
        ChemistryErrorKind::MappingSize,
        "The mapping's atom count differs from the query's.",
    )
}

/// Which tagged tuples [`TaggedQuery::find_matches`] returns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TupleMode {
    /// Every tuple of every embedding, including repeated tuples.
    All,
    /// Identical ordered tuples collapse to one; tag permutations remain
    /// distinct.
    Distinct,
}

/// Validated positive, unique top-level tags in ascending numeric order.
/// Tags inside recursive atom predicates describe local subqueries and are not outputs.
#[derive(Debug)]
pub struct TaggedQuery<'a> {
    query: &'a QueryGraph,
    tags: Vec<(u32, QueryAtomId)>,
}
impl<'a> TaggedQuery<'a> {
    /// Collects and validates the top-level tags of `query`.
    ///
    /// # Errors
    ///
    /// [`MissingTags`](crate::diagnostics::ChemistryErrorKind::MissingTags) when no top-level atom is tagged,
    /// [`ZeroTag`](crate::diagnostics::ChemistryErrorKind::ZeroTag) when a tag is zero, and
    /// [`DuplicateTag`](crate::diagnostics::ChemistryErrorKind::DuplicateTag) when two atoms share a tag.
    pub fn new(query: &'a QueryGraph) -> Result<Self, ChemistryError> {
        let mut tags = query.tagged_atoms().collect::<Vec<_>>();
        tags.sort_unstable();
        if tags.is_empty() {
            return Err(tag_error(
                ChemistryErrorKind::MissingTags,
                "The query has no tagged atom. Tag at least one.",
            ));
        }
        if tags[0].0 == 0 {
            return Err(tag_error(
                ChemistryErrorKind::ZeroTag,
                "An atom tag is 0. Tags are positive.",
            ));
        }
        for pair in tags.windows(2) {
            if pair[0].0 == pair[1].0 {
                return Err(ChemistryError::new(
                    ChemistryErrorKind::DuplicateTag(pair[0].0),
                    format!("Two query atoms carry tag {}.", pair[0].0),
                ));
            }
        }
        Ok(Self { query, tags })
    }
    /// The tagged query.
    pub fn query(&self) -> &QueryGraph {
        self.query
    }
    /// Every tag with its query atom, in ascending tag order.
    pub fn tags(&self) -> &[(u32, QueryAtomId)] {
        &self.tags
    }
    /// Projects a full mapping of this query onto its tagged atoms, in tag
    /// order; callers must supply a match of this query.
    ///
    /// # Errors
    ///
    /// [`MappingSize`](crate::diagnostics::ChemistryErrorKind::MappingSize) when the match does not have this
    /// query's atom count.
    pub fn project(&self, matched: &QueryMatch) -> Result<Vec<AtomIndex>, ChemistryError> {
        if matched.atoms.len() != self.query.atom_count() {
            return Err(mapping_size());
        }
        Ok(self
            .tags
            .iter()
            .map(|(_, a)| matched.atoms[a.index()])
            .collect())
    }
    /// Complete enumeration without atom-set deduplication.
    /// [`TupleMode::Distinct`] collapses only identical ordered tagged tuples,
    /// never tag permutations. Each tuple lists target atoms in tag order.
    ///
    /// # Errors
    ///
    /// The errors of [`PreparedTarget::all`].
    pub fn find_matches(
        &self,
        target: &PreparedTarget<'_>,
        options: &SubstructureMatchOptions,
        tuples: TupleMode,
    ) -> Result<Vec<Vec<AtomIndex>>, ChemistryError> {
        let mut options = *options;
        options.uniquify = false;
        let mut result = Vec::new();
        let mut seen = BTreeSet::new();
        target.visit_atoms(self.query, options, true, &mut |atoms| {
            let tuple = self
                .tags
                .iter()
                .map(|(_, a)| atoms[a.index()])
                .collect::<Vec<_>>();
            if tuples == TupleMode::All || seen.insert(tuple.clone()) {
                result.push(tuple);
            }
            true
        })?;
        Ok(result)
    }
}
