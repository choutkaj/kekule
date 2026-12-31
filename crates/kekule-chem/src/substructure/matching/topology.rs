use super::*;
use crate::perception::{Perceived, Perception};
use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::topology::{AtomIndex, Topology};
use std::ops::ControlFlow;
use std::sync::Arc;

/// Full query mapping bound to an immutable topology snapshot.
#[derive(Debug, Clone)]
pub struct TopologyQueryMatch {
    topology: Arc<Topology>,
    atoms: Vec<AtomIndex>,
}
impl TopologyQueryMatch {
    /// The topology snapshot the match was found in.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Clones the handle to the matched snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }
    /// Matched atoms in query-atom order.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }
    /// The atom matched by `query_atom`, or `None` when the query has no such
    /// atom.
    pub fn atom(&self, query_atom: QueryAtomId) -> Option<AtomIndex> {
        self.atoms.get(query_atom.index()).copied()
    }
    /// The matched atoms of `query`'s tags, in tag order; `query` must be the
    /// matched query.
    ///
    /// # Errors
    ///
    /// [`MappingSize`](crate::diagnostics::ChemistryErrorKind::MappingSize) when the match does not have the
    /// query's atom count.
    pub fn tagged_atoms(&self, query: &TaggedQuery<'_>) -> Result<Vec<AtomIndex>, ChemistryError> {
        if self.atoms.len() != query.query().atom_count() {
            return Err(super::prepared::mapping_size());
        }
        Ok(query
            .tags()
            .iter()
            .map(|(_, a)| self.atoms[a.index()])
            .collect())
    }
}

/// Prepared target over every molecule of a topology, giving matches bound
/// to the topology. A query that can only match within one molecule is
/// searched once per unique molecule ([`Topology::unique_molecules`]), on its
/// representative, and each match is copied to every member.
#[derive(Debug)]
pub struct PreparedTopologyTarget<'a> {
    topology: &'a Arc<Topology>,
    data: engine::TargetData<'a>,
    /// Per unique molecule: the representative's target and every member's
    /// atoms in molecule order.
    classes: Vec<(engine::TargetData<'a>, Vec<Vec<AtomIndex>>)>,
}
impl<'a> PreparedTopologyTarget<'a> {
    /// Prepares every molecule of `topology` for repeated queries, reading
    /// derived chemistry from `perception`. No perception is run.
    ///
    /// # Errors
    ///
    /// [`TopologyMismatch::Perception`] when `perception` was computed for
    /// another topology layout.
    pub fn new(
        topology: &'a Arc<Topology>,
        perception: &'a Perception,
    ) -> Result<Self, TopologyMismatch> {
        let target = Perceived::new(topology, perception)?;
        let unique = topology.unique_molecules();
        let classes = unique
            .classes()
            .iter()
            .map(|class| {
                let members = class
                    .members()
                    .iter()
                    .map(|member| member.atoms().to_vec())
                    .collect::<Vec<_>>();
                (engine::TargetData::of_atoms(target, &members[0]), members)
            })
            .collect();
        Ok(Self {
            topology,
            data: engine::TargetData::new(target),
            classes,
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
    pub fn first(&self, query: &QueryGraph) -> Result<Option<TopologyQueryMatch>, ChemistryError> {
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
    ) -> Result<Option<TopologyQueryMatch>, ChemistryError> {
        let mut first = None;
        self.visit(query, options, |matched| {
            first = Some(matched.clone());
            ControlFlow::Break(())
        })?;
        Ok(first)
    }

    /// Streams matches until the visitor breaks. Dot-separated fragments can
    /// map to the same or different molecules. Delivered matches
    /// remain provisional until `Complete` is returned; a resource error may
    /// follow earlier callbacks.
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
        mut visitor: impl FnMut(&TopologyQueryMatch) -> ControlFlow<()>,
    ) -> Result<MatchCompletion, ChemistryError> {
        let options = *options;
        options.check()?;
        if query.is_component_local() {
            return self.visit_per_molecule(query, options, &mut visitor);
        }
        engine::visit(&self.data, query, options, true, &mut |indices| {
            visitor(&TopologyQueryMatch {
                topology: self.topology.clone(),
                atoms: indices.iter().map(|&i| self.data.atoms[i].local).collect(),
            })
            .is_continue()
        })
    }
    /// Searches each unique molecule's representative once and copies its
    /// matches to every member. The search bounds count per unique molecule;
    /// the match cap counts every copied match.
    fn visit_per_molecule(
        &self,
        query: &QueryGraph,
        options: SubstructureMatchOptions,
        visitor: &mut impl FnMut(&TopologyQueryMatch) -> ControlFlow<()>,
    ) -> Result<MatchCompletion, ChemistryError> {
        let mut count = 0usize;
        let mut work =
            SubstructureMatchWork::started(query.atom_count(), self.topology.atom_count());
        for (data, members) in &self.classes {
            let representative = &members[0];
            let completion = engine::visit_with_work(
                data,
                query,
                SubstructureMatchOptions {
                    max_matches: usize::MAX,
                    ..options
                },
                true,
                &mut |indices| {
                    for member in members {
                        count = count.saturating_add(1);
                        if count > options.max_matches {
                            return false;
                        }
                        // Representative atom `data.atoms[i].local` is at the
                        // same molecule position as the member's atom.
                        let matched = TopologyQueryMatch {
                            topology: self.topology.clone(),
                            atoms: indices.iter().map(|&i| member[i]).collect(),
                        };
                        debug_assert!(indices
                            .iter()
                            .all(|&i| representative[i] == data.atoms[i].local));
                        if visitor(&matched).is_break() {
                            return false;
                        }
                    }
                    true
                },
                &mut work,
            )?;
            if count > options.max_matches {
                work.matches = count;
                return Err(search_limit(
                    kekule_core::diagnostics::LimitExceeded::new(
                        kekule_core::diagnostics::Resource::Matches,
                        options.max_matches,
                        count,
                    ),
                    work,
                ));
            }
            if completion == MatchCompletion::Stopped {
                return Ok(completion);
            }
        }
        Ok(MatchCompletion::Complete)
    }

    /// Every match; exceeding the match cap is an error, never a partial list.
    ///
    /// Uses the default options; [`Self::all_with`] takes others.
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
    pub fn all(&self, query: &QueryGraph) -> Result<Vec<TopologyQueryMatch>, ChemistryError> {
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
    ) -> Result<Vec<TopologyQueryMatch>, ChemistryError> {
        let mut matches = Vec::new();
        self.visit(query, options, |m| {
            matches.push(m.clone());
            ControlFlow::Continue(())
        })?;
        Ok(matches)
    }
}
