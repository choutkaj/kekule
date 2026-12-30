//! Syntax-independent substructure matching algorithms.
//!
//! Matching consumes [`query::QueryGraph`](crate::query::QueryGraph) and current target perception state;
//! it never invokes parsing, interpretation, or perception implicitly.
//! [`PreparedTarget`] borrows one molecule and
//! answers repeated queries against it;
//! [`PreparedTopologyTarget`] does the
//! same for every molecule instance of a topology.
//!
//! ```
//! use kekule::substructure::{PreparedTarget, SubstructureMatchOptions};
//! use kekule::{smarts, smiles};
//!
//! let toluene = smiles::to_topology("Cc1ccccc1")?;
//! let perception = kekule::perception::Perception::of(&toluene)?;
//! let aromatic_carbon = smarts::parse_str("c", Default::default())?;
//! let target = PreparedTarget::new(kekule::perception::Perceived::new(&toluene, &perception)?);
//! let matches = target.all(&aromatic_carbon, SubstructureMatchOptions::default())?;
//! assert_eq!(matches.len(), 6);
//! let nitrogen = smarts::parse_str("N", Default::default())?;
//! assert!(target.first(&nitrogen, Default::default())?.is_none());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod matching;

pub use matching::{
    MatchCompletion, PreparedTarget, PreparedTopologyTarget, QueryMatch, QueryPerception,
    SubstructureMatchError, SubstructureMatchOptions, SubstructureMatchWork, TaggedMatchError,
    TaggedQuery, TopologyQueryMatch, TupleMode, MAX_SUBSTRUCTURE_QUERY_ATOMS,
};
