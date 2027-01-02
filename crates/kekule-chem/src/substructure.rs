//! Substructure search: matching queries against a topology.
//!
//! [`PreparedTarget`] borrows a topology and its perception and matches any
//! number of queries ([`query::QueryGraph`](crate::query::QueryGraph)) against
//! them. Matching never perceives; a query that needs a section the perception
//! lacks fails.
//!
//! ```
//! use kekule::substructure::PreparedTarget;
//! use kekule::{smarts, smiles};
//!
//! let toluene = smiles::read("Cc1ccccc1")?;
//! let perception = kekule::perception::Perception::perceive(&toluene)?;
//! let aromatic_carbon = smarts::parse("c")?;
//! let target = PreparedTarget::new(&toluene, &perception)?;
//! let matches = target.all(&aromatic_carbon)?;
//! assert_eq!(matches.len(), 6);
//! let nitrogen = smarts::parse("N")?;
//! assert!(target.first(&nitrogen)?.is_none());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod matching;

pub use matching::{
    selection_of_matches, MatchCompletion, PreparedTarget, QueryMatch, QueryPerception,
    SubstructureMatchOptions, SubstructureMatchWork, TaggedQuery, TupleMode,
    MAX_SUBSTRUCTURE_QUERY_ATOMS,
};
