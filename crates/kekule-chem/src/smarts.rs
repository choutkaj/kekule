//! SMARTS parsing into syntax-independent substructure queries.
//!
//! [`smarts::parse`](crate::smarts::parse) returns a [`query::QueryGraph`](crate::query::QueryGraph), the canonical query
//! representation that [`substructure`](crate::substructure) matching consumes. Parsing a query and
//! matching it are separate operations; matching does not perceive the target
//! implicitly. The dialect, including its explicit exclusions, is documented on
//! [`query`](crate::query).
//!
//! ```
//! use kekule::{smarts, smiles, substructure::PreparedTarget};
//!
//! let succinic_acid = smiles::read("OC(=O)CCC(=O)O")?;
//! let perception = kekule::perception::Perception::of(&succinic_acid)?;
//! let carboxylic_acid = smarts::parse("C(=O)[OX2H1]")?;
//! let target = PreparedTarget::new(kekule::perception::Perceived::new(&succinic_acid, &perception)?);
//! let matches = target.all(&carboxylic_acid)?;
//! assert_eq!(matches.len(), 2);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod parse;

pub use parse::{parse, parse_with, SmartsParseOptions};
