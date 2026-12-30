//! Standard forms of the molecules of a topology: functional groups written one
//! way, charges placed on the strongest acids or removed, and salts, solvents
//! and smaller components dropped.
//!
//! [`standardize`] runs the [`StandardizationStep`]s of its options over the
//! molecules of one topology and reports every [`StandardizationChange`] with
//! the input atoms it touched. A topology that is standard already comes back
//! unchanged, with no change listed.
//!
//! ```
//! use kekule::smiles::{self, SmilesWriteOptions};
//! use kekule::standardization::{standardize, StandardizationOptions};
//!
//! let salt = smiles::to_topology("[Na+].O=C([O-])c1ccc(cc1)N(=O)=O")?;
//! let standard = standardize(&salt, &StandardizationOptions::default())?;
//!
//! let acid = standard.topology();
//! assert_eq!(acid.molecule_count(), 1);
//! let perception = kekule::perception::Perception::of(acid)?;
//! let acid = kekule::perception::Perceived::new(acid, &perception)?;
//! assert_eq!(
//!     smiles::write(acid, SmilesWriteOptions::canonical())?.0,
//!     "O=C(O)c1ccc([N+](=O)[O-])cc1",
//! );
//! // The acid starts at input atom 1, after the counterion. Its nitro group
//! // was rewritten, the counterion removed, and the carboxylate protonated.
//! assert_eq!(standard.source_atoms()[0].map(|atom| atom.index()), Some(1));
//! assert_eq!(standard.changes().len(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! The rules and their order of preference are those of RDKit's
//! `MolStandardize`. Standardization does not choose among tautomers; see
//! [`crate::tautomers`].

mod charges;
mod error;
mod fragments;
mod mixture;
mod normalize;
mod options;
mod oxohalogens;

pub use error::StandardizationError;
pub use mixture::{standardize, Standardization, StandardizationChange};
pub use normalize::NormalizationRule;
pub use options::{StandardizationOptions, StandardizationStep};
pub use oxohalogens::{oxohalogen_rewrites, OxohalogenRewrite};
