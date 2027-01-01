//! Standard forms of the molecules of a topology.
//!
//! [`standardize`] writes functional groups one way and places charges on the
//! strongest acids, and keeps every component. [`neutral_parent`] also drops
//! salts, solvents and smaller components and removes charges, so that every
//! salt of an acid gives the acid. Both run [`StandardizationStep`]s over the
//! molecules of one topology and report every [`StandardizationChange`] with
//! the input atoms it touched. A topology that is standard already comes back
//! unchanged, with no change listed.
//!
//! ```
//! use kekule::smiles;
//! use kekule::standardization::{neutral_parent, standardize};
//!
//! let salt = smiles::read("[Na+].O=C([O-])c1ccc(cc1)N(=O)=O")?;
//! let standard = standardize(&salt)?;
//! assert_eq!(standard.topology.molecule_count(), 2);
//!
//! let parent = neutral_parent(&salt)?;
//! let acid = &parent.topology;
//! assert_eq!(acid.molecule_count(), 1);
//! assert_eq!(smiles::write(acid)?, "O=C(O)c1ccc([N+](=O)[O-])cc1");
//! // The acid starts at input atom 1, after the counterion. Its nitro group
//! // was rewritten, the counterion removed, and the carboxylate protonated.
//! assert_eq!(parent.source_atoms[0].map(|atom| atom.index()), Some(1));
//! assert_eq!(parent.changes.len(), 3);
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

pub use mixture::{
    neutral_parent, standardize, standardize_with, Standardization, StandardizationChange,
};
pub use normalize::NormalizationRule;
pub use options::{StandardizationOptions, StandardizationStep};
pub use oxohalogens::{oxohalogen_rewrites, OxohalogenRewrite};
