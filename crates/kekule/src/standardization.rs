//! Standard forms of the molecules of a record: functional groups written one
//! way, charges placed on the strongest acids or removed, and salts, solvents
//! and smaller components dropped.
//!
//! [`standardize`] runs the [`StandardizationStep`]s of its options over the
//! components of one record and reports every [`StandardizationChange`] with
//! the input atoms it touched. A record that is standard already comes back
//! unchanged, with no change listed.
//!
//! ```
//! use kekule::smiles::{self, SmilesWriteOptions};
//! use kekule::standardization::{standardize, StandardizationOptions};
//!
//! let salt = smiles::to_molecules("[Na+].O=C([O-])c1ccc(cc1)N(=O)=O")?;
//! let standard = standardize(&salt, &StandardizationOptions::default())?;
//!
//! let [acid] = standard.molecules() else { panic!("one component stays") };
//! let mut molecule = acid.molecule().clone();
//! molecule.perceive()?;
//! assert_eq!(
//!     smiles::write(&molecule, SmilesWriteOptions::canonical())?.0,
//!     "O=C(O)c1ccc([N+](=O)[O-])cc1",
//! );
//! // The second molecule of the input, whose nitro group was rewritten, whose
//! // counterion was removed, and whose carboxylate gained a hydrogen.
//! assert_eq!(acid.source(), 1);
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

pub use error::StandardizationError;
pub use mixture::{
    standardize, MixtureAtom, Standardization, StandardizationChange, StandardizedMolecule,
};
pub use normalize::NormalizationRule;
pub use options::{StandardizationOptions, StandardizationStep};
