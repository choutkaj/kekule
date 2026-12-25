//! Tautomers of a molecule: enumeration, and one canonical tautomer.
//!
//! [`enumerate_tautomers`] applies the [`TautomerTransform`]s of its options
//! to the molecule and to every tautomer they give, until nothing new appears
//! or a limit is reached. Each [`Tautomer`] keeps every heavy atom of the
//! input and says which hydrogens moved and by which transforms.
//!
//! ```
//! use kekule::smiles;
//! use kekule::tautomers::{enumerate_tautomers, TautomerOptions};
//!
//! let input = smiles::to_molecules("Cc1cc[nH]n1")?.remove(0);
//! let set = enumerate_tautomers(&input, &TautomerOptions::default())?;
//! let [_, other] = set.tautomers() else { panic!("two tautomers") };
//!
//! assert_eq!(other.canonical_smiles(), Some("Cc1ccn[nH]1"));
//! // Atom by atom, the input's atoms, and the hydrogen that moved.
//! assert!(other.atom_map().iter().copied().eq(input.atom_ids().map(Some)));
//! let moved = other.moved_hydrogens()[0];
//! assert_eq!((moved.from().index(), moved.to().index()), (4, 5));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`canonical_tautomer`] gives the tautomer with the highest score, and among
//! equal scores the one with the least canonical SMILES. It is the same
//! whichever tautomer the input is, so its SMILES identifies them all.
//!
//! # Stereo
//!
//! A stereo element that a transform destroys in any tautomer, such as a
//! centre alpha to a ketone, is cleared from all of them, the input's own
//! entry included, because the tautomers interconvert. So is one that
//! means nothing without a cleared one. [`TautomerSet::cleared_stereo`] lists
//! them. All others stay.
//!
//! # Transforms and scores
//!
//! The transforms, the scores and the default limits are those of RDKit
//! 2026.03.3, after Sitzmann, Ihlenfeldt and Nicklaus, *J. Comput. Aided Mol.
//! Des.* **2010**, 24, 521. Like RDKit, a transform reads one canonical Kekulé
//! form of each aromatic system. RDKit only applies transforms forward. Some
//! have no reverse, so its set can depend on the tautomer it starts from. Here
//! every transform is also undone; [`TautomerOptions::with_reversible`]
//! restores RDKit's rule.
//!
//! Enumeration states which forms are related by moving hydrogens. It does not
//! estimate how stable they are, open or close rings, or change the total
//! charge or hydrogen count.

mod enumerate;
mod error;
mod frame;
mod identity;
mod options;
mod pattern;
mod score;
mod set;
mod transforms;

pub use error::TautomerError;
pub use options::TautomerOptions;
pub use set::{
    canonical_tautomer, enumerate_tautomers, enumerate_tautomers_with, CanonicalTautomer,
    MovedHydrogen, Tautomer, TautomerCompletion, TautomerSet, TautomerStep,
};
pub use transforms::TautomerTransform;
