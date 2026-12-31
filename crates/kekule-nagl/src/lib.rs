//! Native OpenFF NAGL graph-neural-network partial charges for Kekule.
//!
//! A [`NaglModel`] loads a data-only model bundle exported from an OpenFF
//! NAGL checkpoint and charges explicit-hydrogen molecules: an exact entry
//! of the model's lookup table first, otherwise neural inference, corrected
//! to conserve the formal charge. `NaglModel::ash` (default `ash` feature)
//! loads the bundled Ash model, `openff-gnn-am1bcc-1.0.0`, which OpenFF's
//! Rosemary force field requires.
#![cfg_attr(
    feature = "ash",
    doc = r#"
```
use kekule_chem::charges;
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_nagl::{NaglModel, NaglSource};

let mut topology = smiles::read("CCO", &Default::default())?.topology;
let perception = Perception::of(&topology)?;
kekule_chem::hydrogens::add_hydrogens(&mut topology, &perception, Default::default())?;
let model = NaglModel::ash()?;
let assigned = model.assign_charges(topology.molecule(0).unwrap())?;
assert_eq!(assigned.charges.len(), topology.atom_count());
assert!(matches!(assigned.source, NaglSource::Lookup { .. }));

// The same model through Kekule's charge-model contract.
let checked = charges::assign(&model, topology)?;
assert_eq!(checked.origins()[0].model().as_str(), "openff.nagl");
# Ok::<(), Box<dyn std::error::Error>>(())
```
"#
)]
//!
//! [`NaglModel`] implements [`kekule::charges::ChargeModel`](kekule_chem::charges::ChargeModel), so
//! [`kekule::charges::assign`](kekule_chem::charges::assign) charges each unique molecule of a topology
//! once and checks the result. `kekule-mm`'s OpenFF
//! parameterization takes it, as it takes any charge model, after a force
//! field's library charges.
//!
//! Charging consumes explicit-hydrogen molecules. It prepares private copies
//! as OpenFF NAGL does, with [`kekule::perception::prepare`](kekule_chem::perception::prepare), and never
//! changes the input. There is no molecule size limit: work grows linearly with the
//! molecule, and bounded searches only stop pathological patterns. Every
//! failure is a [`NaglError`] with a stable [`NaglErrorKind`]. See
//! `CONTRACT.md` for the supported models, lookup and normalization
//! semantics, and the validation record.
//!
//! The bundled Ash weights are CC BY 4.0 (see the `kekule-openff-ash` crate);
//! disable the default `ash` feature to load models only from files.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

mod bundle;
mod charge_model;
mod config;
mod error;
mod features;
mod identity;
mod model;
mod network;
mod search;

pub use charge_model::NaglOrigin;
pub use error::{NaglError, NaglErrorKind};
pub use model::{ModelIdentity, NaglCharges, NaglModel, NaglSource};

pub(crate) use error::{NaglError as Error, NaglErrorKind as ErrorKind, Result};

// Compile and run the contract's examples so they cannot drift from the API.
#[cfg(all(doctest, feature = "ash"))]
#[doc = include_str!("../CONTRACT.md")]
struct ContractExamples;

#[cfg(all(doctest, feature = "ash"))]
#[doc = include_str!("../README.md")]
struct ReadmeExamples;

#[cfg(test)]
fn reference_records() -> Vec<serde_json::Value> {
    let input =
        flate2::read::GzDecoder::new(&include_bytes!("../tests/fixtures/audit.json.gz")[..]);
    let report: serde_json::Value = serde_json::from_reader(input).unwrap();
    report["records"].as_array().unwrap().clone()
}

#[cfg(test)]
mod tests;
