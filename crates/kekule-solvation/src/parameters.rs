//! Parameter sets: the model's constants and its values per atom type.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::{Arc, OnceLock};

use kekule_chem::charges::ChargeOrigin;

use crate::SolvationError;

mod file;

/// A set of ALPB parameters, fitted for one partial-charge model.
///
/// Two sets ship with the crate: [`AlpbParameters::ash`], for the Ash NAGL
/// charges, and the less accurate [`AlpbParameters::eeq_graph`], for EEQ-graph
/// charges. [`AlpbParameters::from_json`] reads another set. Solvation energies
/// depend strongly on the charges, so a set names its [charge
/// model](Self::charge_model), and
/// [`AlpbPotential::new`](crate::AlpbPotential::new) checks it.
///
/// Cloning a set is cheap: clones share its values.
#[derive(Clone)]
pub struct AlpbParameters(Arc<Set>);

struct Set {
    name: String,
    description: Option<String>,
    charge_model: String,
    sources: Vec<String>,
    license: Option<&'static str>,
    globals: Globals,
    types: BTreeMap<String, AtomValues>,
}

/// The model's constants, in nm, kJ/mol and e.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Globals {
    /// The solvent's relative permittivity.
    pub(crate) dielectric: f64,
    /// The constant `alpha` of the shape correction.
    pub(crate) alpha: f64,
    /// The constant `zeta` of the P16 kernel.
    pub(crate) zeta: f64,
    /// The rescaling coefficients of the Born radii.
    pub(crate) obc: [f64; 3],
    /// The scale of the Born radii.
    pub(crate) born_scale: f64,
    /// What an intrinsic radius loses to become a reduced radius.
    pub(crate) born_offset: f64,
    /// The probe radius added to every surface radius.
    pub(crate) probe_radius: f64,
    /// The half-width of the surface switch.
    pub(crate) smoothing: f64,
    /// The constant shift.
    pub(crate) shift: f64,
}

/// The values of one atom type.
#[derive(Debug, Clone, Copy)]
pub(crate) struct AtomValues {
    /// The intrinsic radius of the Born and shape terms, nm.
    pub(crate) born_radius: f64,
    /// The factor on the reduced radius with which an atom descreens others.
    pub(crate) descreening: f64,
    /// The surface radius without the probe, nm.
    pub(crate) surface_radius: f64,
    /// Surface tension, kJ/(mol nm^2).
    pub(crate) surface_tension: f64,
    /// Energy per squared charge of the fully exposed atom, kJ/(mol e^2).
    pub(crate) charge_surface: f64,
}

impl AlpbParameters {
    /// The set fitted for the charges of OpenFF's Ash NAGL model,
    /// `kekule_nagl::NaglModel::ash()`, which are also those of the Rosemary
    /// force field. The most accurate set: use it where Ash charges are
    /// available.
    ///
    /// Licensed under CC BY-SA 4.0; see [`Self::license`].
    pub fn ash() -> Self {
        static ASH: OnceLock<AlpbParameters> = OnceLock::new();
        ASH.get_or_init(|| {
            Self::shipped(
                include_str!("../data/parameters/ash.json"),
                include_str!("../data/parameters/ash.json.license"),
            )
        })
        .clone()
    }

    /// The set fitted for the charges of
    /// [`kekule::charges::EeqGraph`](kekule_chem::charges::EeqGraph), for
    /// molecules without Ash charges or programs without `kekule-nagl`.
    ///
    /// It covers the same ten elements as [`Self::ash`], not all those of the
    /// charge model, and is less accurate. Errors on the same test molecules:
    ///
    /// | | EEQ-graph | Ash |
    /// |---|---|---|
    /// | Torsional forces, external test set, relative | 0.83 | 0.72 |
    /// | Atomic forces, external test set, relative | 0.52 | 0.32 |
    /// | Hydration free energy, FreeSolv, kJ/mol | 5.2 | 3.8 |
    /// | Hydration free energy, SolProp, kJ/mol | 7.4 | 6.9 |
    /// | Hydration free energy, FlexiSol, kJ/mol | 14.1 | 10.1 |
    /// | Solvation free energy of ions, kJ/mol | 23.4 | 10.5 |
    ///
    /// A relative error of 1 is that of a model without solvent forces.
    ///
    /// - Molecules with four or more fluorine atoms come out far too soluble,
    ///   with a mean absolute error of 33 kJ/mol, worse than an estimate from the
    ///   numbers of atoms.
    /// - It is not suited to ions. Their median error is 16 kJ/mol, and
    ///   hydroxide is wrong by 198 kJ/mol.
    /// - For the drug-like molecules of FlexiSol it is not shown to be better
    ///   than an estimate from the numbers of atoms.
    ///
    /// Licensed under CC BY-SA 4.0; see [`Self::license`].
    pub fn eeq_graph() -> Self {
        static EEQ_GRAPH: OnceLock<AlpbParameters> = OnceLock::new();
        EEQ_GRAPH
            .get_or_init(|| {
                Self::shipped(
                    include_str!("../data/parameters/eeq-graph.json"),
                    include_str!("../data/parameters/eeq-graph.json.license"),
                )
            })
            .clone()
    }

    fn shipped(text: &str, license: &'static str) -> Self {
        let set = file::parse(text).expect("the shipped parameter sets are valid");
        Self(Arc::new(Set {
            license: Some(license),
            ..set
        }))
    }

    /// Reads a parameter set in version 5 of the `alpb-ff/parameters` format,
    /// which the crate's `MODEL.md` describes.
    ///
    /// # Errors
    ///
    /// [`SolvationError`] if the text is not such a file, or a value is
    /// out of range.
    pub fn from_json(text: &str) -> Result<Self, SolvationError> {
        file::parse(text).map(|set| Self(Arc::new(set)))
    }

    /// The name of the set.
    pub fn name(&self) -> &str {
        &self.0.name
    }

    /// What the set says about itself, if anything.
    pub fn description(&self) -> Option<&str> {
        self.0.description.as_deref()
    }

    /// The model whose charges the set was fitted for.
    ///
    /// This is the [ID](ChargeOrigin::model_id) that the origin of such
    /// charges gives, such as `openff-gnn-am1bcc-1.0.0`, or for a model
    /// without one its [name](ChargeOrigin::model), such as
    /// `kekule.gasteiger`.
    pub fn charge_model(&self) -> &str {
        &self.0.charge_model
    }

    /// The data and literature the set is based on.
    pub fn sources(&self) -> &[String] {
        &self.0.sources
    }

    /// The license and attribution of a shipped set, or `None` for one read
    /// from a file.
    ///
    /// The shipped sets are licensed under CC BY-SA 4.0, apart from the crate's
    /// code, because they are fitted to data under that license. Software that
    /// redistributes one keeps this text available to its users.
    pub fn license(&self) -> Option<&'static str> {
        self.0.license
    }

    pub(crate) fn globals(&self) -> &Globals {
        &self.0.globals
    }

    /// The values of `atom_type`: the first entry along `H.N.plus`, `H.N`,
    /// `H`, or `None` if there is none.
    pub(crate) fn resolve(&self, atom_type: &str) -> Option<AtomValues> {
        fallbacks(atom_type).find_map(|key| self.0.types.get(key).copied())
    }
}

impl fmt::Debug for AlpbParameters {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlpbParameters")
            .field("name", &self.name())
            .field("charge_model", &self.charge_model())
            .finish_non_exhaustive()
    }
}

/// The type itself, then without its last qualifier, down to the element.
fn fallbacks(atom_type: &str) -> impl Iterator<Item = &str> {
    std::iter::successors(Some(atom_type), |key| {
        key.rsplit_once('.').map(|(head, _)| head)
    })
}

/// The charge model of `origin`, as [`AlpbParameters::charge_model`] names it.
pub(crate) fn charge_model(origin: &ChargeOrigin) -> &str {
    origin.model_id().unwrap_or(origin.model().as_str())
}

#[cfg(test)]
mod tests;
