//! Parameter sets: the model's constants and its values per atom type.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::{Arc, OnceLock};

use kekule::charges::ChargeOrigin;
use kekule_nagl::NaglOrigin;

use crate::AlpbParametersError;

mod file;

/// A set of ALPB parameters, fitted for one partial-charge model.
///
/// [`AlpbParameters::ash`] ships with the crate, for the Ash NAGL charges;
/// [`AlpbParameters::from_json`] reads another set. Solvation energies depend
/// strongly on the charges, so a set names its
/// [charge model](Self::charge_model), and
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
    /// The shipped set, fitted for the charges of OpenFF's Ash NAGL model,
    /// `kekule_nagl::NaglModel::ash()`, which are also those of the Rosemary
    /// force field.
    ///
    /// Licensed under CC BY-SA 4.0; see [`Self::license`].
    pub fn ash() -> Self {
        static ASH: OnceLock<AlpbParameters> = OnceLock::new();
        ASH.get_or_init(|| {
            let set = file::parse(include_str!("../data/parameters/ash.json"))
                .expect("the shipped parameter set is valid");
            Self(Arc::new(Set {
                license: Some(include_str!("../data/parameters/ash.json.license")),
                ..set
            }))
        })
        .clone()
    }

    /// Reads a parameter set in version 5 of the `alpb-ff/parameters` format,
    /// which the crate's `MODEL.md` describes.
    ///
    /// # Errors
    ///
    /// [`AlpbParametersError`] if the text is not such a file, or a value is
    /// out of range.
    pub fn from_json(text: &str) -> Result<Self, AlpbParametersError> {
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
    /// This is the [name](kekule::charges::ChargeModelName) of the charge
    /// model, such as `kekule.gasteiger`. NAGL models share one name, so a
    /// set for one of them gives its model file without `.pt`, such as
    /// `openff-gnn-am1bcc-1.0.0`.
    pub fn charge_model(&self) -> &str {
        &self.0.charge_model
    }

    /// The data and literature the set is based on.
    pub fn sources(&self) -> &[String] {
        &self.0.sources
    }

    /// The license and attribution of the shipped set, or `None` for one read
    /// from a file.
    ///
    /// The shipped set is licensed under CC BY-SA 4.0, apart from the crate's
    /// code, because it is fitted to data under that license. Software that
    /// redistributes it keeps this text available to its users.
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
    match origin.detail::<NaglOrigin>() {
        Some(nagl) => {
            let file = nagl.model().model_file();
            file.strip_suffix(".pt").unwrap_or(file)
        }
        None => origin.model().as_str(),
    }
}

#[cfg(test)]
mod tests;
