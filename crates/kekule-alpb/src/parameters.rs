//! Parameter sets: the model's constants and its values per atom type.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::{Arc, OnceLock};

use kekule::charges::{ChargeOrigin, PartialCharges};
use kekule_nagl::NaglOrigin;

use crate::kernels::lebedev::LebedevGrid;
use crate::{AlpbError, AlpbParametersError};

mod file;

/// A set of ALPB parameters, fitted for one partial-charge model.
///
/// Two sets ship with the crate: [`AlpbParameters::ash`] for the Ash NAGL
/// model and [`AlpbParameters::gasteiger`] for Kekule's Gasteiger charges.
/// [`AlpbParameters::for_charges`] picks the one that fits given charges, and
/// [`AlpbParameters::from_json`] reads a set fitted for any other model.
///
/// Solvation energies depend strongly on the charges, so a set names its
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
    types: BTreeMap<String, TypeValues>,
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
    /// The quadrature grid of every atom's surface.
    pub(crate) grid: &'static LebedevGrid,
    /// The constant shift.
    pub(crate) shift: f64,
}

/// The values of one atom type; an absent one falls back to the next type
/// along the chain.
#[derive(Debug, Clone, Copy)]
struct TypeValues([Option<f64>; FIELDS.len()]);

/// The names of a type's values in a parameter file, in the order of
/// [`AtomValues`]'s fields.
const FIELDS: [&str; 5] = [
    "born_radius_nm",
    "descreening",
    "sasa_radius_nm",
    "surface_tension_kj_per_mol_nm2",
    "hbond_strength_kj_per_mol_e2",
];

/// The resolved values of one atom type.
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
    /// Hydrogen-bond strength, kJ/(mol e^2).
    pub(crate) hydrogen_bond: f64,
}

/// A set that ships with the crate.
struct Bundled {
    json: &'static str,
    license: &'static str,
    set: OnceLock<AlpbParameters>,
}

impl Bundled {
    const fn new(json: &'static str, license: &'static str) -> Self {
        Self {
            json,
            license,
            set: OnceLock::new(),
        }
    }

    fn get(&self) -> AlpbParameters {
        self.set
            .get_or_init(|| {
                let set = file::parse(self.json).expect("the bundled parameter sets are valid");
                AlpbParameters(Arc::new(Set {
                    license: Some(self.license),
                    ..set
                }))
            })
            .clone()
    }
}

static ASH: Bundled = Bundled::new(
    include_str!("../data/parameters/ash.json"),
    include_str!("../data/parameters/ash.json.license"),
);

static GASTEIGER: Bundled = Bundled::new(
    include_str!("../data/parameters/gasteiger.json"),
    include_str!("../data/parameters/gasteiger.json.license"),
);

impl AlpbParameters {
    /// The set fitted for the charges of OpenFF's Ash NAGL model,
    /// `kekule_nagl::NaglModel::ash()`, which are also those of the Rosemary
    /// force field.
    ///
    /// Licensed under CC BY-SA 4.0; see [`Self::license`].
    pub fn ash() -> Self {
        ASH.get()
    }

    /// The set fitted for Kekule's Gasteiger charges with their default
    /// options, [`kekule::charges::Gasteiger::default`].
    ///
    /// Licensed under CC BY-SA 4.0; see [`Self::license`].
    pub fn gasteiger() -> Self {
        GASTEIGER.get()
    }

    /// The shipped set that was fitted for the model of `charges`.
    ///
    /// The first molecule instance with more than one atom decides, because
    /// the charge of a lone atom is the same in every model.
    /// [`AlpbPotential::new`](crate::AlpbPotential::new) then checks all
    /// instances.
    ///
    /// # Errors
    ///
    /// [`AlpbError::NoParameters`] if no shipped set is for that model. Read
    /// a set fitted for it with [`Self::from_json`].
    pub fn for_charges(charges: &PartialCharges) -> Result<Self, AlpbError> {
        let mut instances = charges.topology().instances();
        let instance = instances
            .find(|instance| instance.molecule().atom_count() > 1)
            .or_else(|| charges.topology().instances().next())
            .expect("a topology has at least one instance");
        let origin = &charges.origins()[instance.id().index()];
        let model = charge_model(origin);
        [Self::ash(), Self::gasteiger()]
            .into_iter()
            .find(|set| set.charge_model() == model)
            .ok_or_else(|| AlpbError::NoParameters {
                instance: instance.id(),
                charge_model: model.into(),
            })
    }

    /// Reads a parameter set in version 3 of the `alpb-ff/parameters` format,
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

    /// The license and attribution of a shipped set, or `None` for one read
    /// from a file.
    ///
    /// The shipped sets are licensed under CC BY-SA 4.0, apart from the
    /// crate's code, because they are fitted to data under that license.
    /// Software that redistributes them keeps this text available to its
    /// users.
    pub fn license(&self) -> Option<&'static str> {
        self.0.license
    }

    pub(crate) fn globals(&self) -> &Globals {
        &self.0.globals
    }

    /// The values of `atom_type`, each from the first type along
    /// `H.N.plus`, `H.N`, `H` that has it.
    ///
    /// # Errors
    ///
    /// The name of the first value that no type along the chain has.
    pub(crate) fn resolve(&self, atom_type: &str) -> Result<AtomValues, &'static str> {
        let mut values = [0.0; FIELDS.len()];
        for (field, value) in values.iter_mut().enumerate() {
            *value = fallbacks(atom_type)
                .find_map(|key| self.0.types.get(key)?.0[field])
                .ok_or(FIELDS[field])?;
        }
        let [born_radius, descreening, surface_radius, surface_tension, hydrogen_bond] = values;
        Ok(AtomValues {
            born_radius,
            descreening,
            surface_radius,
            surface_tension,
            hydrogen_bond,
        })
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
