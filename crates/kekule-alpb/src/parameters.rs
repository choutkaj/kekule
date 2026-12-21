//! Parameter sets: the model's constants and the values of each element.

use std::collections::BTreeMap;
use std::fmt;
use std::path::Path;
use std::sync::Arc;

use kekule::charges::{ChargeOrigin, PartialCharges};
use kekule::molecule::Element;
use kekule_nagl::NaglOrigin;

use crate::kernels::lebedev::LebedevGrid;
use crate::{AlpbError, AlpbParametersError, AlpbSolvent};

mod bundled;
mod file;

pub use bundled::AlpbChargeModel;

/// A set of ALPB parameters, fitted for one solvent and one partial-charge
/// model.
///
/// The crate ships a set for every pair of an [`AlpbSolvent`] and an
/// [`AlpbChargeModel`]; [`AlpbParameters::bundled`] gives it.
/// [`AlpbParameters::for_charges_in`] picks the one that fits given charges,
/// and [`AlpbParameters::from_json`] and [`AlpbParameters::from_file`] read a
/// set fitted for any other solvent or charge model.
///
/// Solvation energies depend strongly on the charges, so a set names its
/// [charge model](Self::charge_model), and
/// [`AlpbPotential::new`](crate::AlpbPotential::new) checks it. The model
/// reads only the solvent's permittivity, which the set holds, so a set is
/// for exactly one solvent.
///
/// Cloning a set is cheap: clones share its values.
#[derive(Clone)]
pub struct AlpbParameters(Arc<Set>);

struct Set {
    name: String,
    description: Option<String>,
    solvent: String,
    charge_model: String,
    status: AlpbSetStatus,
    sources: Vec<String>,
    license: Option<&'static str>,
    globals: Globals,
    /// The values of each element, by atomic number.
    elements: BTreeMap<u8, AtomValues>,
}

/// Whether a parameter set was fitted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum AlpbSetStatus {
    /// Fitted to solvation data for its solvent and charge model.
    Fitted,
    /// Values from the literature or a starting point, not fitted and not
    /// validated. The bundled water sets are such placeholders until their
    /// fits are installed.
    Unfitted,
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

/// The values of one element.
#[derive(Debug, Clone, Copy, PartialEq)]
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

impl AlpbParameters {
    /// The bundled set for `charge_model` and `solvent`.
    ///
    /// `solvent` is anything [`AlpbSolvent::find`] takes: the identifier,
    /// such as `octanol_wet`, the name, or a name xtb uses, such as `woctanol`.
    ///
    /// ```
    /// use kekule_alpb::{AlpbChargeModel, AlpbParameters};
    ///
    /// let chloroform = AlpbParameters::bundled(AlpbChargeModel::Ash, "chcl3")?;
    /// assert_eq!(chloroform.solvent(), "chloroform");
    /// assert_eq!(chloroform.dielectric(), 4.7113);
    /// # Ok::<(), kekule_alpb::AlpbError>(())
    /// ```
    ///
    /// Each set has a [license](Self::license) apart from the crate's code.
    ///
    /// # Errors
    ///
    /// [`AlpbError::NoBundledSet`] if no bundled set is for that pair, as for
    /// a solvent that is none of [`AlpbSolvent::all`].
    pub fn bundled(charge_model: AlpbChargeModel, solvent: &str) -> Result<Self, AlpbError> {
        AlpbSolvent::find(solvent)
            .and_then(|found| bundled::find(charge_model, found.id()))
            .map(bundled::Entry::get)
            .ok_or_else(|| AlpbError::NoBundledSet {
                charge_model,
                solvent: solvent.into(),
            })
    }

    /// The bundled set for water and the charges of OpenFF's Ash NAGL model,
    /// `kekule_nagl::NaglModel::ash()`, which are also those of the Rosemary
    /// force field.
    pub fn ash() -> Self {
        Self::water(AlpbChargeModel::Ash)
    }

    /// The bundled set for water and Kekule's Gasteiger charges with their
    /// default options, [`kekule::charges::Gasteiger::default`].
    pub fn gasteiger() -> Self {
        Self::water(AlpbChargeModel::Gasteiger)
    }

    fn water(charge_model: AlpbChargeModel) -> Self {
        bundled::find(charge_model, AlpbSolvent::water().id())
            .expect("every charge model has a water set")
            .get()
    }

    /// The bundled water set that was fitted for the model of `charges`:
    /// [`Self::for_charges_in`] with water.
    ///
    /// # Errors
    ///
    /// As [`Self::for_charges_in`].
    pub fn for_charges(charges: &PartialCharges) -> Result<Self, AlpbError> {
        Self::for_charges_in(charges, AlpbSolvent::water().id())
    }

    /// The bundled set for `solvent` that was fitted for the model of
    /// `charges`.
    ///
    /// The first molecule instance with more than one atom decides, because
    /// the charge of a lone atom is the same in every model.
    /// [`AlpbPotential::new`](crate::AlpbPotential::new) then checks all
    /// instances. `solvent` is anything [`AlpbSolvent::find`] takes.
    ///
    /// # Errors
    ///
    /// - [`AlpbError::NoParameters`] if no bundled set is for that charge
    ///   model. Read a set fitted for it with [`Self::from_file`].
    /// - [`AlpbError::NoBundledSet`] if none is for that solvent.
    pub fn for_charges_in(charges: &PartialCharges, solvent: &str) -> Result<Self, AlpbError> {
        let mut instances = charges.topology().instances();
        let instance = instances
            .find(|instance| instance.molecule().atom_count() > 1)
            .or_else(|| charges.topology().instances().next())
            .expect("a topology has at least one instance");
        let origin = &charges.origins()[instance.id().index()];
        let model = charge_model(origin);
        let model = AlpbChargeModel::from_name(model).ok_or_else(|| AlpbError::NoParameters {
            instance: instance.id(),
            charge_model: model.into(),
        })?;
        Self::bundled(model, solvent)
    }

    /// Reads a parameter set in version 4 of the `alpb-ff/parameters` format,
    /// which the crate's `MODEL.md` describes.
    ///
    /// # Errors
    ///
    /// [`AlpbParametersError`] if the text is not such a file, or a value is
    /// out of range. A file of version 3, whose values belong to atom types,
    /// is [`AlpbParametersError::UnsupportedVersion`].
    pub fn from_json(text: &str) -> Result<Self, AlpbParametersError> {
        file::parse(text).map(|set| Self(Arc::new(set)))
    }

    /// Reads a parameter file as [`Self::from_json`] does.
    ///
    /// # Errors
    ///
    /// [`AlpbParametersError::Io`] if the file cannot be read, otherwise as
    /// [`Self::from_json`].
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self, AlpbParametersError> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path).map_err(|error| AlpbParametersError::Io {
            path: path.into(),
            source: Arc::new(error),
        })?;
        Self::from_json(&text)
    }

    /// The name of the set.
    pub fn name(&self) -> &str {
        &self.0.name
    }

    /// What the set says about itself, if anything.
    pub fn description(&self) -> Option<&str> {
        self.0.description.as_deref()
    }

    /// The solvent the set was fitted for, as its file names it: for the
    /// bundled sets an [identifier](AlpbSolvent::id) such as `octanol_wet`.
    pub fn solvent(&self) -> &str {
        &self.0.solvent
    }

    /// The relative permittivity of the solvent, the only property of the
    /// solvent that the model reads.
    pub fn dielectric(&self) -> f64 {
        self.0.globals.dielectric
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

    /// Whether the set was fitted, as its provenance says.
    pub fn status(&self) -> AlpbSetStatus {
        self.0.status
    }

    /// The data and literature the set is based on.
    pub fn sources(&self) -> &[String] {
        &self.0.sources
    }

    /// The elements the set has values for, by atomic number.
    pub fn elements(&self) -> impl Iterator<Item = Element> + '_ {
        self.0
            .elements
            .keys()
            .map(|&z| Element::from_atomic_number(z).expect("keys are elements"))
    }

    /// The license and attribution of a bundled set, or `None` for one read
    /// from a file.
    ///
    /// The bundled sets are licensed apart from the crate's code: fitted
    /// sets under CC BY 4.0, or CC BY-SA 4.0 if they are fitted to data under
    /// that license, as this text says. Software that redistributes them
    /// keeps it available to its users.
    pub fn license(&self) -> Option<&'static str> {
        self.0.license
    }

    pub(crate) fn globals(&self) -> &Globals {
        &self.0.globals
    }

    /// The values of `element`, if the set has them.
    pub(crate) fn values(&self, element: Element) -> Option<AtomValues> {
        self.0.elements.get(&element.atomic_number()).copied()
    }
}

impl fmt::Debug for AlpbParameters {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlpbParameters")
            .field("name", &self.name())
            .field("solvent", &self.solvent())
            .field("charge_model", &self.charge_model())
            .finish_non_exhaustive()
    }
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
