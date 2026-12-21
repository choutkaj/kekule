//! The parameter sets that ship with the crate, one per charge model and
//! solvent.

use std::fmt;
use std::sync::{Arc, OnceLock};

use super::{file, AlpbParameters, Set};

/// A partial-charge model that the crate ships parameter sets for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum AlpbChargeModel {
    /// OpenFF's Ash NAGL model, `kekule_nagl::NaglModel::ash()`, whose
    /// AM1-BCC charges are also those of the Rosemary force field.
    Ash,
    /// [`kekule::charges::Gasteiger`] with its default options.
    Gasteiger,
}

impl AlpbChargeModel {
    /// Every charge model with shipped sets.
    pub const fn all() -> &'static [AlpbChargeModel] {
        &[Self::Ash, Self::Gasteiger]
    }

    /// The model's name as parameter sets give it in `charge_model`:
    /// `openff-gnn-am1bcc-1.0.0` or `kekule.gasteiger`.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Ash => "openff-gnn-am1bcc-1.0.0",
            Self::Gasteiger => "kekule.gasteiger",
        }
    }

    /// The model with this [name](Self::name), or `None`.
    pub fn from_name(name: &str) -> Option<Self> {
        Self::all()
            .iter()
            .copied()
            .find(|model| model.name() == name)
    }
}

impl fmt::Display for AlpbChargeModel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A set that ships with the crate, read when first asked for.
pub(super) struct Entry {
    pub(super) charge_model: AlpbChargeModel,
    /// The file under `data/parameters`, `<charges>/<solvent>.json`.
    path: &'static str,
    json: &'static str,
    license: &'static str,
    set: OnceLock<AlpbParameters>,
}

impl Entry {
    /// The identifier of the set's solvent, from its path.
    pub(super) fn solvent(&self) -> &'static str {
        let (_, file) = self.path.split_once('/').expect("paths have a directory");
        file.strip_suffix(".json").expect("paths end in .json")
    }

    pub(super) fn get(&self) -> AlpbParameters {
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

/// One registry entry: the charge model and the file of the set, with its
/// license notice beside it.
macro_rules! set {
    ($charges:ident, $path:literal) => {
        Entry {
            charge_model: AlpbChargeModel::$charges,
            path: $path,
            json: include_str!(concat!("../../data/parameters/", $path)),
            license: include_str!(concat!("../../data/parameters/", $path, ".license")),
            set: OnceLock::new(),
        }
    };
}

/// Every bundled set. `tools/install_parameters.py` reads the paths.
pub(super) static SETS: [Entry; 50] = [
    set!(Ash, "ash/acetone.json"),
    set!(Ash, "ash/acetonitrile.json"),
    set!(Ash, "ash/aniline.json"),
    set!(Ash, "ash/benzaldehyde.json"),
    set!(Ash, "ash/benzene.json"),
    set!(Ash, "ash/dichloromethane.json"),
    set!(Ash, "ash/chloroform.json"),
    set!(Ash, "ash/carbon_disulfide.json"),
    set!(Ash, "ash/dioxane.json"),
    set!(Ash, "ash/dmf.json"),
    set!(Ash, "ash/dmso.json"),
    set!(Ash, "ash/ethanol.json"),
    set!(Ash, "ash/ether.json"),
    set!(Ash, "ash/ethyl_acetate.json"),
    set!(Ash, "ash/furan.json"),
    set!(Ash, "ash/hexadecane.json"),
    set!(Ash, "ash/hexane.json"),
    set!(Ash, "ash/methanol.json"),
    set!(Ash, "ash/nitromethane.json"),
    set!(Ash, "ash/octanol.json"),
    set!(Ash, "ash/octanol_wet.json"),
    set!(Ash, "ash/phenol.json"),
    set!(Ash, "ash/toluene.json"),
    set!(Ash, "ash/thf.json"),
    set!(Ash, "ash/water.json"),
    set!(Gasteiger, "gasteiger/acetone.json"),
    set!(Gasteiger, "gasteiger/acetonitrile.json"),
    set!(Gasteiger, "gasteiger/aniline.json"),
    set!(Gasteiger, "gasteiger/benzaldehyde.json"),
    set!(Gasteiger, "gasteiger/benzene.json"),
    set!(Gasteiger, "gasteiger/dichloromethane.json"),
    set!(Gasteiger, "gasteiger/chloroform.json"),
    set!(Gasteiger, "gasteiger/carbon_disulfide.json"),
    set!(Gasteiger, "gasteiger/dioxane.json"),
    set!(Gasteiger, "gasteiger/dmf.json"),
    set!(Gasteiger, "gasteiger/dmso.json"),
    set!(Gasteiger, "gasteiger/ethanol.json"),
    set!(Gasteiger, "gasteiger/ether.json"),
    set!(Gasteiger, "gasteiger/ethyl_acetate.json"),
    set!(Gasteiger, "gasteiger/furan.json"),
    set!(Gasteiger, "gasteiger/hexadecane.json"),
    set!(Gasteiger, "gasteiger/hexane.json"),
    set!(Gasteiger, "gasteiger/methanol.json"),
    set!(Gasteiger, "gasteiger/nitromethane.json"),
    set!(Gasteiger, "gasteiger/octanol.json"),
    set!(Gasteiger, "gasteiger/octanol_wet.json"),
    set!(Gasteiger, "gasteiger/phenol.json"),
    set!(Gasteiger, "gasteiger/toluene.json"),
    set!(Gasteiger, "gasteiger/thf.json"),
    set!(Gasteiger, "gasteiger/water.json"),
];

/// The bundled set of `charge_model` for the solvent `solvent`, an
/// identifier.
pub(super) fn find(charge_model: AlpbChargeModel, solvent: &str) -> Option<&'static Entry> {
    SETS.iter()
        .find(|entry| entry.charge_model == charge_model && entry.solvent() == solvent)
}
