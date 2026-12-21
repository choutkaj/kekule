//! The solvents that parameter sets are fitted for.

/// A solvent of the ALPB model: one of the 25 solvents of xtb's ALPB model
/// (Ehlert et al. 2021, Table 1), each with a bundled parameter set per
/// charge model.
///
/// The model itself reads only the solvent's permittivity, which a parameter
/// set holds; the solvent picks the set. [`AlpbSolvent::find`] takes the
/// solvent's identifier, such as `octanol_wet`, its name, or one of the
/// names xtb uses for it, such as `woctanol` or `h2o`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlpbSolvent {
    id: &'static str,
    name: &'static str,
    xtb_names: &'static [&'static str],
    dielectric: f64,
}

const fn solvent(
    id: &'static str,
    name: &'static str,
    xtb_names: &'static [&'static str],
    dielectric: f64,
) -> AlpbSolvent {
    AlpbSolvent {
        id,
        name,
        xtb_names,
        dielectric,
    }
}

/// The solvents of alpb-ff's `spec/solvents.json`, in its order.
static SOLVENTS: [AlpbSolvent; 25] = [
    solvent("acetone", "acetone", &["acetone"], 20.493),
    solvent("acetonitrile", "acetonitrile", &["acetonitrile"], 35.688),
    solvent("aniline", "aniline", &["aniline"], 6.8882),
    solvent("benzaldehyde", "benzaldehyde", &["benzaldehyde"], 18.22),
    solvent("benzene", "benzene", &["benzene"], 2.2706),
    solvent(
        "dichloromethane",
        "dichloromethane",
        &["ch2cl2", "dichloromethane"],
        8.93,
    ),
    solvent("chloroform", "chloroform", &["chcl3", "chloroform"], 4.7113),
    solvent(
        "carbon_disulfide",
        "carbon disulfide",
        &["cs2", "carbondisulfide"],
        2.6105,
    ),
    solvent("dioxane", "1,4-dioxane", &["dioxane"], 2.2099),
    solvent(
        "dmf",
        "N,N-dimethylformamide",
        &["dmf", "dimethylformamide"],
        37.219,
    ),
    solvent(
        "dmso",
        "dimethyl sulfoxide",
        &["dmso", "dimethylsulfoxide"],
        46.826,
    ),
    solvent("ethanol", "ethanol", &["ethanol"], 24.852),
    solvent("ether", "diethyl ether", &["ether", "diethylether"], 4.24),
    solvent("ethyl_acetate", "ethyl acetate", &["ethylacetate"], 5.9867),
    solvent("furan", "furan", &["furan", "furane"], 2.94),
    solvent("hexadecane", "n-hexadecane", &["hexadecane"], 2.0402),
    solvent("hexane", "n-hexane", &["hexane", "n-hexane"], 1.8819),
    solvent("methanol", "methanol", &["methanol"], 32.613),
    solvent("nitromethane", "nitromethane", &["nitromethane"], 36.562),
    solvent("octanol", "1-octanol", &["octanol"], 9.8629),
    solvent(
        "octanol_wet",
        "water-saturated 1-octanol",
        &["woctanol", "octanol(wet)"],
        9.8629,
    ),
    solvent("phenol", "phenol", &["phenol"], 12.4),
    solvent("toluene", "toluene", &["toluene"], 2.3741),
    solvent(
        "thf",
        "tetrahydrofuran",
        &["thf", "tetrahydrofuran"],
        7.4257,
    ),
    solvent("water", "water", &["water", "h2o"], 78.5),
];

impl AlpbSolvent {
    /// Every solvent, in the order of alpb-ff's registry.
    pub fn all() -> &'static [AlpbSolvent] {
        &SOLVENTS
    }

    /// The solvent with this identifier, name or xtb name, compared without
    /// regard to ASCII case, or `None` if there is none.
    ///
    /// ```
    /// use kekule_alpb::AlpbSolvent;
    ///
    /// assert_eq!(AlpbSolvent::find("CH2Cl2").unwrap().id(), "dichloromethane");
    /// assert_eq!(AlpbSolvent::find("woctanol").unwrap().id(), "octanol_wet");
    /// assert!(AlpbSolvent::find("ammonia").is_none());
    /// ```
    pub fn find(name: &str) -> Option<&'static AlpbSolvent> {
        let name = name.trim();
        SOLVENTS.iter().find(|solvent| {
            std::iter::once(&solvent.id)
                .chain([&solvent.name])
                .chain(solvent.xtb_names)
                .any(|known| known.eq_ignore_ascii_case(name))
        })
    }

    /// Water, the default solvent.
    pub fn water() -> &'static AlpbSolvent {
        &SOLVENTS[SOLVENTS.len() - 1]
    }

    /// The identifier of the solvent, such as `octanol_wet`; parameter sets
    /// name their solvent by it.
    pub const fn id(&self) -> &'static str {
        self.id
    }

    /// The name of the solvent, such as `water-saturated 1-octanol`.
    pub const fn name(&self) -> &'static str {
        self.name
    }

    /// The names xtb and tblite give the solvent, such as `woctanol`.
    pub const fn xtb_names(&self) -> &'static [&'static str] {
        self.xtb_names
    }

    /// The relative permittivity at 298 K that the bundled sets state.
    pub const fn dielectric(&self) -> f64 {
        self.dielectric
    }
}

#[cfg(test)]
mod tests;
