//! The UFF atomic parameter table and its public atom-type view.
use kekule::units::{Quantity, CANONICAL_ANGLE_UNIT, CANONICAL_ENERGY_UNIT, CANONICAL_LENGTH_UNIT};

mod table;

/// Kilojoules per kilocalorie: RDKit's UFF energies are in kcal/mol.
pub(crate) const KCAL: f64 = 4.184;
/// Nanometres per ångström: RDKit's UFF lengths are in Å.
pub(crate) const ANGSTROM: f64 = 0.1;

/// One row of the UFF parameter table, in RDKit's units: lengths in Å,
/// `theta0` in degrees, energies in kcal/mol, `xi` in eV.
#[derive(Debug, PartialEq)]
pub(crate) struct AtomicParameters {
    pub(crate) label: &'static str,
    /// Valence bond radius.
    pub(crate) r1: f64,
    /// Natural valence angle, in degrees as tabulated.
    pub(crate) theta0: f64,
    /// Nonbonded distance.
    pub(crate) x1: f64,
    /// Nonbonded well depth.
    pub(crate) d1: f64,
    /// Effective charge.
    pub(crate) z1: f64,
    /// sp3 torsional barrier.
    pub(crate) v1: f64,
    /// sp2 torsional constant.
    pub(crate) u1: f64,
    /// GMP electronegativity.
    pub(crate) xi: f64,
}

impl AtomicParameters {
    /// The natural angle in radians, converted as RDKit converts it.
    pub(crate) fn theta0_radians(&self) -> f64 {
        self.theta0 * std::f64::consts::PI / 180.0
    }
}

/// The table row for a label, such as `C_R`.
pub(crate) fn lookup(label: &str) -> Option<&'static AtomicParameters> {
    table::TABLE.iter().find(|row| row.label == label)
}

/// A UFF atom type: a row of the parameter table that atom typing assigned.
///
/// Labels follow UFF's convention: the element symbol padded with `_` to two
/// characters, a hybridization digit (`1`, `2`, `3`, `5`, `6`) or `R` for a
/// conjugated sp2 carbon, nitrogen, oxygen or sulfur, and for some elements
/// the formal oxidation state, as in `C_3`, `N_R`, `S_3+6` or `Fe6+2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UffAtomType {
    pub(crate) parameters: &'static AtomicParameters,
}

impl UffAtomType {
    /// The atom-type label, such as `C_R`.
    pub fn label(&self) -> &'static str {
        self.parameters.label
    }

    /// The valence bond radius `r_i`, in nm.
    pub fn bond_radius(&self) -> Quantity<f64> {
        Quantity::new(self.parameters.r1 * ANGSTROM, CANONICAL_LENGTH_UNIT)
    }

    /// The natural valence angle `theta_0`, in rad.
    pub fn angle(&self) -> Quantity<f64> {
        Quantity::new(self.parameters.theta0_radians(), CANONICAL_ANGLE_UNIT)
    }

    /// The nonbonded distance `x_i`, in nm. A pair's Lennard-Jones minimum is
    /// the geometric mean of its two distances.
    pub fn vdw_distance(&self) -> Quantity<f64> {
        Quantity::new(self.parameters.x1 * ANGSTROM, CANONICAL_LENGTH_UNIT)
    }

    /// The nonbonded well depth `D_i`, in kJ/mol. A pair's well depth is the
    /// geometric mean of its two depths.
    pub fn vdw_depth(&self) -> Quantity<f64> {
        Quantity::new(self.parameters.d1 * KCAL, CANONICAL_ENERGY_UNIT)
    }
}

#[cfg(test)]
mod tests;
