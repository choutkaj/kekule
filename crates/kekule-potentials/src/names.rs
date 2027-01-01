//! The well-known names of energy components and energy terms.
//!
//! An energy component, a [`Sum`](crate::Sum) part and a singular term are
//! named by a `&'static str` that the potential defines. The names here are
//! the ones several potentials share, so that the molecular-mechanics
//! components of one potential and the solvation of another read alike. A
//! potential with components of its own names them itself, such as
//! `"alpb.polar"`; nothing validates a name. Names compare as text:
//!
//! ```
//! use kekule_potentials::names::{components, terms};
//!
//! assert_eq!(components::VAN_DER_WAALS, "van_der_waals");
//! assert_eq!(terms::HARMONIC_BOND, "harmonic_bond");
//! ```

/// The well-known names of energy components, as listed by
/// [`Potential::component_names`](crate::Potential::component_names).
pub mod components {
    /// Bond-stretch energy, `bonds`.
    pub const BONDS: &str = "bonds";
    /// Angle-bend energy, `angles`.
    pub const ANGLES: &str = "angles";
    /// Proper torsion energy, `proper_torsions`.
    pub const PROPER_TORSIONS: &str = "proper_torsions";
    /// Improper torsion (or out-of-plane) energy, `improper_torsions`.
    pub const IMPROPER_TORSIONS: &str = "improper_torsions";
    /// Van der Waals (dispersion and repulsion) energy, `van_der_waals`.
    pub const VAN_DER_WAALS: &str = "van_der_waals";
    /// Electrostatic energy, `electrostatics`.
    pub const ELECTROSTATICS: &str = "electrostatics";
    /// Solvation free energy of an implicit solvent model, `solvation`.
    pub const SOLVATION: &str = "solvation";
}

/// The well-known names of the kinds of energy terms whose coordinates can be
/// singular, as reported by
/// [`EvaluationErrorKind::InvalidGeometry`](crate::EvaluationErrorKind::InvalidGeometry).
pub mod terms {
    /// A harmonic bond stretch, `harmonic_bond`.
    pub const HARMONIC_BOND: &str = "harmonic_bond";
    /// A harmonic angle bend, `harmonic_angle`.
    pub const HARMONIC_ANGLE: &str = "harmonic_angle";
    /// An angle bend expanded in cosines of the angle, as in UFF,
    /// `cosine_angle`.
    pub const COSINE_ANGLE: &str = "cosine_angle";
    /// A proper torsion, `proper_torsion`.
    pub const PROPER_TORSION: &str = "proper_torsion";
    /// An improper torsion, `improper_torsion`.
    pub const IMPROPER_TORSION: &str = "improper_torsion";
    /// An inversion (out-of-plane) term, as in UFF, `inversion`.
    pub const INVERSION: &str = "inversion";
    /// A nonbonded (van der Waals or electrostatic) atom pair,
    /// `nonbonded_pair`.
    pub const NONBONDED_PAIR: &str = "nonbonded_pair";
    /// A term of an implicit solvent model, `solvation`.
    pub const SOLVATION: &str = "solvation";
}
