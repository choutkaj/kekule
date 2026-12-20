//! The QEq parameter table.
//!
//! The rows are those of `resources/qeq.data.toml` in cheq 0.5.1,
//! Copyright (c) 2025 California Institute of Technology, Materials and
//! Process Simulation Center, under the MIT license; see LICENSE-CHEQ in this
//! folder. Rappé and Goddard published 16 of these elements in 1991; the
//! electronegativities of all are those of the UFF paper.

/// The QEq parameters of an element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Parameters {
    /// The electronegativity, in eV/e.
    pub(super) chi: f64,
    /// The idempotential, the Coulomb repulsion of two electrons of the
    /// atom, in eV/e².
    pub(super) hardness: f64,
    /// The covalent radius, in Å.
    pub(super) radius: f64,
    /// The principal quantum number of the valence shell.
    pub(super) shell: u8,
}

const fn row(chi: f64, hardness: f64, radius: f64, shell: u8) -> Parameters {
    Parameters {
        chi,
        hardness,
        radius,
        shell,
    }
}

/// The parameters of hydrogen to lawrencium, in atomic number order.
pub(super) const TABLE: [Parameters; 103] = [
    row(4.528, 13.8904, 0.371, 1), // H
    row(9.66, 29.84, 0.28, 1),     // He
    row(3.006, 4.772, 1.557, 2),   // Li
    row(4.877, 8.886, 0.96, 2),    // Be
    row(5.11, 9.5, 0.85, 2),       // B
    row(5.343, 10.126, 0.759, 2),  // C
    row(6.899, 11.76, 0.715, 2),   // N
    row(8.741, 13.364, 0.669, 2),  // O
    row(10.874, 14.948, 0.706, 2), // F
    row(11.04, 21.1, 0.58, 2),     // Ne
    row(2.843, 4.592, 2.085, 3),   // Na
    row(3.951, 7.386, 1.41, 3),    // Mg
    row(4.06, 7.18, 1.21, 3),      // Al
    row(4.168, 6.974, 1.176, 3),   // Si
    row(5.463, 8.0, 1.102, 3),     // P
    row(6.928, 8.972, 1.047, 3),   // S
    row(8.564, 9.892, 0.994, 3),   // Cl
    row(9.465, 12.71, 1.06, 3),    // Ar
    row(2.421, 3.84, 2.586, 4),    // K
    row(3.231, 5.76, 1.76, 4),     // Ca
    row(3.395, 6.16, 1.7, 4),      // Sc
    row(3.47, 6.76, 1.6, 4),       // Ti
    row(3.65, 6.82, 1.53, 4),      // V
    row(3.415, 7.73, 1.39, 4),     // Cr
    row(3.325, 8.21, 1.39, 4),     // Mn
    row(3.76, 8.28, 1.32, 4),      // Fe
    row(4.105, 8.35, 1.26, 4),     // Co
    row(4.465, 8.41, 1.24, 4),     // Ni
    row(4.2, 8.44, 1.32, 4),       // Cu
    row(5.106, 8.57, 1.22, 4),     // Zn
    row(3.641, 6.32, 1.22, 4),     // Ga
    row(4.051, 6.876, 1.2, 4),     // Ge
    row(5.188, 7.618, 1.19, 4),    // As
    row(6.428, 8.262, 1.2, 4),     // Se
    row(7.79, 8.85, 1.141, 4),     // Br
    row(8.505, 11.43, 1.16, 4),    // Kr
    row(2.331, 3.692, 2.77, 5),    // Rb
    row(3.024, 4.88, 1.95, 5),     // Sr
    row(3.83, 5.62, 1.9, 5),       // Y
    row(3.4, 7.1, 1.75, 5),        // Zr
    row(3.55, 6.76, 1.64, 5),      // Nb
    row(3.465, 7.51, 1.54, 5),     // Mo
    row(3.29, 7.98, 1.47, 5),      // Tc
    row(3.575, 8.03, 1.46, 5),     // Ru
    row(3.975, 8.01, 1.42, 5),     // Rh
    row(4.32, 8.0, 1.39, 5),       // Pd
    row(4.436, 6.268, 1.45, 5),    // Ag
    row(5.034, 7.914, 1.44, 5),    // Cd
    row(3.506, 5.792, 1.42, 5),    // In
    row(3.987, 6.248, 1.39, 5),    // Sn
    row(4.899, 6.684, 1.39, 5),    // Sb
    row(5.816, 7.052, 1.38, 5),    // Te
    row(6.822, 7.524, 1.333, 5),   // I
    row(7.595, 9.95, 1.4, 5),      // Xe
    row(2.183, 3.422, 2.984, 6),   // Cs
    row(2.814, 4.792, 2.15, 6),    // Ba
    row(2.8355, 5.483, 2.07, 6),   // La
    row(2.774, 5.384, 2.04, 6),    // Ce
    row(2.858, 5.128, 2.03, 6),    // Pr
    row(2.8685, 5.241, 2.01, 6),   // Nd
    row(2.881, 5.346, 1.99, 6),    // Pm
    row(2.9115, 5.439, 1.98, 6),   // Sm
    row(2.8785, 5.575, 1.98, 6),   // Eu
    row(3.1665, 5.949, 1.96, 6),   // Gd
    row(3.018, 5.668, 1.94, 6),    // Tb
    row(3.0555, 5.743, 1.92, 6),   // Dy
    row(3.127, 5.782, 1.92, 6),    // Ho
    row(3.1865, 5.829, 1.89, 6),   // Er
    row(3.2514, 5.8658, 1.9, 6),   // Tm
    row(3.2889, 5.93, 1.87, 6),    // Yb
    row(2.9629, 4.9258, 1.87, 6),  // Lu
    row(3.7, 6.8, 1.75, 6),        // Hf
    row(5.1, 5.7, 1.7, 6),         // Ta
    row(4.63, 6.62, 1.62, 6),      // W
    row(3.96, 7.84, 1.51, 6),      // Re
    row(5.14, 7.26, 1.44, 6),      // Os
    row(5.0, 8.0, 1.41, 6),        // Ir
    row(4.79, 8.86, 1.36, 6),      // Pt
    row(4.894, 5.172, 1.36, 6),    // Au
    row(6.27, 8.32, 1.32, 6),      // Hg
    row(3.2, 5.8, 1.45, 6),        // Tl
    row(3.9, 7.06, 1.46, 6),       // Pb
    row(4.69, 7.48, 1.48, 6),      // Bi
    row(4.21, 8.42, 1.4, 6),       // Po
    row(4.75, 9.5, 1.5, 6),        // At
    row(5.37, 10.74, 1.5, 6),      // Rn
    row(2.0, 4.0, 2.6, 7),         // Fr
    row(2.843, 4.868, 2.21, 7),    // Ra
    row(2.835, 5.67, 2.15, 7),     // Ac
    row(3.175, 5.81, 2.06, 7),     // Th
    row(2.985, 5.81, 2.0, 7),      // Pa
    row(3.341, 5.706, 1.96, 7),    // U
    row(3.549, 5.434, 1.9, 7),     // Np
    row(3.243, 5.638, 1.87, 7),    // Pu
    row(2.9895, 6.007, 1.8, 7),    // Am
    row(2.8315, 6.379, 1.69, 7),   // Cm
    row(3.1935, 6.071, 1.7, 7),    // Bk
    row(3.197, 6.202, 1.69, 7),    // Cf
    row(3.333, 6.178, 1.68, 7),    // Es
    row(3.4, 6.2, 1.67, 7),        // Fm
    row(3.47, 6.22, 1.66, 7),      // Md
    row(3.475, 6.35, 1.65, 7),     // No
    row(3.5, 6.4, 1.64, 7),        // Lr
];

/// The parameters of an element, or `None` beyond the table.
pub(super) fn parameters(atomic_number: u8) -> Option<Parameters> {
    TABLE
        .get(usize::from(atomic_number).checked_sub(1)?)
        .copied()
}
