//! Reference bond lengths: the windows of length, in ångström, that each
//! formal bond order of an element pair occupies in drawn structures.
//!
//! A formal order is the order of a bond in one Lewis structure, so the
//! windows are those of drawn orders, not of bond strengths: a formal
//! double bond is as long as an aromatic bond, and a formal single bond
//! between two unsaturated atoms as short as one. The values for the pairs
//! of C, N, O, P and S were chosen from the distributions of the wwPDB
//! Chemical Component Dictionary's ideal coordinates per drawn order (the
//! dictionary is CC0), and agree with the tables of Allen et al. (*J. Chem.
//! Soc., Perkin Trans. 2* 1987, S1–S19). Every other pair uses sums of the
//! single-, double- and triple-bond covalent radii of Pyykkö and Atsumi
//! (*Chem. Eur. J.* 2009, 15, 186–197 and 12770–12779) and Pyykkö, Riedel
//! and Patzschke (*Chem. Eur. J.* 2005, 11, 3511–3520).

/// The lengths a formal double or triple bond of one element pair has.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct PairLengths {
    /// The shortest formal double bond.
    pub(super) double_min: f64,
    /// The longest formal double bond.
    pub(super) double_max: f64,
    /// The longest formal triple bond, or zero when the pair has none.
    pub(super) triple_max: f64,
}

/// Single-, double- and triple-bond covalent radii in ångström.
fn radii(z: u8) -> Option<[f64; 3]> {
    let pm: [u16; 3] = match z {
        1 => [32, 32, 32],
        5 => [85, 78, 73],
        6 => [75, 67, 60],
        7 => [71, 60, 54],
        8 => [63, 57, 53],
        9 => [64, 59, 53],
        14 => [116, 107, 102],
        15 => [111, 102, 94],
        16 => [103, 94, 95],
        17 => [99, 95, 93],
        32 => [121, 111, 114],
        33 => [121, 114, 106],
        34 => [116, 107, 107],
        35 => [114, 109, 110],
        51 => [140, 133, 127],
        52 => [136, 128, 121],
        53 => [133, 129, 125],
        85 => [147, 138, 138],
        _ => return None,
    };
    Some(pm.map(|value| f64::from(value) / 100.0))
}

/// The window of formal double and triple bonds between elements `a` and
/// `b`, or `None` when either has no multiple-bond radius.
pub(super) fn pair_lengths(a: u8, b: u8) -> Option<PairLengths> {
    let (low, high) = if a <= b { (a, b) } else { (b, a) };
    let window = |double_min, double_max, triple_max| PairLengths {
        double_min,
        double_max,
        triple_max,
    };
    Some(match (low, high) {
        (6, 6) => window(1.26, 1.43, 1.25),
        (6, 7) => window(1.21, 1.37, 1.20),
        (6, 8) => window(1.15, 1.29, 1.15),
        (6, 15) => window(1.55, 1.74, 0.0),
        (6, 16) => window(1.50, 1.74, 0.0),
        (6, 34) => window(1.65, 1.90, 0.0),
        (7, 7) => window(1.08, 1.36, 1.20),
        (7, 8) => window(1.10, 1.36, 1.10),
        (7, 15) => window(1.45, 1.61, 0.0),
        (7, 16) => window(1.40, 1.60, 1.46),
        (8, 8) => window(1.10, 1.32, 0.0),
        (8, 15) => window(1.38, 1.54, 0.0),
        (8, 16) => window(1.35, 1.56, 0.0),
        (8, 17) => window(1.35, 1.56, 0.0),
        (8, 33) => window(1.55, 1.72, 0.0),
        (8, 34) => window(1.50, 1.70, 0.0),
        (8, 35) => window(1.50, 1.72, 0.0),
        (8, 53) => window(1.65, 1.90, 0.0),
        (15, 16) => window(1.80, 1.99, 0.0),
        (16, 16) => window(1.80, 1.97, 0.0),
        _ => {
            let (left, right) = (radii(low)?, radii(high)?);
            let [single, double, triple] = [0, 1, 2].map(|order| left[order] + right[order]);
            window(
                triple - 0.04,
                double + 0.5 * (single - double),
                triple + 0.05,
            )
        }
    })
}

/// The shortest bond an atom of element `saturated` makes to one of element
/// `other` while it has no multiple bond itself, or `None` when its lengths
/// say nothing about that. An atom with a lone pair makes short single bonds
/// to unsaturated neighbours, as an amide nitrogen does, so its floor is
/// lower than a carbon's.
pub(super) fn saturated_floor(saturated: u8, other: u8) -> Option<f64> {
    Some(match (saturated, other) {
        (6, 6) => 1.45,
        (6, 7) => 1.42,
        (6, 8) => 1.38,
        (6, 15) => 1.75,
        (6, 16) => 1.76,
        (6, 34) => 1.90,
        (7, 6) => 1.345,
        // Above the formal double bonds of the azoles, 1.29 to 1.32 Å, and
        // below the single bond of a ring nitrogen with a hydrogen to its
        // unsaturated neighbour, 1.33 to 1.36 Å.
        (7, 7) => 1.33,
        (7, 8) => 1.33,
        (7, 15) => 1.55,
        (7, 16) => 1.52,
        (8, 6) => 1.30,
        (8, 7) => 1.34,
        (8, 8) => 1.38,
        (8, 15) => 1.47,
        (8, 16) => 1.50,
        (16, 6) => 1.73,
        (16, 15) => 1.97,
        (16, 16) => 1.98,
        (6 | 7 | 8 | 16 | 34, _) => {
            let window = pair_lengths(saturated, other)?;
            window.double_max + 0.02
        }
        _ => return None,
    })
}
