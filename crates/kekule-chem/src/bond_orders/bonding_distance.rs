//! Covalent bonding distance: whether two atoms lie close enough to bond,
//! by their covalent radii, as readers infer bonds from coordinates.

use kekule_core::math::Point3;
use kekule_core::molecule::Element;

/// The distance, in ångström, that distance inference adds to the sum of two
/// covalent radii.
#[doc(hidden)]
pub const COVALENT_BOND_TOLERANCE_ANGSTROM: f64 = 0.45;
/// The distance, in ångström, at or below which two atoms are too close to
/// bond.
#[doc(hidden)]
pub const MIN_COVALENT_BOND_DISTANCE_ANGSTROM: f64 = 0.4;
/// The covalent radius, in ångström, assumed for an element without a
/// tabulated one.
#[doc(hidden)]
pub const FALLBACK_COVALENT_RADIUS_ANGSTROM: f64 = 0.77;

/// The covalent radius distance inference uses for `element`, in ångström,
/// and whether it is the fallback for an element without a tabulated one.
#[doc(hidden)]
pub fn covalent_bonding_radius(element: Element) -> (f64, bool) {
    match element.covalent_radius_angstrom() {
        Some(radius) => (radius, false),
        None => (FALLBACK_COVALENT_RADIUS_ANGSTROM, true),
    }
}

/// Whether two atoms lie within covalent bonding distance: the sum of their
/// covalent radii plus a tolerance, and not implausibly close.
#[doc(hidden)]
pub fn within_bonding_distance(left: (Element, Point3), right: (Element, Point3)) -> bool {
    let (distance_squared, cutoff) = bonding_distance(left, right);
    distance_squared > MIN_COVALENT_BOND_DISTANCE_ANGSTROM.powi(2)
        && distance_squared <= cutoff * cutoff
}

/// Whether two atoms lie farther apart than covalent bonding distance.
#[doc(hidden)]
pub fn beyond_bonding_distance(left: (Element, Point3), right: (Element, Point3)) -> bool {
    let (distance_squared, cutoff) = bonding_distance(left, right);
    distance_squared > cutoff * cutoff
}

/// The squared distance between two atoms, and their covalent bonding
/// distance: the sum of their covalent radii plus a tolerance.
fn bonding_distance(
    (left, left_point): (Element, Point3),
    (right, right_point): (Element, Point3),
) -> (f64, f64) {
    let cutoff = covalent_bonding_radius(left).0
        + covalent_bonding_radius(right).0
        + COVALENT_BOND_TOLERANCE_ANGSTROM;
    let distance_squared = (left_point.x - right_point.x).powi(2)
        + (left_point.y - right_point.y).powi(2)
        + (left_point.z - right_point.z).powi(2);
    (distance_squared, cutoff)
}
