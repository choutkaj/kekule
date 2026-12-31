//! The local geometry of an atom that says how it is hybridized: the angle
//! at an atom with two neighbours, how far an atom with three stands out of
//! their plane, and the torsions about a bond.

use kekule_core::math::{self, Point3};

/// The angle at `center` between `a` and `b`, in degrees; `None` when a
/// neighbour coincides with the centre.
pub(super) fn angle(center: Point3, a: Point3, b: Point3) -> Option<f64> {
    math::angle(a, center, b).map(|angle| angle.as_radians().to_degrees())
}

/// How far `center` stands out of the plane of its three neighbours: the
/// triple product of the unit vectors to them over its value at a
/// tetrahedral atom, so 0 for a planar atom and 1 for a tetrahedral one.
pub(super) fn pyramidality(center: Point3, neighbours: [Point3; 3]) -> Option<f64> {
    const TETRAHEDRAL: f64 = 0.769_800_358_919_501;
    let [a, b, c] = neighbours;
    let (a, b, c) = (
        (a - center).normalized()?,
        (b - center).normalized()?,
        (c - center).normalized()?,
    );
    Some(a.dot(b.cross(c)).abs() / TETRAHEDRAL)
}

/// The torsion `a`–`b`–`c`–`d` in degrees, in −180 to 180; `None` for a
/// collinear triple.
pub(super) fn torsion(a: Point3, b: Point3, c: Point3, d: Point3) -> Option<f64> {
    math::dihedral(a, b, c, d).map(|angle| angle.as_radians().to_degrees())
}

/// How far a torsion is from planar: from 0° or 180°, in degrees.
pub(super) fn out_of_plane(torsion: f64) -> f64 {
    let folded = torsion.abs();
    folded.min(180.0 - folded)
}

/// What the positions of an atom's neighbours show.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Shape {
    /// The number of bonded atoms, coordination included.
    pub(crate) neighbours: usize,
    /// [`pyramidality`] of an atom with three neighbours.
    pub(crate) pyramidality: Option<f64>,
    /// The angle at an atom with two neighbours, in degrees.
    pub(crate) angle: Option<f64>,
    /// The torsions through the atom and two heavy neighbours that are
    /// eclipsed, at most two; saturated atoms outside small rings have none.
    pub(crate) eclipsed: u8,
    /// Whether an atom with two neighbours lies in a ring of three to five
    /// atoms, whose angles say nothing of its hybridization.
    pub(crate) small_ring: bool,
}
