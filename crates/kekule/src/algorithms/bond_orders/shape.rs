//! The local geometry of an atom that says how it is hybridized: the angle
//! at an atom with two neighbours, how far an atom with three stands out of
//! their plane, and the torsions about a bond.

pub(super) type Point = [f64; 3];

fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: Point) -> Option<Point> {
    let length = dot(a, a).sqrt();
    (length > 1.0e-6).then(|| [a[0] / length, a[1] / length, a[2] / length])
}

pub(super) fn distance(a: Point, b: Point) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

/// The angle at `center` between `a` and `b`, in degrees; `None` when a
/// neighbour coincides with the centre.
pub(super) fn angle(center: Point, a: Point, b: Point) -> Option<f64> {
    let (u, v) = (unit(sub(a, center))?, unit(sub(b, center))?);
    Some(dot(u, v).clamp(-1.0, 1.0).acos().to_degrees())
}

/// How far `center` stands out of the plane of its three neighbours: the
/// triple product of the unit vectors to them over its value at a
/// tetrahedral atom, so 0 for a planar atom and 1 for a tetrahedral one.
pub(super) fn pyramidality(center: Point, neighbours: [Point; 3]) -> Option<f64> {
    const TETRAHEDRAL: f64 = 0.769_800_358_919_501;
    let [a, b, c] = neighbours;
    let (a, b, c) = (
        unit(sub(a, center))?,
        unit(sub(b, center))?,
        unit(sub(c, center))?,
    );
    Some(dot(a, cross(b, c)).abs() / TETRAHEDRAL)
}

/// The torsion `a`–`b`–`c`–`d` in degrees, in −180 to 180; `None` for a
/// collinear triple.
pub(super) fn torsion(a: Point, b: Point, c: Point, d: Point) -> Option<f64> {
    let (b1, b2, b3) = (sub(b, a), sub(c, b), sub(d, c));
    let (n1, n2) = (unit(cross(b1, b2))?, unit(cross(b2, b3))?);
    let axis = unit(b2)?;
    let (x, y) = (dot(n1, n2), dot(cross(n1, n2), axis));
    Some(y.atan2(x).to_degrees())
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
