//! The configurations atom positions show: the readings that coordinate
//! inference, source interpretation and writers share.
use crate::math::{Point3, Vector3};
use crate::molecule::*;
use crate::stereo::AlleneStereo;
use crate::stereo::AxisOrientation;
use crate::stereo::AxisStereo;
use crate::stereo::DoubleBondOrientation;
use crate::stereo::DoubleBondStereo;
use crate::stereo::StereoCarrier;
use crate::stereo::StereoElementKind;
use crate::stereo::TetrahedralOrientation;
use crate::topology::Topology;

/// Positions of a molecule's atoms, looked up by atom index, some perhaps
/// missing: the coordinates a source states, which
/// [`stereo_from_marks`](crate::stereo::marks::stereo_from_marks) reads
/// wedges against. Only directions matter, so any length unit serves.
///
/// Readers implement it for their staged source coordinates; a structure's
/// geometry is dense [`Positions`](crate::structure::Positions).
pub trait AtomPositionSource {
    /// The position of `atom`, if the source states one.
    fn position_value(&self, atom: AtomIndex) -> Option<Point3>;
}

/// Whether the coordinates give an asserted configuration's own carriers the
/// opposite configuration. Unknown configurations and degenerate geometry are
/// not contradictions.
pub(crate) fn coordinates_contradict(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    kind: &StereoElementKind,
) -> bool {
    match kind {
        StereoElementKind::Tetrahedral(stereo) => stereo
            .orientation
            .zip(tetrahedral_orientation_at(
                mol.graph(),
                coordinates,
                stereo.center,
                &stereo.carriers,
            ))
            .is_some_and(|(asserted, observed)| asserted != observed),
        StereoElementKind::DoubleBond(stereo) => stereo
            .orientation
            .zip(double_bond_orientation_at(mol.graph(), coordinates, stereo))
            .is_some_and(|(asserted, observed)| asserted != observed),
        StereoElementKind::Axis(stereo) => stereo
            .orientation
            .zip(axis_orientation_at(mol, coordinates, stereo))
            .is_some_and(|(asserted, observed)| asserted != observed),
        StereoElementKind::Allene(stereo) => stereo
            .orientation
            .zip(allene_orientation_at(mol.graph(), coordinates, stereo))
            .is_some_and(|(asserted, observed)| asserted != observed),
    }
}

/// The configuration of four tetrahedral carriers in `coordinates`, or
/// `None` when the geometry does not define one. Bond lengths and scale do
/// not matter: the arrangement is read from unit bond directions.
///
/// An explicit protium is read as an implicit hydrogen when three other
/// carriers are atoms: hydrogens added to a flat drawing would otherwise
/// decide a configuration the drawing does not state, and a center reads
/// alike with and without explicit hydrogens. Only a center with fewer other
/// atom carriers, such as a secondary phosphine, reads its protium.
/// Deuterium and tritium are ligands like any other atom.
///
/// Four atom carriers give the configuration of their arrangement: the sign
/// of the volume of the tetrahedron the four bond directions span. The
/// center itself may lie outside that tetrahedron, as a bicyclo[1.1.0]butane
/// bridgehead does. The arrangement must be closer to tetrahedral than to
/// square planar, the geometry index τ4 = (360° − α − β) / 141° from the two
/// largest bond angles being at least 0.5, and must span at least
/// [`MINIMUM_TETRAHEDRAL_VOLUME_FRACTION`] of a regular tetrahedron's
/// volume.
///
/// Three atom carriers and a hydrogen or lone pair, which lies opposite
/// them, give a configuration when the center lies at least
/// [`STEREO_ANGLE_TOLERANCE_DEGREES`] out of the plane of the three: an ideal
/// tetrahedral center lies 19.5° out of that plane, a flat one 0°.
pub(crate) fn tetrahedral_orientation_at(
    mol: &Graph,
    coordinates: &dyn AtomPositionSource,
    center: AtomIndex,
    carriers: &[StereoCarrier],
) -> Option<TetrahedralOrientation> {
    let center_point = coordinates.position_value(center)?;
    if carriers.len() != 4 {
        return None;
    }
    let protium = |atom: AtomIndex| {
        mol.atom(atom).is_some_and(|atom| {
            atom.element.atomic_number() == 1 && atom.isotope.is_none_or(|mass| mass.get() == 1)
        })
    };
    let ligands = carriers
        .iter()
        .filter(|carrier| matches!(carrier, StereoCarrier::Atom(atom) if !protium(*atom)))
        .count();
    let mut points = [center_point; 4];
    let mut directions = Vec::with_capacity(4);
    for (index, carrier) in carriers.iter().enumerate() {
        if let StereoCarrier::Atom(atom) = carrier {
            if ligands >= 3 && protium(*atom) {
                continue;
            }
            points[index] = coordinates.position_value(*atom)?;
            directions.push((points[index] - center_point).normalized()?);
        }
    }
    match directions[..] {
        [first, second, third, fourth] => {
            if square_planar_side(&directions) {
                return None;
            }
            let volume = (first - fourth).cross(second - fourth).dot(third - fourth);
            // A regular tetrahedron of unit bond directions spans 16 / (3√3).
            let regular = 16.0 / (3.0 * 3f64.sqrt());
            if volume.abs() < MINIMUM_TETRAHEDRAL_VOLUME_FRACTION * regular {
                return None;
            }
            Some(if volume > 0.0 {
                TetrahedralOrientation::Clockwise
            } else {
                TetrahedralOrientation::CounterClockwise
            })
        }
        [first, second, third] => {
            if out_of_plane_sine(first, second, third)?
                < STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin()
            {
                return None;
            }
            let [first, second, third, fourth] = points;
            tetrahedral_orientation_from_points([center_point, first, second, third, fourth])
        }
        _ => None,
    }
}

/// The smallest fraction of a regular tetrahedron's volume that four unit
/// bond directions must span to define a configuration. Coplanar directions
/// span none. Real centers span about 0.5 at the bridgeheads of
/// bicyclo[1.1.0]butane, which lie outside their ligands' tetrahedron, 0.6
/// and more in three- and four-membered rings, and 0.8 and more elsewhere,
/// with force-field coordinates under 0.06 Å of noise taking off at most
/// 0.15. A quarter keeps every such center and rejects arrangements whose
/// four ligands crowd into one cone.
pub(crate) const MINIMUM_TETRAHEDRAL_VOLUME_FRACTION: f64 = 0.25;

/// The sine of the angle by which the origin lies out of the plane through
/// the tips of three unit vectors, `None` when the tips are on one line.
fn out_of_plane_sine(a: Vector3, b: Vector3, c: Vector3) -> Option<f64> {
    let normal = (b - a).cross(c - a);
    let area = normal.norm();
    (area > COORDINATE_EPSILON).then(|| a.dot(normal).abs() / area)
}

/// Whether four bond directions are closer to square planar than to
/// tetrahedral: τ4 below 0.5 (Yang, Powell and Houser, Dalton Trans. 2007,
/// 955).
fn square_planar_side(directions: &[Vector3]) -> bool {
    let mut angles: Vec<f64> = directions
        .iter()
        .enumerate()
        .flat_map(|(i, a)| {
            directions[i + 1..]
                .iter()
                .map(move |b| a.dot(*b).clamp(-1.0, 1.0).acos().to_degrees())
        })
        .collect();
    angles.sort_by(|a, b| b.total_cmp(a));
    (360.0 - angles[0] - angles[1]) / 141.0 < 0.5
}

/// The configuration of a double bond's carriers in `coordinates`: the one
/// every pair of substituents across the bond agrees on, each pair read by
/// [`double_bond_orientation_from_points`]. A substituent other than the
/// endpoint's carrier, like an implicit hydrogen, is on its opposite side.
pub(crate) fn double_bond_orientation_at(
    mol: &Graph,
    coordinates: &dyn AtomPositionSource,
    stereo: &DoubleBondStereo,
) -> Option<DoubleBondOrientation> {
    agreed_reading(
        mol,
        coordinates,
        (stereo.left, stereo.left_carrier),
        (stereo.right, stereo.right_carrier),
        |points| {
            double_bond_orientation_from_points(points)
                .map(|orientation| orientation == DoubleBondOrientation::Together)
        },
    )
    .map(|together| {
        if together {
            DoubleBondOrientation::Together
        } else {
            DoubleBondOrientation::Opposite
        }
    })
}

/// The handedness of an allene's carriers in `coordinates`: the one every
/// pair of substituents across the chain agrees on, each pair read from the
/// sign of its dihedral angle about the line through the chain's ends. A
/// substituent other than the end's carrier, like an implicit hydrogen,
/// reverses its reading. `None` when a pair's dihedral angle lies within
/// [`STEREO_ANGLE_TOLERANCE_DEGREES`] of 0° or 180°, as in a flat drawing,
/// or a substituent within that tolerance of the line.
pub(crate) fn allene_orientation_at(
    mol: &Graph,
    coordinates: &dyn AtomPositionSource,
    stereo: &AlleneStereo,
) -> Option<AxisOrientation> {
    agreed_reading(
        mol,
        coordinates,
        (stereo.left, stereo.left_carrier),
        (stereo.right, stereo.right_carrier),
        |points| {
            let sine = dihedral_cosine_and_sine(points)?.1;
            (sine.abs() >= STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin()).then_some(sine > 0.0)
        },
    )
    .map(|clockwise| {
        if clockwise {
            AxisOrientation::Clockwise
        } else {
            AxisOrientation::CounterClockwise
        }
    })
}

/// The reading every pair of substituents of `left` and `right` agrees on.
/// `read` takes `[left, right, left substituent, right substituent]`; a
/// substituent other than its endpoint's carrier reverses its reading.
/// `None` when a pair gives none or two pairs disagree.
fn agreed_reading(
    mol: &Graph,
    coordinates: &dyn AtomPositionSource,
    (left, left_carrier): (AtomIndex, StereoCarrier),
    (right, right_carrier): (AtomIndex, StereoCarrier),
    read: impl Fn([Point3; 4]) -> Option<bool>,
) -> Option<bool> {
    let substituents = |endpoint: AtomIndex, other: AtomIndex, carrier: StereoCarrier| {
        let mut atoms: Vec<AtomIndex> = mol
            .incident_bonds(endpoint)?
            .filter(|(_, bond)| bond.order == BondOrder::Single)
            .map(|(_, bond)| bond.other_atom(endpoint))
            .filter(|&atom| atom != other)
            .collect();
        match carrier {
            StereoCarrier::Atom(atom) if !atoms.contains(&atom) => atoms.push(atom),
            StereoCarrier::ImplicitLonePair => return None,
            _ => {}
        }
        (1..=2).contains(&atoms.len()).then_some(atoms)
    };
    let left_atoms = substituents(left, right, left_carrier)?;
    let right_atoms = substituents(right, left, right_carrier)?;
    let left_point = coordinates.position_value(left)?;
    let right_point = coordinates.position_value(right)?;
    let mut agreed = None;
    for &left_atom in &left_atoms {
        for &right_atom in &right_atoms {
            let observed = read([
                left_point,
                right_point,
                coordinates.position_value(left_atom)?,
                coordinates.position_value(right_atom)?,
            ])? ^ (StereoCarrier::Atom(left_atom) != left_carrier)
                ^ (StereoCarrier::Atom(right_atom) != right_carrier);
            if agreed.is_some_and(|previous| previous != observed) {
                return None;
            }
            agreed = Some(observed);
        }
    }
    agreed
}

/// The configuration of an axis's two atom carriers in `coordinates`. The
/// handedness is unchanged when both endpoint roles swap, so it does not depend
/// on which endpoint the first carrier is attached to.
fn axis_orientation_at(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    stereo: &AxisStereo,
) -> Option<AxisOrientation> {
    let [StereoCarrier::Atom(first), StereoCarrier::Atom(second)] = stereo.carriers[..] else {
        return None;
    };
    let bond = mol.bond(stereo.axis)?;
    let (start, _) = bond.endpoints();
    let first_on_start = mol.bond_between(start, first).is_some();
    let (left_reference, right_reference) = if first_on_start {
        (first, second)
    } else {
        (second, first)
    };
    axis_orientation_in(mol, coordinates, bond, left_reference, right_reference)
}

/// The handedness of an axis with these references that every pair of
/// substituents across it agrees on, as for a double bond.
pub(crate) fn axis_orientation_in(
    mol: &Topology,
    coordinates: &dyn AtomPositionSource,
    axis_bond: &Bond,
    left_reference: AtomIndex,
    right_reference: AtomIndex,
) -> Option<AxisOrientation> {
    let (left, right) = axis_bond.endpoints();
    let substituents = |endpoint: AtomIndex, other: AtomIndex| -> Option<Vec<AtomIndex>> {
        let atoms: Vec<_> = mol
            .neighbors(endpoint)?
            .filter(|&atom| atom != other)
            .collect();
        (1..=2).contains(&atoms.len()).then_some(atoms)
    };
    let left_atoms = substituents(left, right)?;
    let right_atoms = substituents(right, left)?;
    let mut agreed = None;
    for &left_atom in &left_atoms {
        for &right_atom in &right_atoms {
            let observed = axis_orientation_from_3d_coordinates(
                coordinates,
                axis_bond,
                left_atom,
                right_atom,
            )?;
            let observed = if (left_atom != left_reference) != (right_atom != right_reference) {
                observed.inverted()
            } else {
                observed
            };
            if agreed.is_some_and(|previous| previous != observed) {
                return None;
            }
            agreed = Some(observed);
        }
    }
    agreed
}

pub(crate) fn tetrahedral_orientation_from_points(
    points: [Point3; 5],
) -> Option<TetrahedralOrientation> {
    // Test angular degeneracy of unit directions instead of comparing a
    // dimensional volume with a fixed threshold, so the orientation does not
    // depend on coordinate scale.
    let a = (points[1] - points[4]).normalized()?;
    let b = (points[2] - points[4]).normalized()?;
    let c = (points[3] - points[4]).normalized()?;
    let volume = a.cross(b).dot(c);
    if volume.abs() <= COORDINATE_EPSILON {
        return None;
    }
    Some(if volume > 0.0 {
        TetrahedralOrientation::Clockwise
    } else {
        TetrahedralOrientation::CounterClockwise
    })
}

/// Whether two double-bond substituents are on one side (`Together`) or
/// opposite sides, read as `[left, right, left substituent, right
/// substituent]`. `None` when a substituent lies within
/// [`STEREO_ANGLE_TOLERANCE_DEGREES`] of the bond's line, or the dihedral
/// angle between them is within that tolerance of 90°.
pub(crate) fn double_bond_orientation_from_points(
    points: [Point3; 4],
) -> Option<DoubleBondOrientation> {
    let cosine = dihedral_cosine_and_sine(points)?.0;
    if cosine.abs() < STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin() {
        return None;
    }
    Some(if cosine > 0.0 {
        DoubleBondOrientation::Together
    } else {
        DoubleBondOrientation::Opposite
    })
}

/// The cosine and sine of the dihedral angle of `[left, right, left
/// substituent, right substituent]` about the left-to-right line, `None`
/// when a substituent lies within [`STEREO_ANGLE_TOLERANCE_DEGREES`] of that
/// line.
fn dihedral_cosine_and_sine(points: [Point3; 4]) -> Option<(f64, f64)> {
    let axis = (points[1] - points[0]).normalized()?;
    let left = axis.cross((points[2] - points[0]).normalized()?);
    let right = axis.cross((points[3] - points[1]).normalized()?);
    let minimum = STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin();
    let (left_norm, right_norm) = (left.norm(), right.norm());
    if left_norm < minimum || right_norm < minimum {
        return None;
    }
    let scale = left_norm * right_norm;
    Some((left.dot(right) / scale, axis.dot(left.cross(right)) / scale))
}

/// The handedness of the two references about the axis, `None` when a
/// reference lies within [`STEREO_ANGLE_TOLERANCE_DEGREES`] of the axis line
/// or the dihedral angle is within that tolerance of 0° or 180°.
fn axis_orientation_from_3d_coordinates(
    coordinates: &dyn AtomPositionSource,
    axis_bond: &Bond,
    left_reference: AtomIndex,
    right_reference: AtomIndex,
) -> Option<AxisOrientation> {
    let (left, right) = axis_bond.endpoints();
    let sine = dihedral_cosine_and_sine([
        coordinates.position_value(left)?,
        coordinates.position_value(right)?,
        coordinates.position_value(left_reference)?,
        coordinates.position_value(right_reference)?,
    ])?
    .1;
    if sine.abs() < STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin() {
        return None;
    }
    Some(if sine > 0.0 {
        AxisOrientation::Clockwise
    } else {
        AxisOrientation::CounterClockwise
    })
}

pub(crate) fn coordinates_are_planar(points: &[Point3]) -> bool {
    let Some(first) = points.first() else {
        return false;
    };
    points
        .iter()
        .all(|point| (point.z - first.z).abs() <= COORDINATE_EPSILON)
}

const COORDINATE_EPSILON: f64 = 1.0e-8;

/// The smallest angle by which coordinates define a configuration: how far
/// a center with three atom neighbors lies out of their plane, a
/// double bond's dihedral angle from 90°, an axis's from 0° and 180°, and a
/// substituent from the line of its bond or axis. Coordinates closer to
/// these degeneracies, as noise around a flat or twisted geometry is, give
/// no configuration, and an asserted one stands.
pub(crate) const STEREO_ANGLE_TOLERANCE_DEGREES: f64 = 5.0;
