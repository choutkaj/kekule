//! Validated periodic cells and their crystallographic parameters.

use std::fmt;

use super::{Matrix3, Point3, RigidTransform, Vector3};
use crate::failure::LimitExceeded;
use crate::units::{Quantity, UnitError, ANGSTROM, CANONICAL_LENGTH_UNIT, CUBIC_NANOMETER, DEGREE};

/// A validated periodic simulation cell in Kekule's canonical length unit.
///
/// The cell spans its three vectors from its origin, the coordinate origin
/// unless [`Self::with_origin`] places it elsewhere. A rigid transform moves
/// the origin with the atoms, so every atom keeps its fractional coordinates
/// in the cell. Periodic work measures from the origin: the cell's center is
/// [`Self::center`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeriodicCell {
    vectors: Matrix3,
    periodic_axes: [bool; 3],
    origin: Point3,
}

impl PeriodicCell {
    /// Creates an orthorhombic cell from positive axis lengths, with the cell
    /// vectors along x, y and z.
    ///
    /// `periodic_axes[i]` marks whether the cell repeats along vector `i`.
    ///
    /// # Errors
    ///
    /// [`PeriodicCellError::Unit`] when `lengths` is not a length,
    /// [`PeriodicCellError::InvalidOrthorhombicLengths`] when a length is not
    /// finite and strictly positive, and [`PeriodicCellError::NoPeriodicAxes`]
    /// when no axis is periodic.
    pub fn orthorhombic(
        lengths: Quantity<Vector3>,
        periodic_axes: [bool; 3],
    ) -> Result<Self, PeriodicCellError> {
        let lengths = lengths.into_unit(CANONICAL_LENGTH_UNIT)?.into_value();
        if !lengths.is_finite() || lengths.x <= 0.0 || lengths.y <= 0.0 || lengths.z <= 0.0 {
            return Err(PeriodicCellError::InvalidOrthorhombicLengths);
        }
        Self::new(
            Quantity::new(
                [
                    Vector3::new(lengths.x, 0.0, 0.0),
                    Vector3::new(0.0, lengths.y, 0.0),
                    Vector3::new(0.0, 0.0, lengths.z),
                ],
                CANONICAL_LENGTH_UNIT,
            ),
            periodic_axes,
        )
    }

    /// Creates an orthorhombic or triclinic cell from three basis vectors.
    ///
    /// `periodic_axes[i]` marks whether the cell repeats along `vectors[i]`.
    ///
    /// # Errors
    ///
    /// [`PeriodicCellError::NoPeriodicAxes`] when no axis is periodic,
    /// [`PeriodicCellError::Unit`] when `vectors` is not a length,
    /// [`PeriodicCellError::NonFiniteVector`] when a component is not finite,
    /// and [`PeriodicCellError::DegenerateVectors`] when the vectors span zero
    /// or non-finite volume.
    pub fn new(
        vectors: Quantity<[Vector3; 3]>,
        periodic_axes: [bool; 3],
    ) -> Result<Self, PeriodicCellError> {
        if !periodic_axes.into_iter().any(|periodic| periodic) {
            return Err(PeriodicCellError::NoPeriodicAxes);
        }
        let [a, b, c] = vectors.into_unit(CANONICAL_LENGTH_UNIT)?.into_value();
        let matrix = Matrix3::from_columns(a, b, c);
        if !matrix.is_finite() {
            return Err(PeriodicCellError::NonFiniteVector);
        }
        let volume = matrix.determinant();
        if !volume.is_finite() || volume.abs() <= f64::EPSILON {
            return Err(PeriodicCellError::DegenerateVectors);
        }
        Ok(Self {
            vectors: matrix,
            periodic_axes,
            origin: Point3::origin(),
        })
    }

    /// The same cell spanned from `origin`.
    ///
    /// # Errors
    ///
    /// [`PeriodicCellError::Unit`] when `origin` is not a length, and
    /// [`PeriodicCellError::NonFiniteOrigin`] when a component is not finite.
    pub fn with_origin(self, origin: Quantity<Point3>) -> Result<Self, PeriodicCellError> {
        let origin = origin.into_unit(CANONICAL_LENGTH_UNIT)?.into_value();
        if !origin.is_finite() {
            return Err(PeriodicCellError::NonFiniteOrigin);
        }
        Ok(Self { origin, ..self })
    }

    /// The three cell vectors, in the canonical length unit (nm).
    pub fn vectors(self) -> Quantity<[Vector3; 3]> {
        Quantity::new(self.vectors.columns(), CANONICAL_LENGTH_UNIT)
    }

    /// The corner the cell vectors start from, in the canonical length unit
    /// (nm): the coordinate origin unless [`Self::with_origin`] moved it.
    pub fn origin(self) -> Quantity<Point3> {
        Quantity::new(self.origin, CANONICAL_LENGTH_UNIT)
    }

    /// Whether the cell starts at the coordinate origin, as every format
    /// without an origin states it.
    pub fn is_at_coordinate_origin(self) -> bool {
        self.origin == Point3::origin()
    }

    /// The cell's center, its origin plus half the sum of its vectors, in
    /// the canonical length unit (nm).
    pub fn center(self) -> Quantity<Point3> {
        Quantity::new(self.center_canonical(), CANONICAL_LENGTH_UNIT)
    }

    /// [`Self::center`] in nm.
    pub(crate) fn center_canonical(self) -> Point3 {
        let [a, b, c] = self.vectors.columns();
        self.origin + (a + b + c) * 0.5
    }

    /// The cell moved by `transform`: its vectors turned, its origin turned
    /// and translated.
    ///
    /// # Errors
    ///
    /// [`PeriodicCellError::NonFiniteVector`] or
    /// [`PeriodicCellError::NonFiniteOrigin`] when the moved cell is not
    /// finite, and [`PeriodicCellError::DegenerateVectors`] when rounding
    /// leaves it no volume.
    pub fn transformed(self, transform: RigidTransform) -> Result<Self, PeriodicCellError> {
        let vectors = self
            .vectors()
            .map(|vectors| vectors.map(|vector| transform.transform_vector(vector)));
        let origin = transform.transform_point(self.origin);
        Self::new(vectors, self.periodic_axes)?
            .with_origin(Quantity::new(origin, CANONICAL_LENGTH_UNIT))
    }

    /// Whether the cell repeats along each of its three vectors; at least one
    /// is `true`.
    pub const fn periodic_axes(self) -> [bool; 3] {
        self.periodic_axes
    }

    /// The signed volume `a · (b × c)` in nm³; negative for a left-handed
    /// basis.
    pub fn signed_volume(self) -> Quantity<f64> {
        Quantity::new(self.vectors.determinant(), CUBIC_NANOMETER)
    }

    /// Whether the cell vectors lie exactly along x, y and z, in that order.
    pub fn is_orthorhombic(self) -> bool {
        let [a, b, c] = self.vectors.columns();
        a.y == 0.0 && a.z == 0.0 && b.x == 0.0 && b.z == 0.0 && c.x == 0.0 && c.y == 0.0
    }

    /// The fully periodic cell with these parameters in the standard
    /// crystallographic orientation: a along x, b in the xy plane, and c
    /// completing a right-handed basis. A right angle stays exact, so a
    /// rectangular cell is orthorhombic.
    ///
    /// # Errors
    ///
    /// [`PeriodicCellError::Unit`] when the lengths are not lengths or the
    /// angles not angles, [`PeriodicCellError::InvalidParameters`] when a
    /// length is not positive or an angle not strictly between 0° and 180°,
    /// and the errors of [`Self::new`] for parameters that describe no cell.
    pub fn from_parameters(parameters: CellParameters) -> Result<Self, PeriodicCellError> {
        let [a, b, c] = parameters.lengths.value_in(ANGSTROM)?;
        let [alpha, beta, gamma] = parameters.angles.value_in(DEGREE)?;
        if ![a, b, c].into_iter().all(|length| length > 0.0)
            || ![alpha, beta, gamma]
                .into_iter()
                .all(|angle| angle > 0.0 && angle < 180.0)
        {
            return Err(PeriodicCellError::InvalidParameters);
        }
        let (cos_alpha, cos_beta, cos_gamma) =
            (cos_degrees(alpha), cos_degrees(beta), cos_degrees(gamma));
        let sin_gamma = if gamma == 90.0 {
            1.0
        } else {
            gamma.to_radians().sin()
        };
        let cy = (cos_alpha - cos_beta * cos_gamma) / sin_gamma;
        let cz = (1.0 - cos_beta * cos_beta - cy * cy).sqrt();
        Self::new(
            Quantity::new(
                [
                    Vector3::new(a, 0.0, 0.0),
                    Vector3::new(b * cos_gamma, b * sin_gamma, 0.0),
                    Vector3::new(c * cos_beta, c * cy, c * cz),
                ],
                ANGSTROM,
            ),
            [true; 3],
        )
    }

    /// The parameters of the cell, lengths in angstroms and angles in
    /// degrees; a right angle is exact.
    ///
    /// # Errors
    ///
    /// [`PeriodicCellError::PartiallyPeriodic`] for a cell not periodic along
    /// all three vectors, and [`PeriodicCellError::NonstandardOrientation`]
    /// for one not in the orientation of [`Self::from_parameters`], whose
    /// lengths and angles would not place it relative to coordinates.
    pub fn to_parameters(self) -> Result<CellParameters, PeriodicCellError> {
        if self.periodic_axes != [true; 3] {
            return Err(PeriodicCellError::PartiallyPeriodic);
        }
        let [a, b, c] = self
            .vectors()
            .into_unit(ANGSTROM)
            .expect("cell vectors are lengths")
            .into_value();
        if a.y != 0.0 || a.z != 0.0 || b.z != 0.0 || a.x <= 0.0 || b.y <= 0.0 || c.z <= 0.0 {
            return Err(PeriodicCellError::NonstandardOrientation);
        }
        let angle = |u: Vector3, v: Vector3| {
            let dot = u.dot(v);
            if dot == 0.0 {
                90.0
            } else {
                (dot / (u.norm() * v.norm()))
                    .clamp(-1.0, 1.0)
                    .acos()
                    .to_degrees()
            }
        };
        Ok(CellParameters {
            lengths: Quantity::new([a.norm(), b.norm(), c.norm()], ANGSTROM),
            angles: Quantity::new([angle(b, c), angle(a, c), angle(a, b)], DEGREE),
        })
    }
}

/// The cosine of `angle` in degrees, exact for a right angle.
fn cos_degrees(angle: f64) -> f64 {
    if angle == 90.0 {
        0.0
    } else {
        angle.to_radians().cos()
    }
}

/// A cell as crystallographic formats state it: the lengths of its vectors
/// a, b and c, and the angles α between b and c, β between a and c, and γ
/// between a and b.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellParameters {
    /// The lengths of a, b and c.
    pub lengths: Quantity<[f64; 3]>,
    /// The angles α, β and γ.
    pub angles: Quantity<[f64; 3]>,
}

/// Cell vectors or axis flags do not describe a valid periodic cell, or a
/// calculation on the cell's [`Lattice`](super::Lattice) failed.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PeriodicCellError {
    /// Cell vectors or a Cartesian input of a lattice calculation could not be
    /// converted to the canonical length unit; see the source.
    Unit(UnitError),
    /// No axis is marked periodic.
    NoPeriodicAxes,
    /// A cell vector component is not finite.
    NonFiniteVector,
    /// The cell vectors span zero or non-finite volume.
    DegenerateVectors,
    /// An orthorhombic length is not finite and strictly positive.
    InvalidOrthorhombicLengths,
    /// A [`CellParameters`] length is not positive, or an angle is not
    /// strictly between 0° and 180°.
    InvalidParameters,
    /// A lattice calculation exceeds numerical precision or range, such as
    /// the reciprocal basis of a nearly degenerate cell.
    NumericalFailure,
    /// More than [`MAX_LATTICE_IMAGES`](super::MAX_LATTICE_IMAGES) lattice images would need examination.
    LimitExceeded(LimitExceeded),
    /// The cell is not periodic along all three vectors, so it has no
    /// [`CellParameters`].
    PartiallyPeriodic,
    /// The cell is not in the orientation of [`PeriodicCell::from_parameters`],
    /// so its [`CellParameters`] would not place it relative to coordinates.
    NonstandardOrientation,
    /// A component of the cell's origin is not finite.
    NonFiniteOrigin,
}

impl fmt::Display for PeriodicCellError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unit(_) => formatter.write_str("A cell vector or position is not a length."),
            Self::NoPeriodicAxes => formatter.write_str("The cell has no periodic axis."),
            Self::NonFiniteVector => formatter.write_str("A cell vector is not finite."),
            Self::DegenerateVectors => {
                formatter.write_str("The cell vectors span no finite, nonzero volume.")
            }
            Self::InvalidOrthorhombicLengths => {
                formatter.write_str("An orthorhombic cell length is not finite and positive.")
            }
            Self::InvalidParameters => formatter.write_str(
                "A cell length is not positive, or a cell angle is not between 0 and 180 degrees.",
            ),
            Self::NumericalFailure => formatter
                .write_str("The periodic calculation exceeds the numerical precision or range."),
            Self::LimitExceeded(limit) => write!(
                formatter,
                "The nearest-image search exceeded its {}.",
                limit.describe()
            ),
            Self::PartiallyPeriodic => {
                formatter.write_str("The cell is not periodic along all three axes.")
            }
            Self::NonstandardOrientation => {
                formatter.write_str("Cell vector a is not along x, or b is not in the xy plane.")
            }
            Self::NonFiniteOrigin => formatter.write_str("The cell origin is not finite."),
        }
    }
}

impl std::error::Error for PeriodicCellError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unit(error) => Some(error),
            _ => None,
        }
    }
}

impl From<UnitError> for PeriodicCellError {
    fn from(error: UnitError) -> Self {
        Self::Unit(error)
    }
}
