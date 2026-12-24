//! Dependency-light three-dimensional vector and lattice mathematics, shared
//! by structure, analysis, trajectory, and modelling code.
//!
//! [`Point3`], [`Vector3`] and [`Matrix3`] are bare Cartesian values; wrap them
//! in a [`Quantity`] to give them a unit. [`RigidTransform`] is a validated
//! proper rotation plus translation, [`PeriodicCell`] a validated simulation
//! cell, and [`Lattice`] its prepared basis for fractional coordinates and
//! exact nearest-image searches. Cell and lattice outputs use
//! the canonical length unit (nm).
//!
//! # Example
//!
//! ```
//! use kekule::math::{PeriodicCell, Lattice, Point3, Vector3};
//! use kekule::units::{Quantity, NANOMETER};
//!
//! let a = Point3::new(0.5, 0.0, 0.0);
//! let b = Point3::new(1.75, 0.0, 0.0);
//! assert_eq!(b - a, Vector3::new(1.25, 0.0, 0.0));
//!
//! let cell = PeriodicCell::orthorhombic(
//!     Quantity::new(Vector3::new(2.0, 2.0, 2.0), NANOMETER),
//!     [true; 3],
//! )?;
//! let lattice = Lattice::new(cell)?;
//! let (image, shift) = lattice.nearest_image(Quantity::new(b - a, NANOMETER))?;
//! assert_eq!(shift, [1, 0, 0]);
//! assert_eq!(image, Quantity::new(Vector3::new(-0.75, 0.0, 0.0), NANOMETER));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod disjoint_sets;
mod grid;
mod periodic;
pub(crate) use disjoint_sets::DisjointSets;
pub(crate) use grid::{bounding_box, Cell, CellHasher, PointGrid};
pub use periodic::{Lattice, MAX_LATTICE_IMAGES};

use std::fmt;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

use crate::failure::LimitExceeded;
use crate::units::{
    Quantity, ScaleValue, UnitError, ANGSTROM, CANONICAL_LENGTH_UNIT, CUBIC_NANOMETER, DEGREE,
};

/// A Cartesian point.
///
/// The coordinates are bare numbers; a [`Quantity<Point3>`](Quantity) carries
/// their length unit.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Point3 {
    /// The x coordinate.
    pub x: f64,
    /// The y coordinate.
    pub y: f64,
    /// The z coordinate.
    pub z: f64,
}

impl Point3 {
    /// The point with coordinates `(x, y, z)`.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// The point `(0, 0, 0)`.
    pub const fn origin() -> Self {
        Self::new(0.0, 0.0, 0.0)
    }

    /// Whether every coordinate is finite (neither NaN nor infinite).
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
}

impl crate::units::sealed::Sealed for Point3 {}

impl ScaleValue for Point3 {
    fn scaled(self, factor: f64) -> Self {
        Self::new(self.x * factor, self.y * factor, self.z * factor)
    }
}

/// A Cartesian vector, such as the displacement between two [`Point3`]s.
///
/// The components are bare numbers; a [`Quantity<Vector3>`](Quantity) carries
/// their unit.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Vector3 {
    /// The x component.
    pub x: f64,
    /// The y component.
    pub y: f64,
    /// The z component.
    pub z: f64,
}

impl Vector3 {
    /// The vector with components `(x, y, z)`.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// The zero vector.
    pub const fn zero() -> Self {
        Self::new(0.0, 0.0, 0.0)
    }

    /// Whether every component is finite (neither NaN nor infinite).
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// The dot product `self · other`.
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// The right-handed cross product `self × other`.
    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    /// The squared Euclidean magnitude, `self · self`.
    pub fn norm_squared(self) -> f64 {
        self.dot(self)
    }

    /// Euclidean magnitude without intermediate squaring overflow or underflow.
    pub fn norm(self) -> f64 {
        self.x.hypot(self.y).hypot(self.z)
    }
}

impl crate::units::sealed::Sealed for Vector3 {}

impl ScaleValue for Vector3 {
    fn scaled(self, factor: f64) -> Self {
        Self::new(self.x * factor, self.y * factor, self.z * factor)
    }
}

impl Add<Vector3> for Point3 {
    type Output = Self;

    fn add(self, vector: Vector3) -> Self::Output {
        Self::new(self.x + vector.x, self.y + vector.y, self.z + vector.z)
    }
}

impl Sub<Vector3> for Point3 {
    type Output = Self;

    fn sub(self, vector: Vector3) -> Self::Output {
        Self::new(self.x - vector.x, self.y - vector.y, self.z - vector.z)
    }
}

impl Sub for Point3 {
    type Output = Vector3;

    fn sub(self, other: Self) -> Self::Output {
        Vector3::new(self.x - other.x, self.y - other.y, self.z - other.z)
    }
}

impl Add for Vector3 {
    type Output = Self;

    fn add(self, other: Self) -> Self::Output {
        Self::new(self.x + other.x, self.y + other.y, self.z + other.z)
    }
}

impl AddAssign for Vector3 {
    fn add_assign(&mut self, other: Self) {
        *self = *self + other;
    }
}

impl Sub for Vector3 {
    type Output = Self;

    fn sub(self, other: Self) -> Self::Output {
        Self::new(self.x - other.x, self.y - other.y, self.z - other.z)
    }
}

impl SubAssign for Vector3 {
    fn sub_assign(&mut self, other: Self) {
        *self = *self - other;
    }
}

impl Neg for Vector3 {
    type Output = Self;

    fn neg(self) -> Self::Output {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl Mul<f64> for Vector3 {
    type Output = Self;

    fn mul(self, scale: f64) -> Self::Output {
        Self::new(self.x * scale, self.y * scale, self.z * scale)
    }
}

impl Mul<Vector3> for f64 {
    type Output = Vector3;

    fn mul(self, vector: Vector3) -> Self::Output {
        vector * self
    }
}

impl Div<f64> for Vector3 {
    type Output = Self;

    fn div(self, scale: f64) -> Self::Output {
        Self::new(self.x / scale, self.y / scale, self.z / scale)
    }
}

/// A three-by-three matrix stored by columns.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Matrix3 {
    columns: [Vector3; 3],
}

impl Matrix3 {
    /// The matrix whose columns are `a`, `b` and `c`, in order.
    pub const fn from_columns(a: Vector3, b: Vector3, c: Vector3) -> Self {
        Self { columns: [a, b, c] }
    }

    /// The identity matrix.
    pub const fn identity() -> Self {
        Self::from_columns(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        )
    }

    /// The three columns, in order.
    pub const fn columns(self) -> [Vector3; 3] {
        self.columns
    }

    /// Whether every entry is finite (neither NaN nor infinite).
    pub fn is_finite(self) -> bool {
        self.columns.into_iter().all(Vector3::is_finite)
    }

    /// The determinant, computed as the triple product `a · (b × c)` of the
    /// columns.
    pub fn determinant(self) -> f64 {
        self.columns[0].dot(self.columns[1].cross(self.columns[2]))
    }

    /// The transposed matrix.
    pub fn transpose(self) -> Self {
        let [a, b, c] = self.columns;
        Self::from_columns(
            Vector3::new(a.x, b.x, c.x),
            Vector3::new(a.y, b.y, c.y),
            Vector3::new(a.z, b.z, c.z),
        )
    }

    /// The matrix-vector product `self * vector`.
    pub fn transform_vector(self, vector: Vector3) -> Vector3 {
        self.columns[0] * vector.x + self.columns[1] * vector.y + self.columns[2] * vector.z
    }

    /// The matrix product `self * other`, which applies `other` first.
    pub fn multiply(self, other: Self) -> Self {
        let [a, b, c] = other.columns;
        Self::from_columns(
            self.transform_vector(a),
            self.transform_vector(b),
            self.transform_vector(c),
        )
    }

    /// The rotation nearest this matrix, which is a proper rotation to within
    /// 1e-3 per entry: its orthogonal polar factor, by Newton-Schulz steps
    /// X <- X(3I - XᵀX)/2. Four steps take such a matrix to machine
    /// precision, and an exactly orthonormal one stays exactly as it is.
    pub(crate) fn nearest_rotation(mut self) -> Self {
        let identity = Self::identity().columns;
        for _ in 0..4 {
            let gram = self.transpose().multiply(self).columns;
            let [a, b, c] = [0, 1, 2].map(|i| (identity[i] * 3.0 - gram[i]) / 2.0);
            self = self.multiply(Self::from_columns(a, b, c));
        }
        self
    }
}

impl Default for Matrix3 {
    fn default() -> Self {
        Self::identity()
    }
}

impl crate::units::sealed::Sealed for Matrix3 {}

impl ScaleValue for Matrix3 {
    fn scaled(self, factor: f64) -> Self {
        let [a, b, c] = self.columns;
        Self::from_columns(a.scaled(factor), b.scaled(factor), c.scaled(factor))
    }
}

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

/// A validated rotation and translation: a point is rotated about the
/// origin, then translated.
///
/// [`Self::compose`] joins two transforms into one, and [`Self::inverse`]
/// undoes one:
///
/// ```
/// use kekule::math::{Matrix3, Point3, RigidTransform, Vector3};
/// use kekule::units::{Quantity, NANOMETER};
///
/// // A quarter turn about z, which takes x to y, and a step along x.
/// let turn = RigidTransform::new(
///     Matrix3::from_columns(
///         Vector3::new(0.0, 1.0, 0.0),
///         Vector3::new(-1.0, 0.0, 0.0),
///         Vector3::new(0.0, 0.0, 1.0),
///     ),
///     Quantity::new(Vector3::zero(), NANOMETER),
/// )?;
/// let step = RigidTransform::new(
///     Matrix3::identity(),
///     Quantity::new(Vector3::new(1.0, 0.0, 0.0), NANOMETER),
/// )?;
///
/// // The argument applies first: turn, then step.
/// let both = step.compose(turn)?;
/// let point = Point3::new(1.0, 0.0, 0.0);
/// assert_eq!(both.transform_point(point), Point3::new(1.0, 1.0, 0.0));
/// assert_eq!(both.transform_point(point), step.transform_point(turn.transform_point(point)));
/// assert_eq!(both.inverse()?.transform_point(Point3::new(1.0, 1.0, 0.0)), point);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RigidTransform {
    rotation: Matrix3,
    translation: Vector3,
}

impl RigidTransform {
    /// The transform that leaves every point unchanged.
    pub const fn identity() -> Self {
        Self {
            rotation: Matrix3::identity(),
            translation: Vector3::zero(),
        }
    }

    /// A rotation followed by a translation of any length unit.
    ///
    /// The rotation must be orthonormal with determinant +1, within an
    /// absolute tolerance of 1e-10 per entry.
    ///
    /// # Errors
    ///
    /// [`RigidTransformError::Unit`] when `translation` is not a length,
    /// [`RigidTransformError::NonFinite`] when a component is not finite, and
    /// [`RigidTransformError::NonRigidRotation`] when `rotation` is not a
    /// proper rotation.
    pub fn new(
        rotation: Matrix3,
        translation: Quantity<Vector3>,
    ) -> Result<Self, RigidTransformError> {
        let translation = translation
            .value_in(CANONICAL_LENGTH_UNIT)
            .map_err(RigidTransformError::Unit)?;
        Self::from_canonical(rotation, translation)
    }

    /// [`Self::new`] for a translation already in the canonical length unit.
    pub(crate) fn from_canonical(
        rotation: Matrix3,
        translation: Vector3,
    ) -> Result<Self, RigidTransformError> {
        if !rotation.is_finite() || !translation.is_finite() {
            return Err(RigidTransformError::NonFinite);
        }
        let gram = rotation.transpose().multiply(rotation);
        let [a, b, c] = gram.columns();
        let tolerance = 1.0e-10;
        let orthonormal = (a.x - 1.0).abs() <= tolerance
            && a.y.abs() <= tolerance
            && a.z.abs() <= tolerance
            && b.x.abs() <= tolerance
            && (b.y - 1.0).abs() <= tolerance
            && b.z.abs() <= tolerance
            && c.x.abs() <= tolerance
            && c.y.abs() <= tolerance
            && (c.z - 1.0).abs() <= tolerance
            && (rotation.determinant() - 1.0).abs() <= tolerance;
        if !orthonormal {
            return Err(RigidTransformError::NonRigidRotation);
        }
        Ok(Self {
            rotation,
            translation,
        })
    }

    /// The transform that applies `first`, then `self`, as
    /// [`Matrix3::multiply`] orders its product:
    /// `a.compose(b)` takes a point to `a.transform_point(b.transform_point(point))`,
    /// to rounding.
    ///
    /// The rotation is made orthonormal to machine precision, so chains of
    /// any length stay rigid.
    ///
    /// # Errors
    ///
    /// [`RigidTransformError::NonFinite`] when the translation overflows.
    pub fn compose(self, first: Self) -> Result<Self, RigidTransformError> {
        Self::from_canonical(
            self.rotation.multiply(first.rotation).nearest_rotation(),
            self.rotation.transform_vector(first.translation) + self.translation,
        )
    }

    /// The transform that undoes this one: composed with it in either order,
    /// it leaves every point unchanged, to rounding.
    ///
    /// # Errors
    ///
    /// [`RigidTransformError::NonFinite`] when the translation overflows.
    pub fn inverse(self) -> Result<Self, RigidTransformError> {
        let rotation = self.rotation.nearest_rotation().transpose();
        Self::from_canonical(
            rotation,
            Vector3::zero() - rotation.transform_vector(self.translation),
        )
    }

    /// The proper rotation, applied before the translation.
    pub const fn rotation(self) -> Matrix3 {
        self.rotation
    }

    /// The translation, in the canonical length unit (nm).
    pub fn translation(self) -> Quantity<Vector3> {
        Quantity::new(self.translation, CANONICAL_LENGTH_UNIT)
    }

    /// Rotates `point` about the origin, then translates it.
    ///
    /// `point` is taken to be in the canonical length unit (nm), the unit of
    /// [`Self::translation`].
    pub fn transform_point(self, point: Point3) -> Point3 {
        let rotated = self
            .rotation
            .transform_vector(Vector3::new(point.x, point.y, point.z));
        Point3::new(
            rotated.x + self.translation.x,
            rotated.y + self.translation.y,
            rotated.z + self.translation.z,
        )
    }

    /// Rotates `vector`; a displacement is unaffected by the translation.
    pub fn transform_vector(self, vector: Vector3) -> Vector3 {
        self.rotation.transform_vector(vector)
    }
}

impl Default for RigidTransform {
    fn default() -> Self {
        Self::identity()
    }
}

/// Cell vectors or axis flags do not describe a valid periodic cell, or a
/// calculation on the cell's [`Lattice`] failed.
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
    /// More than [`MAX_LATTICE_IMAGES`] lattice images would need examination.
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

/// A rotation and translation do not form a proper rigid transform.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RigidTransformError {
    /// The translation is not a length; see the source.
    Unit(UnitError),
    /// A rotation or translation component is not finite.
    NonFinite,
    /// The rotation matrix is not orthonormal with determinant +1.
    NonRigidRotation,
}

impl fmt::Display for RigidTransformError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unit(_) => formatter.write_str("The translation is not a length."),
            Self::NonFinite => formatter.write_str("The rotation or translation is not finite."),
            Self::NonRigidRotation => {
                formatter.write_str("The rotation matrix is not orthonormal with determinant +1.")
            }
        }
    }
}

impl std::error::Error for RigidTransformError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unit(error) => Some(error),
            Self::NonFinite | Self::NonRigidRotation => None,
        }
    }
}

#[cfg(test)]
mod tests;
