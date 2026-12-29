//! Cartesian points, vectors and three-by-three matrices.

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

use crate::units::ScaleValue;

/// A Cartesian point.
///
/// The coordinates are bare numbers; a [`Quantity<Point3>`](crate::units::Quantity) carries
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

    /// The point with every coordinate multiplied by `factor`, as when
    /// converting it to another length unit.
    pub fn scaled(self, factor: f64) -> Self {
        Self::new(self.x * factor, self.y * factor, self.z * factor)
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
/// The components are bare numbers; a [`Quantity<Vector3>`](crate::units::Quantity) carries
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

    /// The unit vector along `self`; `None` when its [`norm`](Self::norm) is
    /// zero or not finite.
    ///
    /// Each component is divided by the norm, so a finite subnormal vector
    /// normalizes without overflow.
    pub fn normalized(self) -> Option<Self> {
        let norm = self.norm();
        (norm.is_finite() && norm > 0.0).then(|| self / norm)
    }

    /// The vector with every component multiplied by `factor`, as when
    /// converting it to another length unit.
    pub fn scaled(self, factor: f64) -> Self {
        Self::new(self.x * factor, self.y * factor, self.z * factor)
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
