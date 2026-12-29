//! Validated rigid transforms.

use std::fmt;

use super::{Matrix3, Point3, Vector3};

/// A validated rotation and translation: a point is rotated about the
/// origin, then translated.
///
/// [`Self::compose`] joins two transforms into one, and [`Self::inverse`]
/// undoes one:
///
/// ```
/// use kekule::math::{Matrix3, Point3, RigidTransform, Vector3};
///
/// // A quarter turn about z, which takes x to y, and a step along x.
/// let turn = RigidTransform::new(
///     Matrix3::from_columns(
///         Vector3::new(0.0, 1.0, 0.0),
///         Vector3::new(-1.0, 0.0, 0.0),
///         Vector3::new(0.0, 0.0, 1.0),
///     ),
///     Vector3::zero(),
/// )?;
/// let step = RigidTransform::new(
///     Matrix3::identity(),
///     Vector3::new(1.0, 0.0, 0.0),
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

    /// A rotation followed by a translation in nm.
    ///
    /// The rotation must be orthonormal with determinant +1, within an
    /// absolute tolerance of 1e-10 per entry.
    ///
    /// # Errors
    ///
    /// [`RigidTransformError::NonFinite`] when a component is not finite, and
    /// [`RigidTransformError::NonRigidRotation`] when `rotation` is not a
    /// proper rotation.
    pub fn new(rotation: Matrix3, translation: Vector3) -> Result<Self, RigidTransformError> {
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
        Self::new(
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
        Self::new(
            rotation,
            Vector3::zero() - rotation.transform_vector(self.translation),
        )
    }

    /// The proper rotation, applied before the translation.
    pub const fn rotation(self) -> Matrix3 {
        self.rotation
    }

    /// The translation, in nm.
    pub fn translation(self) -> Vector3 {
        self.translation
    }

    /// Rotates `point` about the origin, then translates it.
    ///
    /// `point` is taken to be in nm, the unit of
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

/// A rotation and translation do not form a proper rigid transform.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RigidTransformError {
    /// A rotation or translation component is not finite.
    NonFinite,
    /// The rotation matrix is not orthonormal with determinant +1.
    NonRigidRotation,
}

impl fmt::Display for RigidTransformError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinite => formatter.write_str("The rotation or translation is not finite."),
            Self::NonRigidRotation => {
                formatter.write_str("The rotation matrix is not orthonormal with determinant +1.")
            }
        }
    }
}

impl std::error::Error for RigidTransformError {}
