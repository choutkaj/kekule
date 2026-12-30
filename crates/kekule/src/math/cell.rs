//! Validated periodic cells and their crystallographic parameters.

use super::{Matrix3, Point3, RigidTransform, Vector3};
use crate::diagnostics::GeometryError;
use crate::units::Length;

/// A validated periodic simulation cell, in nm.
///
/// The cell spans its three vectors from its origin, the coordinate origin
/// unless [`Self::with_origin`] places it elsewhere. A rigid transform moves
/// the origin with the atoms, so every atom keeps its fractional coordinates.
/// Periodic work measures from the origin, not from [`Self::center`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeriodicCell {
    vectors: Matrix3,
    periodic_axes: [bool; 3],
    origin: Point3,
}

impl PeriodicCell {
    /// An orthorhombic cell with vectors along x, y and z of `lengths` in nm.
    /// `periodic_axes[i]` marks whether the cell repeats along vector `i`.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`InvalidCellParameters`](Kind::InvalidCellParameters) when a length is
    /// not finite and strictly positive, and of kind
    /// [`NoPeriodicAxes`](Kind::NoPeriodicAxes) when no axis is periodic.
    pub fn orthorhombic(lengths: Vector3, periodic_axes: [bool; 3]) -> Result<Self, GeometryError> {
        if !lengths.is_finite() || lengths.x <= 0.0 || lengths.y <= 0.0 || lengths.z <= 0.0 {
            return Err(GeometryError::invalid_orthorhombic_lengths());
        }
        Self::new(
            [
                Vector3::new(lengths.x, 0.0, 0.0),
                Vector3::new(0.0, lengths.y, 0.0),
                Vector3::new(0.0, 0.0, lengths.z),
            ],
            periodic_axes,
        )
    }

    /// A cell of three basis vectors in nm. `periodic_axes[i]` marks whether
    /// the cell repeats along `vectors[i]`.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind [`NoPeriodicAxes`](Kind::NoPeriodicAxes)
    /// when no axis is periodic, [`NonFinite`](Kind::NonFinite) when a
    /// component is not finite, and [`DegenerateCell`](Kind::DegenerateCell)
    /// when the vectors span zero or non-finite volume.
    pub fn new(vectors: [Vector3; 3], periodic_axes: [bool; 3]) -> Result<Self, GeometryError> {
        if !periodic_axes.into_iter().any(|periodic| periodic) {
            return Err(GeometryError::no_periodic_axes());
        }
        let [a, b, c] = vectors;
        let matrix = Matrix3::from_columns(a, b, c);
        if !matrix.is_finite() {
            return Err(GeometryError::non_finite_cell_vector());
        }
        let volume = matrix.determinant();
        if !volume.is_finite() || volume.abs() <= f64::EPSILON {
            return Err(GeometryError::degenerate_cell());
        }
        Ok(Self {
            vectors: matrix,
            periodic_axes,
            origin: Point3::origin(),
        })
    }

    /// The same cell spanned from `origin`, in nm.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind [`NonFinite`](Kind::NonFinite) when a
    /// component is not finite.
    pub fn with_origin(self, origin: Point3) -> Result<Self, GeometryError> {
        if !origin.is_finite() {
            return Err(GeometryError::non_finite_cell_origin());
        }
        Ok(Self { origin, ..self })
    }

    /// The three cell vectors, in nm.
    pub fn vectors(self) -> [Vector3; 3] {
        self.vectors.columns()
    }

    /// The corner the cell vectors start from, in nm.
    pub fn origin(self) -> Point3 {
        self.origin
    }

    /// Whether the cell starts at the coordinate origin, as every format
    /// without an origin states it.
    pub fn is_at_coordinate_origin(self) -> bool {
        self.origin == Point3::origin()
    }

    /// The origin plus half the sum of the vectors, in nm.
    pub fn center(self) -> Point3 {
        let [a, b, c] = self.vectors.columns();
        self.origin + (a + b + c) * 0.5
    }

    /// The cell moved by `transform`: its vectors turned, its origin turned
    /// and translated.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind [`NonFinite`](Kind::NonFinite) when the
    /// moved cell is not finite, and of kind
    /// [`DegenerateCell`](Kind::DegenerateCell) when rounding leaves it no
    /// volume.
    pub fn transformed(self, transform: RigidTransform) -> Result<Self, GeometryError> {
        let vectors = self
            .vectors()
            .map(|vector| transform.transform_vector(vector));
        let origin = transform.transform_point(self.origin);
        Self::new(vectors, self.periodic_axes)?.with_origin(origin)
    }

    /// Whether the cell repeats along each of its three vectors; at least one
    /// is `true`.
    pub const fn periodic_axes(self) -> [bool; 3] {
        self.periodic_axes
    }

    /// The signed volume `a · (b × c)` in nm³; negative for a left-handed
    /// basis.
    pub fn signed_volume(self) -> f64 {
        self.vectors.determinant()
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
    /// A [`GeometryError`] of kind
    /// [`InvalidCellParameters`](Kind::InvalidCellParameters) when a length is
    /// not positive or an angle not strictly between 0° and 180°, and the
    /// errors of [`Self::new`] for parameters that describe no cell.
    pub fn from_parameters(parameters: CellParameters) -> Result<Self, GeometryError> {
        let [a, b, c] = parameters.lengths;
        let [alpha, beta, gamma] = parameters.angles;
        if ![a, b, c].into_iter().all(|length| length > 0.0)
            || ![alpha, beta, gamma]
                .into_iter()
                .all(|angle| angle > 0.0 && angle < 180.0)
        {
            return Err(GeometryError::invalid_cell_parameters());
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
        let nm = Length::from_angstrom(1.0).as_nm();
        Self::new(
            [
                Vector3::new(a, 0.0, 0.0) * nm,
                Vector3::new(b * cos_gamma, b * sin_gamma, 0.0) * nm,
                Vector3::new(c * cos_beta, c * cy, c * cz) * nm,
            ],
            [true; 3],
        )
    }

    /// The parameters of the cell, lengths in angstroms and angles in
    /// degrees; a right angle is exact.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`PartiallyPeriodic`](Kind::PartiallyPeriodic) for a cell not periodic
    /// along all three vectors, and of kind
    /// [`NonstandardOrientation`](Kind::NonstandardOrientation) for one not in
    /// the orientation of [`Self::from_parameters`], whose lengths and angles
    /// would not place it relative to coordinates.
    pub fn to_parameters(self) -> Result<CellParameters, GeometryError> {
        if self.periodic_axes != [true; 3] {
            return Err(GeometryError::partially_periodic());
        }
        let angstrom = Length::from_nm(1.0).as_angstrom();
        let [a, b, c] = self.vectors().map(|vector| vector * angstrom);
        if a.y != 0.0 || a.z != 0.0 || b.z != 0.0 || a.x <= 0.0 || b.y <= 0.0 || c.z <= 0.0 {
            return Err(GeometryError::nonstandard_orientation());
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
            lengths: [a.norm(), b.norm(), c.norm()],
            angles: [angle(b, c), angle(a, c), angle(a, b)],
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
/// between a and b. The values are in the units those formats use, so a
/// cell read and written back keeps them exactly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellParameters {
    /// The lengths of a, b and c, in ångström.
    pub lengths: [f64; 3],
    /// The angles α, β and γ, in degrees.
    pub angles: [f64; 3],
}

#[cfg(doc)]
use crate::diagnostics::GeometryErrorKind as Kind;
