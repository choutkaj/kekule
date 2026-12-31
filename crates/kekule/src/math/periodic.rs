//! Exact lattice geometry. Cartesian inputs and outputs are in nm.
use super::{PeriodicCell, Point3, Vector3};
use crate::diagnostics::{GeometryError, LimitExceeded, Resource};

/// Maximum lattice images an exact nearest-image search examines.
pub const MAX_LATTICE_IMAGES: usize = 1_000_000;

/// The nearest-image search would examine `images` lattice images, more than
/// [`MAX_LATTICE_IMAGES`]; `None` means more than `u64` counts.
fn image_limit(images: Option<u64>) -> GeometryError {
    let observed = images
        .and_then(|images| usize::try_from(images).ok())
        .unwrap_or(usize::MAX);
    GeometryError::image_search_limit(LimitExceeded::new(
        Resource::LatticeImages,
        MAX_LATTICE_IMAGES,
        observed.max(MAX_LATTICE_IMAGES + 1),
    ))
}

/// A cell's prepared reciprocal basis, with an exact, bounded nearest-image
/// search.
///
/// Cartesian values are in nm; fractional coordinates and image indices are
/// dimensionless. [`Self::fractional_point`] measures from the cell's origin;
/// displacements need none. Rotated, skewed, left-handed and partially
/// periodic cells are supported, and ties are deterministic. A search past
/// [`MAX_LATTICE_IMAGES`] candidates fails rather than approximating.
#[derive(Debug, Clone)]
pub struct Lattice {
    basis: [Vector3; 3],
    reciprocal: [Vector3; 3],
    periodic: [bool; 3],
    origin: Point3,
}

impl Lattice {
    /// Prepares the reciprocal basis of `cell`.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`NumericalFailure`](Kind::NumericalFailure) when the reciprocal basis
    /// is not finite, such as for a nearly degenerate cell.
    pub fn new(cell: PeriodicCell) -> Result<Self, GeometryError> {
        let [a, b, c] = cell.vectors();
        let inverse_volume = 1.0 / a.dot(b.cross(c));
        let reciprocal = [
            b.cross(c) * inverse_volume,
            c.cross(a) * inverse_volume,
            a.cross(b) * inverse_volume,
        ];
        if !reciprocal.iter().all(|v| v.is_finite()) {
            return Err(GeometryError::cell_numerical_failure());
        }
        Ok(Self {
            basis: [a, b, c],
            reciprocal,
            periodic: cell.periodic_axes(),
            origin: cell.origin(),
        })
    }

    /// Fractional coordinates of a Cartesian vector in nm.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`NumericalFailure`](Kind::NumericalFailure) when a coordinate is not
    /// finite.
    pub fn fractional(&self, vector: Vector3) -> Result<[f64; 3], GeometryError> {
        let fractional = self.reciprocal.map(|dual| dual.dot(vector));
        if !fractional.iter().all(|v| v.is_finite()) {
            return Err(GeometryError::cell_numerical_failure());
        }
        Ok(fractional)
    }

    /// Fractional coordinates of a point in nm, from the cell's origin.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`NumericalFailure`](Kind::NumericalFailure) when a coordinate is not
    /// finite.
    pub fn fractional_point(&self, point: Point3) -> Result<[f64; 3], GeometryError> {
        self.fractional(point - self.origin)
    }

    /// The Cartesian vector, in nm, of fractional coordinates.
    pub fn cartesian(&self, fractional: [f64; 3]) -> Vector3 {
        self.basis[0] * fractional[0]
            + self.basis[1] * fractional[1]
            + self.basis[2] * fractional[2]
    }

    /// The shortest lattice image, in nm, of a displacement in nm,
    /// translating only along periodic axes.
    ///
    /// # Errors
    ///
    /// As [`Self::nearest_image`].
    pub fn minimum_image(&self, delta: Vector3) -> Result<Vector3, GeometryError> {
        self.nearest_image(delta).map(|(vector, _)| vector)
    }

    /// The shortest lattice image, in nm, of a displacement in nm, and the
    /// lattice translation, in cell vectors, subtracted to reach it. Only
    /// periodic axes are translated; a non-periodic axis has index zero.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`NumericalFailure`](Kind::NumericalFailure) when the search exceeds
    /// numerical precision or range, and of kind [`Limit`](Kind::Limit) when
    /// more than [`MAX_LATTICE_IMAGES`] candidate images would need
    /// examination.
    pub fn nearest_image(&self, delta: Vector3) -> Result<(Vector3, [i64; 3]), GeometryError> {
        let fractional = self.fractional(delta)?;
        let mut images = [0.0; 3];
        for axis in 0..3 {
            if self.periodic[axis] {
                images[axis] = checked_image(fractional[axis])?;
            }
        }
        let mut best = delta - self.cartesian(images);
        let mut best_images = images.map(|n| n as i64);
        let mut best_squared = best.norm_squared();
        if !best_squared.is_finite() {
            return Err(GeometryError::cell_numerical_failure());
        }
        // In an exactly orthogonal basis the three image choices are
        // independent, so rounding each one already gives the nearest image,
        // and elongated cells need no large search radius.
        if self.basis[0].dot(self.basis[1]) == 0.0
            && self.basis[0].dot(self.basis[2]) == 0.0
            && self.basis[1].dot(self.basis[2]) == 0.0
        {
            return Ok((best, best_images));
        }
        // With r bounding the best Cartesian residual, reciprocal-vector norms
        // bound every fractional residual, so this box holds the closest image.
        let radius = best_squared.sqrt();
        let mut bounds = [(0_i64, 0_i64); 3];
        let mut candidates = 1_u64;
        for axis in 0..3 {
            if self.periodic[axis] {
                let span = radius * self.reciprocal[axis].norm();
                let padding = 64.0 * f64::EPSILON * (1.0 + fractional[axis].abs() + span);
                let low = (fractional[axis] - span - padding).ceil();
                let high = (fractional[axis] + span + padding).floor();
                if !low.is_finite()
                    || !high.is_finite()
                    || low.abs().max(high.abs()) >= 2.0_f64.powi(52)
                {
                    return Err(GeometryError::cell_numerical_failure());
                }
                let (low, high) = (low as i64, high as i64);
                let count = (high - low + 1).max(0) as u64;
                let next = candidates.checked_mul(count);
                candidates = next
                    .filter(|n| *n <= MAX_LATTICE_IMAGES as u64)
                    .ok_or_else(|| image_limit(next))?;
                bounds[axis] = (low, high);
            }
        }
        for a in bounds[0].0..=bounds[0].1 {
            for b in bounds[1].0..=bounds[1].1 {
                for c in bounds[2].0..=bounds[2].1 {
                    let residual = delta - self.cartesian([a as f64, b as f64, c as f64]);
                    let squared = residual.norm_squared();
                    if squared < best_squared {
                        best = residual;
                        best_squared = squared;
                        best_images = [a, b, c];
                    }
                }
            }
        }
        Ok((best, best_images))
    }
}

fn checked_image(value: f64) -> Result<f64, GeometryError> {
    if !value.is_finite() || value.abs() >= 2.0_f64.powi(52) {
        return Err(GeometryError::cell_numerical_failure());
    }
    Ok(value.round())
}

impl Lattice {
    /// Which cell vectors are periodic, as the cell's
    /// [`PeriodicCell::periodic_axes`] says.
    pub fn periodic_axes(&self) -> [bool; 3] {
        self.periodic
    }

    /// Reciprocal basis lengths, for conservative fractional neighbor bounds.
    pub(crate) fn reciprocal_norms(&self) -> [f64; 3] {
        self.reciprocal.map(|v| v.norm())
    }
}
impl Lattice {
    /// Shortest nonzero lattice translation along periodic axes, in nm.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`NumericalFailure`](Kind::NumericalFailure) when the search exceeds
    /// numerical precision or range, and of kind [`Limit`](Kind::Limit) when
    /// more than [`MAX_LATTICE_IMAGES`] integer candidates would need
    /// examination.
    pub fn shortest_translation(&self) -> Result<Vector3, GeometryError> {
        let mut best = self
            .basis
            .iter()
            .zip(self.periodic)
            .filter(|(_, p)| *p)
            .map(|(v, _)| *v)
            .min_by(|a, b| a.norm().total_cmp(&b.norm()))
            .expect("at least one periodic axis");
        if self.basis[0].dot(self.basis[1]) == 0.0
            && self.basis[0].dot(self.basis[2]) == 0.0
            && self.basis[1].dot(self.basis[2]) == 0.0
        {
            return Ok(best);
        }
        let radius = best.norm();
        let mut bounds = [0_i64; 3];
        let mut count = 1_u64;
        for (i, bound) in bounds.iter_mut().enumerate() {
            if self.periodic[i] {
                let extent =
                    (radius * self.reciprocal[i].norm() * (1.0 + 64.0 * f64::EPSILON)).ceil();
                if !extent.is_finite() || extent > 500_000.0 {
                    // Along this axis alone, 2 * extent + 1 images exceed the
                    // bound; `as` saturates an infinite extent.
                    return Err(image_limit(Some((2.0 * extent + 1.0) as u64)));
                }
                *bound = extent as i64;
                let next = count.checked_mul(2 * (*bound as u64) + 1);
                count = next
                    .filter(|n| *n <= MAX_LATTICE_IMAGES as u64)
                    .ok_or_else(|| image_limit(next))?;
            }
        }
        for a in -bounds[0]..=bounds[0] {
            for b in -bounds[1]..=bounds[1] {
                for c in -bounds[2]..=bounds[2] {
                    if [a, b, c] == [0; 3] {
                        continue;
                    }
                    let candidate = self.cartesian([a as f64, b as f64, c as f64]);
                    if candidate.norm() < best.norm() {
                        best = candidate;
                    }
                }
            }
        }
        if !best.is_finite() || best.norm() == 0.0 {
            return Err(GeometryError::cell_numerical_failure());
        }
        Ok(best)
    }
}

#[cfg(doc)]
use crate::diagnostics::GeometryErrorKind as Kind;
