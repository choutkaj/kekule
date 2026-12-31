use kekule_core::diagnostics::GeometryError;
use kekule_core::math::{Lattice, Point3, PointGrid};

/// Points in a periodic grid of the lattice, measured by exact Cartesian
/// nearest-image distance, which skewed cells need.
pub(super) struct Neighbors<'a> {
    geometry: &'a Lattice,
    grid: PointGrid<usize>,
}
impl<'a> Neighbors<'a> {
    pub(super) fn new(geometry: &'a Lattice, cutoff: f64) -> Result<Self, GeometryError> {
        Ok(Self {
            geometry,
            grid: PointGrid::periodic(geometry, cutoff)?,
        })
    }
    pub(super) fn insert(&mut self, point: Point3) -> Result<(), GeometryError> {
        self.grid.insert(point, self.grid.len())
    }
    /// Predicate gets insertion index and exact periodic distance in nm.
    pub(super) fn any(
        &self,
        point: Point3,
        mut predicate: impl FnMut(usize, f64) -> bool,
    ) -> Result<bool, GeometryError> {
        self.grid.try_any_near(&point, |other, index| {
            let distance = self.geometry.minimum_image(point - *other)?.norm();
            if !distance.is_finite() {
                return Err(GeometryError::cell_numerical_failure());
            }
            Ok(predicate(index, distance))
        })
    }
}

#[cfg(test)]
mod tests;
