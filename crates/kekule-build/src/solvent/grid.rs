//! A periodic grid of points with payloads, for searches within a cutoff.

use kekule::math::{Lattice, PeriodicCellError, Point3, Vector3};
use kekule::units::{Quantity, CANONICAL_LENGTH_UNIT};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// A grid cell, by its bin along each lattice vector.
type Cell = (i64, i64, i64);

/// Points with payloads, binned by a lattice's wrapped fractional coordinates
/// into cells at least as wide as a cutoff, so the points within the cutoff of
/// a point lie in the 27 cells around its own.
///
/// The grid grows a point at a time. A search visits the cells around a
/// candidate's in a fixed order, and each cell's points in the order they were
/// added. The grid only finds candidates; its callers measure them.
#[derive(Debug, Clone)]
pub(super) struct PeriodicGrid<T> {
    lattice: Lattice,
    /// The fractional bins along each lattice vector.
    bins: [i64; 3],
    /// The points of each occupied cell.
    cells: HashMap<Cell, Vec<(Point3, T)>, BuildHasherDefault<CellHasher>>,
    len: usize,
}

impl<T: Copy> PeriodicGrid<T> {
    /// An empty grid over `lattice` for searches within `cutoff`,
    /// whose fractional bins are sized from the reciprocal-vector norms, so
    /// that a displacement within the cutoff changes each wrapped fractional
    /// coordinate by at most one bin. A skewed cell still needs exact
    /// nearest-image measurement of the candidates.
    ///
    /// Fails with [`PeriodicCellError::NumericalFailure`] for a cutoff that is not
    /// positive or bins that are not finite.
    pub(super) fn new(lattice: &Lattice, cutoff: f64) -> Result<Self, PeriodicCellError> {
        let spans = reciprocal_norms(lattice)?.map(|norm| norm * cutoff);
        if cutoff <= 0.0 || spans.iter().any(|span| !span.is_finite() || *span <= 0.0) {
            return Err(PeriodicCellError::NumericalFailure);
        }
        let bins = spans.map(|span| {
            (1.0 / (span * (1.0 + 128.0 * f64::EPSILON)))
                .floor()
                .clamp(1.0, 1_000_000.0) as i64
        });
        Ok(Self {
            lattice: lattice.clone(),
            bins,
            cells: HashMap::default(),
            len: 0,
        })
    }

    /// Adds `point`, after the points already there.
    ///
    /// Fails with [`PeriodicCellError::NumericalFailure`] when its fractional
    /// coordinates are not finite or too large to wrap exactly.
    pub(super) fn insert(&mut self, point: Point3, payload: T) -> Result<(), PeriodicCellError> {
        let cell = self.locate(point)?;
        self.cells.entry(cell).or_default().push((point, payload));
        self.len += 1;
        Ok(())
    }

    /// The number of points.
    pub(super) fn len(&self) -> usize {
        self.len
    }

    fn locate(&self, point: Point3) -> Result<Cell, PeriodicCellError> {
        let fractional = self
            .lattice
            .fractional_point(Quantity::new(point, CANONICAL_LENGTH_UNIT))?;
        if fractional
            .iter()
            .any(|value| value.abs() >= 2.0_f64.powi(48))
        {
            return Err(PeriodicCellError::NumericalFailure);
        }
        let axis = |axis: usize| {
            ((fractional[axis].rem_euclid(1.0) * self.bins[axis] as f64).floor() as i64)
                .min(self.bins[axis] - 1)
        };
        Ok((axis(0), axis(1), axis(2)))
    }

    /// Whether `test` holds for a point around `candidate`, passing the
    /// points to it in grid order until it does or fails.
    ///
    /// Fails as `test` does, or with [`PeriodicCellError::NumericalFailure`]
    /// when the grid cannot wrap `candidate`.
    pub(super) fn try_any_near<E: From<PeriodicCellError>>(
        &self,
        candidate: &Point3,
        mut test: impl FnMut(&Point3, T) -> Result<bool, E>,
    ) -> Result<bool, E> {
        let (x, y, z) = self.locate(*candidate)?;
        // A lattice of fewer than three bins along an axis wraps onto a cell
        // already visited, which is visited once.
        let axes: [[i64; 3]; 3] = std::array::from_fn(|axis| {
            let (key, bins) = ([x, y, z][axis], self.bins[axis]);
            [(key + bins - 1) % bins, key, (key + 1) % bins]
        });
        for a in 0..3 {
            if axes[0][..a].contains(&axes[0][a]) {
                continue;
            }
            for b in 0..3 {
                if axes[1][..b].contains(&axes[1][b]) {
                    continue;
                }
                for c in 0..3 {
                    if axes[2][..c].contains(&axes[2][c]) {
                        continue;
                    }
                    let cell = (axes[0][a], axes[1][b], axes[2][c]);
                    for (point, payload) in self.cells.get(&cell).into_iter().flatten() {
                        if test(point, *payload)? {
                            return Ok(true);
                        }
                    }
                }
            }
        }
        Ok(false)
    }
}

/// The lengths of the reciprocal basis vectors, whose Cartesian components
/// are the fractional coordinates of the Cartesian unit vectors.
fn reciprocal_norms(lattice: &Lattice) -> Result<[f64; 3], PeriodicCellError> {
    let along = |x: f64, y: f64, z: f64| {
        lattice.fractional(Quantity::new(Vector3::new(x, y, z), CANONICAL_LENGTH_UNIT))
    };
    let (x, y, z) = (
        along(1.0, 0.0, 0.0)?,
        along(0.0, 1.0, 0.0)?,
        along(0.0, 0.0, 1.0)?,
    );
    Ok(std::array::from_fn(|axis| {
        Vector3::new(x[axis], y[axis], z[axis]).norm()
    }))
}

/// A fast hash of cells, whose coordinates are small integers.
#[derive(Default)]
struct CellHasher(u64);

impl Hasher for CellHasher {
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }

    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.write_u64(u64::from(byte));
        }
    }

    fn write_u64(&mut self, value: u64) {
        self.0 = (self.0.rotate_left(21) ^ value).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }

    fn write_i64(&mut self, value: i64) {
        self.write_u64(value as u64);
    }
}

#[cfg(test)]
mod tests;
