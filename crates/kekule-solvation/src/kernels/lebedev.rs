//! The Lebedev-Laikov quadrature grid on the unit sphere.

use std::sync::OnceLock;

use kekule_core::math::Vector3;

/// Directions of unit length and positive weights that sum to 1.
#[derive(Debug)]
pub(crate) struct LebedevGrid {
    pub(crate) points: Vec<Vector3>,
    pub(crate) weights: Vec<f64>,
}

/// The grid of 194 points, exact to degree 23, parsed on first use; see
/// `data/lebedev/PROVENANCE.md`.
pub(crate) fn grid() -> &'static LebedevGrid {
    static GRID: OnceLock<LebedevGrid> = OnceLock::new();
    GRID.get_or_init(|| {
        let (points, weights) = include_str!("../../data/lebedev/194.txt")
            .lines()
            .map(|line| {
                let mut values = line.split_ascii_whitespace().map(|value| {
                    value
                        .parse::<f64>()
                        .expect("the embedded grid holds numbers")
                });
                let mut next = || values.next().expect("a grid line has four values");
                (Vector3::new(next(), next(), next()), next())
            })
            .unzip();
        LebedevGrid { points, weights }
    })
}

#[cfg(test)]
mod tests;
