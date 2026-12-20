//! Lebedev-Laikov quadrature grids on the unit sphere.

use std::sync::OnceLock;

use kekule::math::Vector3;

/// The supported grid sizes, in points per sphere.
pub(crate) const SIZES: [usize; 5] = [110, 194, 230, 302, 590];

/// The embedded grid of every size in [`SIZES`], one `x y z weight` line per
/// point; see `data/lebedev/PROVENANCE.md`.
const TEXTS: [&str; SIZES.len()] = [
    include_str!("../../data/lebedev/110.txt"),
    include_str!("../../data/lebedev/194.txt"),
    include_str!("../../data/lebedev/230.txt"),
    include_str!("../../data/lebedev/302.txt"),
    include_str!("../../data/lebedev/590.txt"),
];

/// Unit vectors and weights that sum to 1. The 230-point grid has six
/// negative weights.
#[derive(Debug)]
pub(crate) struct LebedevGrid {
    pub(crate) points: Vec<Vector3>,
    pub(crate) weights: Vec<f64>,
}

/// The grid with `points` points, parsed on first use, or `None` for a size
/// not in [`SIZES`].
pub(crate) fn grid(points: usize) -> Option<&'static LebedevGrid> {
    static GRIDS: [OnceLock<LebedevGrid>; SIZES.len()] = [const { OnceLock::new() }; SIZES.len()];
    let index = SIZES.iter().position(|&size| size == points)?;
    Some(GRIDS[index].get_or_init(|| parse(TEXTS[index])))
}

fn parse(text: &str) -> LebedevGrid {
    let (points, weights) = text
        .lines()
        .map(|line| {
            let mut values = line.split_ascii_whitespace().map(|value| {
                value
                    .parse::<f64>()
                    .expect("the embedded grids hold numbers")
            });
            let mut next = || values.next().expect("a grid line has four values");
            (Vector3::new(next(), next(), next()), next())
        })
        .unzip();
    LebedevGrid { points, weights }
}

#[cfg(test)]
mod tests;
