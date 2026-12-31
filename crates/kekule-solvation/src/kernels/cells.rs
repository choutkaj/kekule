//! Finding the atoms whose spheres can touch.

use kekule_core::math::Point3;

use super::reset;

/// Above this many atoms, partners are found through a cell grid.
const GRID_ATOMS: usize = 512;

/// The most cells per atom; a sparser solute gets larger cells.
const MAX_CELLS_PER_ATOM: f64 = 4.0;

/// How much larger a cell is than the largest pair cutoff, so that rounding
/// never puts two partners more than one cell apart.
const CELL_MARGIN: f64 = 1e-6;

/// Whether atoms at `a` and `b` are closer than `cutoff`.
#[inline]
fn within(a: Point3, b: Point3, cutoff: f64) -> bool {
    (a - b).norm_squared() < cutoff * cutoff
}

/// The atoms of one set of coordinates, binned into cubic cells when there
/// are many.
///
/// Atoms `i` and `j` are partners when they are closer than
/// `radius[i] + radius[j] + margin`.
#[derive(Debug, Default)]
pub(crate) struct Cells {
    /// Cells along each axis, or `None` when every pair is tested.
    counts: Option<[usize; 3]>,
    /// The cell of every atom, along each axis.
    cell_of: Vec<[usize; 3]>,
    /// The atoms of cell `c` are `atoms[starts[c]..starts[c + 1]]`.
    starts: Vec<usize>,
    /// Atoms sorted by cell, ascending within each.
    atoms: Vec<usize>,
}

impl Cells {
    /// Bins finite coordinates for positive radii and margin, in nm.
    pub(crate) fn bin(&mut self, x: &[Point3], radius: &[f64], margin: f64) {
        self.bin_above(GRID_ATOMS, x, radius, margin);
    }

    fn bin_above(&mut self, grid_atoms: usize, x: &[Point3], radius: &[f64], margin: f64) {
        self.counts = None;
        if x.len() <= grid_atoms {
            return;
        }
        let axes = |p: Point3| [p.x, p.y, p.z];
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for &p in x {
            for (axis, value) in axes(p).into_iter().enumerate() {
                low[axis] = low[axis].min(value);
                high[axis] = high[axis].max(value);
            }
        }
        let extent = [0, 1, 2].map(|axis| high[axis] - low[axis]);
        if !extent.iter().all(|e| e.is_finite()) {
            return;
        }
        let largest = radius.iter().copied().fold(0.0, f64::max);
        let mut edge = (2.0 * largest + margin) * (1.0 + CELL_MARGIN);
        let most = MAX_CELLS_PER_ATOM * x.len() as f64 + 27.0;
        let along = |extent: f64, edge: f64| (extent / edge).floor() + 1.0;
        while extent.iter().map(|&e| along(e, edge)).product::<f64>() > most {
            edge *= 1.5;
        }
        // Each count is at most `most`, so the casts are exact.
        let counts = extent.map(|e| along(e, edge) as usize);
        self.counts = Some(counts);
        self.cell_of.clear();
        self.cell_of.extend(x.iter().map(|&p| {
            let p = axes(p);
            [0, 1, 2].map(|axis| {
                let cell = ((p[axis] - low[axis]) / edge).floor() as usize;
                cell.min(counts[axis] - 1)
            })
        }));

        // A counting sort by cell.
        reset(&mut self.starts, counts.iter().product::<usize>() + 1, 0);
        for &cell in &self.cell_of {
            self.starts[flat(counts, cell)] += 1;
        }
        let mut end = 0;
        for start in &mut self.starts {
            end += *start;
            *start = end;
        }
        reset(&mut self.atoms, x.len(), 0);
        for (atom, &cell) in self.cell_of.iter().enumerate().rev() {
            let slot = &mut self.starts[flat(counts, cell)];
            *slot -= 1;
            self.atoms[*slot] = atom;
        }
    }

    /// Calls `visit` with every partner of atom `i`, in an order that depends
    /// only on the coordinates and radii.
    pub(crate) fn partners(
        &self,
        i: usize,
        x: &[Point3],
        radius: &[f64],
        margin: f64,
        mut visit: impl FnMut(usize),
    ) {
        let mut test = |j: usize| {
            if j != i && within(x[i], x[j], radius[i] + radius[j] + margin) {
                visit(j);
            }
        };
        let Some(counts) = self.counts else {
            (0..x.len()).for_each(test);
            return;
        };
        let [cx, cy, cz] = self.cell_of[i];
        let near = |c: usize, count: usize| c.saturating_sub(1)..=(c + 1).min(count - 1);
        for z in near(cz, counts[2]) {
            for y in near(cy, counts[1]) {
                // Neighboring cells along x are adjacent in the sorted atoms.
                let cells = near(cx, counts[0]);
                let first = self.starts[flat(counts, [*cells.start(), y, z])];
                let last = self.starts[flat(counts, [*cells.end(), y, z]) + 1];
                self.atoms[first..last].iter().copied().for_each(&mut test);
            }
        }
    }
}

fn flat(counts: [usize; 3], [x, y, z]: [usize; 3]) -> usize {
    (z * counts[1] + y) * counts[0] + x
}

#[cfg(test)]
mod tests;
