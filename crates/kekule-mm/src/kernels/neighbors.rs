//! Neighbor lists of open systems, for [`Nonbonded`].

use std::ops::{Range, RangeInclusive};
use std::sync::{Arc, Mutex, Weak};

use kekule::diagnostics::Cancelled;
use kekule::math::Point3;
use kekule::parallel::Run;

use super::nonbonded::{item_atoms, lock, spread_items, Nonbonded};

/// The bits of a list entry that hold the other atom.
pub(super) const INDEX: u32 = !SCALED;
/// The bit of a list entry that marks a pair with scales of its own.
///
/// A topology of 2^31 atoms would not fit in memory, so no index needs it.
pub(super) const SCALED: u32 = 1 << 31;

/// More entries than this, 1 GiB, are not kept: such a system is evaluated
/// over all pairs.
const MAX_ENTRIES: f64 = (1 << 28) as f64;
/// A list that keeps more than this share of all pairs saves too little.
const MAX_SHARE: f64 = 0.7;
/// Grid cells per atom, at most, plus [`SPARE_CELLS`].
const CELLS_PER_ATOM: f64 = 8.0;
const SPARE_CELLS: f64 = 4096.0;
/// Points searched around to estimate a list's length.
const SAMPLE: usize = 256;

/// For each atom, the atoms within the cutoff and a skin, in ascending order,
/// without excluded pairs.
///
/// The list serves later coordinates until an atom has moved half the skin:
/// two atoms within the cutoff then were within the cutoff and the skin when
/// it was built.
#[derive(Debug, Default)]
pub(crate) struct NeighborList {
    /// The interactions the list was built for; dead or another's when stale.
    owner: Weak<Nonbonded>,
    /// The coordinates the list was built at.
    built_at: Vec<Point3>,
    skin: f64,
    /// Whether an atom's row also holds the atoms below it.
    full: bool,
    /// Whether the list would be too large or save nothing, and is empty.
    declined: bool,
    /// Atoms per item of `items`.
    atoms: usize,
    items: Vec<Rows>,
    grid: Grid,
}

/// The rows of consecutive atoms.
#[derive(Debug, Default)]
struct Rows {
    /// The end of each row in `partners`.
    ends: Vec<usize>,
    partners: Vec<u32>,
    /// One bit per atom, to sort a row.
    found: Vec<u64>,
}

impl NeighborList {
    /// Makes the list serve `nonbonded` at `x`, rebuilding it unless it does
    /// already. With `full`, every row holds the partners on both sides.
    pub(super) fn update(
        &mut self,
        nonbonded: &Arc<Nonbonded>,
        x: &[Point3],
        reach: f64,
        skin: f64,
        full: bool,
        run: Run<'_>,
    ) -> Result<(), Cancelled> {
        if self.serves(nonbonded, x, skin, full) {
            return Ok(());
        }
        // Until the rebuild is complete the list serves nothing.
        self.owner = Weak::new();
        // The margin covers rounding in the distances compared.
        let radius = (reach + skin) * (1.0 + 1e-9);
        let n = x.len();
        self.full = full;
        self.skin = skin;
        self.built_at.clear();
        self.built_at.extend_from_slice(x);
        let expected = if self.grid.fill(x, radius) {
            self.grid.expected_partners(radius)
        } else {
            n as f64
        };
        let entries = expected * n as f64;
        self.declined = entries > MAX_ENTRIES || expected > MAX_SHARE * n as f64;
        if self.declined {
            self.items.clear();
        } else {
            // The estimate is below the share of `n` checked above.
            self.atoms = item_atoms(expected as usize);
            self.items
                .resize_with(n.div_ceil(self.atoms), Rows::default);
            let (atoms, grid) = (self.atoms, &self.grid);
            let items: Vec<_> = self.items.iter_mut().map(Mutex::new).collect();
            spread_items(run, items.len(), &|item| {
                let first = item * atoms;
                let last = (first + atoms).min(n);
                lock(&items[item]).fill(nonbonded, grid, x, first..last, radius, full);
            })?;
        }
        self.owner = Arc::downgrade(nonbonded);
        Ok(())
    }

    fn serves(&self, nonbonded: &Arc<Nonbonded>, x: &[Point3], skin: f64, full: bool) -> bool {
        // Two atoms that approach each other use up the skin together. The
        // margin covers rounding.
        let most = (0.5 * skin).powi(2) * (1.0 - 1e-9);
        std::ptr::eq(self.owner.as_ptr(), Arc::as_ptr(nonbonded))
            && self.skin == skin
            && (self.full || !full)
            && self.built_at.len() == x.len()
            && self
                .built_at
                .iter()
                .zip(x)
                .all(|(a, b)| a == b || (*a - *b).norm_squared() < most)
    }

    /// Whether every pair has to be visited instead.
    pub(super) fn declined(&self) -> bool {
        self.declined
    }

    /// How many atoms' rows are one work item.
    pub(super) fn item_atoms(&self) -> usize {
        self.atoms
    }

    /// The number of listed pairs.
    pub(super) fn pairs(&self) -> usize {
        let entries = self.items.iter().map(|rows| rows.partners.len());
        entries.sum::<usize>() / if self.full { 2 } else { 1 }
    }

    /// The partners of `atom` in ascending order, with [`SCALED`] on a pair
    /// with scales of its own.
    pub(super) fn row(&self, atom: usize) -> &[u32] {
        let rows = &self.items[atom / self.atoms];
        let at = atom % self.atoms;
        let start = if at == 0 { 0 } else { rows.ends[at - 1] };
        &rows.partners[start..rows.ends[at]]
    }
}

impl Rows {
    fn fill(
        &mut self,
        nonbonded: &Nonbonded,
        grid: &Grid,
        x: &[Point3],
        atoms: Range<usize>,
        radius: f64,
        full: bool,
    ) {
        let limit = radius * radius;
        self.ends.clear();
        self.partners.clear();
        self.found.clear();
        self.found.resize(x.len().div_ceil(64), 0);
        for atom in atoms {
            let center = x[atom];
            let from = if full { 0 } else { atom as u32 };
            let (mut low, mut high) = (usize::MAX, 0);
            grid.around(center, |points| {
                for &(point, other) in points {
                    let near = (center - point).norm_squared() < limit && other >= from;
                    let word = other as usize / 64;
                    self.found[word] |= u64::from(near) << (other % 64);
                    low = low.min(word);
                    high = high.max(word);
                }
            });
            // The atom finds itself, so there is a word to read.
            self.found[atom / 64] &= !(1 << (atom % 64));
            let exceptions = &nonbonded.exceptions[atom];
            for e in exceptions {
                if e.vdw == 0.0 && e.electrostatics == 0.0 {
                    self.found[e.atom as usize / 64] &= !(1 << (e.atom % 64));
                }
            }
            let start = self.partners.len();
            for word in low..=high {
                let mut bits = std::mem::take(&mut self.found[word]);
                while bits != 0 {
                    self.partners.push(word as u32 * 64 + bits.trailing_zeros());
                    bits &= bits - 1;
                }
            }
            for e in exceptions {
                if let Ok(at) = self.partners[start..].binary_search_by_key(&e.atom, |p| p & INDEX)
                {
                    self.partners[start + at] |= SCALED;
                }
            }
            if nonbonded.is_fixed(atom) {
                let mut kept = start;
                for at in start..self.partners.len() {
                    let partner = self.partners[at];
                    self.partners[kept] = partner;
                    kept += usize::from(!nonbonded.is_fixed((partner & INDEX) as usize));
                }
                self.partners.truncate(kept);
            }
            self.ends.push(self.partners.len());
        }
    }
}

/// Points sorted into the cubic cells of their bounding box.
#[derive(Debug, Default)]
struct Grid {
    low: Point3,
    /// Cells along each axis.
    sides: [usize; 3],
    /// Cells per nm.
    scale: f64,
    /// How many cells a search reaches to each side.
    reach: usize,
    /// The first of `points` of each cell, in x-major order, and their count.
    starts: Vec<u32>,
    /// The points with their indices, by cell.
    points: Vec<(Point3, u32)>,
}

impl Grid {
    /// Sorts `x`, which is not empty, for searches within `radius`, or
    /// returns `false` when its box has no finite size.
    fn fill(&mut self, x: &[Point3], radius: f64) -> bool {
        let (mut low, mut high) = (x[0], x[0]);
        for p in x {
            low = Point3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
            high = Point3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
        }
        let extent = [high.x - low.x, high.y - low.y, high.z - low.z];
        if !(extent.iter().all(|e| e.is_finite()) && radius > 0.0 && radius.is_finite()) {
            return false;
        }
        // Cells of half the radius fit its sphere better than whole ones.
        // They are slightly wider, so that rounding a coordinate to a cell
        // cannot put a partner out of reach.
        let mut edge = 0.5 * radius * (1.0 + 1e-6);
        let most = CELLS_PER_ATOM * x.len() as f64 + SPARE_CELLS;
        let sides = |edge: f64| extent.map(|e| (e / edge).floor() + 1.0);
        while sides(edge).iter().product::<f64>() > most {
            edge *= 1.25;
        }
        self.low = low;
        // No more cells than `most`, which fits.
        self.sides = sides(edge).map(|side| side as usize);
        self.scale = edge.recip();
        self.reach = (radius / edge) as usize + 1;
        let cells = self.sides.iter().product::<usize>();
        self.starts.clear();
        self.starts.resize(cells + 1, 0);
        let slot = |p: Point3| {
            let [a, b, c] = self.cell(p);
            (a * self.sides[1] + b) * self.sides[2] + c
        };
        let slots: Vec<usize> = x.iter().map(|&p| slot(p)).collect();
        for &slot in &slots {
            self.starts[slot + 1] += 1;
        }
        for cell in 0..cells {
            self.starts[cell + 1] += self.starts[cell];
        }
        self.points.clear();
        self.points.resize(x.len(), (low, 0));
        // Placing a point moves its cell's start to the cell's end.
        for (index, (&slot, &p)) in slots.iter().zip(x).enumerate() {
            let at = &mut self.starts[slot];
            self.points[*at as usize] = (p, index as u32);
            *at += 1;
        }
        self.starts.rotate_right(1);
        self.starts[0] = 0;
        true
    }

    fn cell(&self, p: Point3) -> [usize; 3] {
        let offsets = [p.x - self.low.x, p.y - self.low.y, p.z - self.low.z];
        std::array::from_fn(|axis| {
            // Offsets are not negative.
            ((offsets[axis] * self.scale) as usize).min(self.sides[axis] - 1)
        })
    }

    /// Hands every point in the cells within reach of `center` to `visit`, a
    /// run of cells at a time.
    fn around(&self, center: Point3, mut visit: impl FnMut(&[(Point3, u32)])) {
        let cell = self.cell(center);
        let [xs, ys, zs]: [RangeInclusive<usize>; 3] = std::array::from_fn(|axis| {
            cell[axis].saturating_sub(self.reach)
                ..=(cell[axis] + self.reach).min(self.sides[axis] - 1)
        });
        for a in xs {
            for b in ys.clone() {
                let row = (a * self.sides[1] + b) * self.sides[2];
                let start = self.starts[row + zs.start()] as usize;
                let end = self.starts[row + zs.end() + 1] as usize;
                visit(&self.points[start..end]);
            }
        }
    }

    /// How many points lie within `radius` of a point, on average over a
    /// sample of the points.
    fn expected_partners(&self, radius: f64) -> f64 {
        let step = self.points.len().div_ceil(SAMPLE);
        let (mut found, mut searches) = (0, 0);
        for &(center, _) in self.points.iter().step_by(step) {
            self.around(center, |points| {
                found += points
                    .iter()
                    .filter(|(p, _)| (center - *p).norm_squared() < radius * radius)
                    .count();
            });
            searches += 1;
        }
        found as f64 / f64::from(searches.max(1))
    }
}
