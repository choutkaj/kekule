//! Lennard-Jones and Coulomb interactions of all pairs or of the pairs
//! within a cutoff.
//!
//! # One order of summation
//!
//! Every way of evaluating a system gives the bits of the plain double loop
//! over pairs `(i, j)` with `i < j`, in order of `i` and then `j`, on one
//! thread. That loop adds each pair's energy to one running sum per component,
//! and an atom meets its partners in ascending order, so its gradient is the
//! sum over them in that order. Hence:
//!
//! - A pair beyond the cutoff contributes nothing, so a neighbor list with its
//!   rows in ascending order gives the same sums, whatever pairs beyond the
//!   cutoff it still holds.
//! - A thread that owns an atom sums its whole row, partners below it
//!   included, and needs no other thread's part. Each pair is then computed
//!   twice. The energies of a row's pairs `(i, j)` with `i < j` are kept and
//!   added to the running sums in order, whichever thread finishes first.

use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use kekule::diagnostics::Cancelled;
use kekule::math::{Point3, Vector3};
use kekule::parallel::{Executor, Run};
use kekule_potentials::{SingularGeometry, TermKey};

use super::neighbors::{NeighborList, INDEX, SCALED};
use super::{singular, Gradients, Singular, ELECTROSTATICS, MIN_DISTANCE_SQUARED, VAN_DER_WAALS};
use crate::SigmaMixing;

/// Pairs computed at once: enough to fill vector registers, few enough to
/// stay in the first cache level.
const BLOCK: usize = 64;
/// The most atoms whose rows are one work item.
pub(super) const ITEM_ATOMS: usize = 128;
/// About the most pairs of one work item, which bounds the energies it keeps.
pub(super) const ITEM_PAIRS: usize = 1 << 18;
/// Fewer candidate pairs than this are not worth starting threads for.
const PARALLEL_PAIRS: usize = 1 << 15;
/// Systems of at most this many atoms are evaluated without a neighbor list.
const UNLISTED_ATOMS: usize = 256;

/// Which Lennard-Jones pairs contribute, and how the energy ends. Distances
/// are in nm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum VdwRange {
    All,
    /// Pairs within this multiple of their sigma.
    SigmaMultiple(f64),
    Switched {
        start: f64,
        end: f64,
    },
}

/// Which Coulomb pairs contribute, and how the energy ends. Distances are in
/// nm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum CoulombRange {
    All,
    ShiftedForce(f64),
    Switched { start: f64, end: f64 },
}

/// The scales of a listed pair with atom `atom`; an exclusion has both zero.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PairScales {
    pub atom: u32,
    pub vdw: f64,
    pub electrostatics: f64,
}

/// Lennard-Jones 12-6 plus Coulomb over atom pairs. Listed pairs are scaled.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Nonbonded {
    pub mixing: SigmaMixing,
    pub vdw: VdwRange,
    pub coulomb: CoulombRange,
    /// Whether the Coulomb energy falls with the square of the distance, as
    /// with a dielectric proportional to it.
    pub inverse_square: bool,
    /// The Coulomb energy of two unit charges at 1 nm.
    pub coulomb_constant: f64,
    pub sigma: Vec<f64>,
    pub epsilon: Vec<f64>,
    pub charge: Vec<f64>,
    /// For each atom, its listed pairs in ascending order of the other atom.
    pub exceptions: Vec<Vec<PairScales>>,
    /// Atoms whose pairs with each other are left out; empty for none.
    pub fixed: Vec<bool>,
    /// How far beyond the cutoff a neighbor list reaches, in nm.
    pub skin: f64,
}

/// An evaluation that did not finish.
#[derive(Debug)]
pub(crate) enum Failure {
    Singular(Singular),
    Cancelled(Cancelled),
}

impl From<Singular> for Failure {
    fn from(error: Singular) -> Self {
        Self::Singular(error)
    }
}

impl From<Cancelled> for Failure {
    fn from(error: Cancelled) -> Self {
        Self::Cancelled(error)
    }
}

impl Nonbonded {
    /// The van der Waals and electrostatics energies at `x`, whose gradients
    /// are added to `gradients`.
    ///
    /// `list` is the caller's neighbor list, which may hold another system's
    /// or older coordinates; without one, a system that needs a list builds
    /// it for this call alone.
    pub(crate) fn evaluate(
        self: &Arc<Self>,
        x: &[Point3],
        gradients: &mut Gradients<'_>,
        list: Option<&mut NeighborList>,
        run: Run<'_>,
    ) -> Result<(f64, f64), Failure> {
        let n = x.len();
        let reach = self.reach();
        let executor = run.executor();
        let threads = match gradients {
            Gradients::Total(_) => executor.parallelism().get(),
            Gradients::None | Gradients::Components(_) => 1,
        };
        let mut own = NeighborList::default();
        let listed = if n > UNLISTED_ATOMS && reach.is_finite() {
            let (list, skin) = match list {
                Some(list) => (list, self.skin),
                None => (&mut own, 0.0),
            };
            list.update(self, x, reach, skin, threads > 1, run)?;
            Some(&*list).filter(|list| !list.declined())
        } else {
            None
        };
        let pairs = listed.map_or(n * n / 2, NeighborList::pairs);
        match gradients {
            Gradients::Total(gradient) if threads > 1 && pairs >= PARALLEL_PAIRS => {
                self.spread(x, gradient, listed, reach, run)
            }
            _ => self.sweep(x, gradients, listed, reach, run),
        }
    }

    /// The distance in nm beyond which no pair contributes; infinite without
    /// a cutoff.
    fn reach(&self) -> f64 {
        let vdw = if self.epsilon.iter().all(|&e| e == 0.0) {
            0.0
        } else {
            match self.vdw {
                VdwRange::All => f64::INFINITY,
                // No mixed sigma exceeds the largest one. The margin covers
                // the rounding of the kernel's own comparison.
                VdwRange::SigmaMultiple(multiple) => {
                    self.sigma.iter().copied().fold(0.0, f64::max) * multiple * (1.0 + 1e-9)
                }
                VdwRange::Switched { end, .. } => end,
            }
        };
        let coulomb = if self.charge.iter().all(|&q| q == 0.0) {
            0.0
        } else {
            match self.coulomb {
                CoulombRange::All => f64::INFINITY,
                CoulombRange::ShiftedForce(end) | CoulombRange::Switched { end, .. } => end,
            }
        };
        vdw.max(coulomb)
    }

    pub(super) fn is_fixed(&self, atom: usize) -> bool {
        self.fixed.get(atom).copied().unwrap_or(false)
    }

    /// The plain loop: every pair once, on the calling thread.
    fn sweep(
        &self,
        x: &[Point3],
        gradients: &mut Gradients<'_>,
        list: Option<&NeighborList>,
        reach: f64,
        run: Run<'_>,
    ) -> Result<(f64, f64), Failure> {
        let limit = reach * reach;
        let (mut vdw, mut electrostatics) = (0.0, 0.0);
        let mut block = Block::new();
        for i in 0..x.len() {
            if i % ITEM_ATOMS == 0 {
                run.check()?;
            }
            // Only this row changes the atom's own gradient until it ends.
            let mut own = match gradients {
                Gradients::Total(gradient) => gradient[i],
                Gradients::None | Gradients::Components(_) => Vector3::zero(),
            };
            let mut add = |block: &Block| {
                for (a, b) in block.vdw[..block.len].iter().zip(&block.coulomb) {
                    vdw += a;
                    electrostatics += b;
                }
                match gradients {
                    Gradients::None => {}
                    Gradients::Total(gradient) => {
                        for (j, r, lj, coulomb) in block.forces() {
                            let other = &mut gradient[j];
                            for scale in [lj, coulomb] {
                                add_scaled(&mut own, scale, r);
                                add_scaled(other, -scale, r);
                            }
                        }
                    }
                    Gradients::Components(_) => {
                        for (j, r, lj, coulomb) in block.forces() {
                            for (component, scale) in
                                [(VAN_DER_WAALS, lj), (ELECTROSTATICS, coulomb)]
                            {
                                gradients.add(component, i, r, scale);
                                gradients.add(component, j, r, -scale);
                            }
                        }
                    }
                }
            };
            match list {
                Some(list) => {
                    let row = list.row(i);
                    let above = row.partition_point(|&j| (j & INDEX) as usize <= i);
                    self.listed(x, i, &row[above..], limit, &mut block, &mut add)?;
                }
                None => self.unlisted(x, i, i + 1..x.len(), &mut block, &mut add)?,
            }
            if let Gradients::Total(gradient) = gradients {
                gradient[i] = own;
            }
        }
        Ok((vdw, electrostatics))
    }

    /// The same sums on the run's executor: each thread sums whole rows.
    fn spread(
        &self,
        x: &[Point3],
        gradient: &mut [Vector3],
        list: Option<&NeighborList>,
        reach: f64,
        run: Run<'_>,
    ) -> Result<(f64, f64), Failure> {
        let n = x.len();
        let limit = reach * reach;
        let atoms = list.map_or_else(|| item_atoms(n), NeighborList::item_atoms);
        let items: Vec<_> = gradient.chunks_mut(atoms).map(Mutex::new).collect();
        let ledger = Mutex::new(Ledger::default());
        // The first item that met a singular pair. Later ones cannot meet an
        // earlier pair, so they are skipped.
        let failed = AtomicUsize::new(usize::MAX);
        let error = Mutex::new(None::<Singular>);
        spread_items(run, items.len(), &|item| {
            if item > failed.load(Ordering::Relaxed) {
                return;
            }
            let mut energies = lock(&ledger).spare.pop().unwrap_or_default();
            energies.vdw.clear();
            energies.coulomb.clear();
            let mut block = Block::new();
            let mut gradient = lock(&items[item]);
            for (offset, total) in gradient.iter_mut().enumerate() {
                let i = item * atoms + offset;
                let mut sum = *total;
                let mut add = |block: &Block| {
                    for (_, r, lj, coulomb) in block.forces() {
                        add_scaled(&mut sum, lj, r);
                        add_scaled(&mut sum, coulomb, r);
                    }
                    let partners = &block.partner[..block.len];
                    let above = partners.partition_point(|&j| (j & INDEX) as usize <= i);
                    energies.vdw.extend_from_slice(&block.vdw[above..block.len]);
                    energies
                        .coulomb
                        .extend_from_slice(&block.coulomb[above..block.len]);
                };
                let result = match list {
                    Some(list) => self.listed(x, i, list.row(i), limit, &mut block, &mut add),
                    None => self.unlisted(x, i, 0..n, &mut block, &mut add),
                };
                *total = sum;
                if let Err(singular) = result {
                    failed.fetch_min(item, Ordering::Relaxed);
                    let mut first = lock(&error);
                    if first
                        .as_ref()
                        .is_none_or(|first| singular.atoms < first.atoms)
                    {
                        *first = Some(singular);
                    }
                    return;
                }
            }
            drop(gradient);
            Ledger::enter(&ledger, item, energies);
        })?;
        if let Some(singular) = error.into_inner().unwrap_or_else(PoisonError::into_inner) {
            return Err(singular.into());
        }
        let ledger = ledger.into_inner().unwrap_or_else(PoisonError::into_inner);
        assert!(
            ledger.next == items.len(),
            "every item entered its energies"
        );
        Ok(ledger.sums)
    }

    /// Computes the pairs of `atom` with the atoms in `range`, which a
    /// neighbor list would hold, and hands them to `add` in order, a block at
    /// a time.
    #[inline]
    fn unlisted(
        &self,
        x: &[Point3],
        atom: usize,
        range: Range<usize>,
        block: &mut Block,
        add: &mut impl FnMut(&Block),
    ) -> Result<(), Singular> {
        let exceptions = &self.exceptions[atom];
        let first = exceptions.partition_point(|e| (e.atom as usize) < range.start);
        let mut exceptions = exceptions[first..]
            .iter()
            .take_while(|e| (e.atom as usize) < range.end)
            .peekable();
        let fixed = self.is_fixed(atom);
        block.len = 0;
        let mut at = range.start;
        while at < range.end {
            // Up to the next atom that is not an ordinary partner.
            let mut end = exceptions.peek().map_or(range.end, |e| e.atom as usize);
            if at <= atom && atom < end {
                end = atom;
            }
            if fixed {
                end = (at..end).find(|&j| self.is_fixed(j)).unwrap_or(end);
            }
            while at < end {
                let some = (end - at).min(BLOCK - block.len);
                self.fill(x, atom, at..at + some, block);
                at += some;
                if block.len == BLOCK {
                    self.compute(atom, block)?;
                    add(block);
                    block.len = 0;
                }
            }
            if at < range.end {
                let listed = exceptions.next_if(|e| e.atom as usize == at);
                if at != atom && !(fixed && self.is_fixed(at)) {
                    let scales = listed.map_or((1.0, 1.0), |e| (e.vdw, e.electrostatics));
                    if scales != (0.0, 0.0) {
                        // Every full block was handed on above.
                        self.fill(x, atom, at..at + 1, block);
                        block.vdw_factor[block.len - 1] = scales.0;
                        block.charge[block.len - 1] = self.product(atom, at, scales.1);
                        if block.len == BLOCK {
                            self.compute(atom, block)?;
                            add(block);
                            block.len = 0;
                        }
                    }
                }
                at += 1;
            }
        }
        if block.len > 0 {
            self.compute(atom, block)?;
            add(block);
        }
        Ok(())
    }

    /// Appends the unscaled pairs of `atom` with the atoms in `range`, which
    /// fit into `block` and are all above or all below `atom`.
    #[inline]
    fn fill(&self, x: &[Point3], atom: usize, range: Range<usize>, block: &mut Block) {
        let (from, len) = (block.len, range.len());
        let to = from + len;
        block.len = to;
        let center = x[atom];
        let points = &x[range.clone()];
        let dx = &mut block.dx[from..to];
        let dy = &mut block.dy[from..to];
        let dz = &mut block.dz[from..to];
        let r2 = &mut block.r2[from..to];
        for k in 0..len {
            let r = center - points[k];
            dx[k] = r.x;
            dy[k] = r.y;
            dz[k] = r.z;
            r2[k] = r.norm_squared();
        }
        for (partner, j) in block.partner[from..to].iter_mut().zip(range.clone()) {
            // Topology atom indices are `u32`.
            *partner = j as u32;
        }
        block.vdw_factor[from..to].fill(1.0);
        let sigma = self.sigma[atom];
        let sigmas = self.sigma[range.clone()].iter();
        let sigma2 = block.sigma2[from..to].iter_mut();
        match self.mixing {
            SigmaMixing::Arithmetic => sigma2.zip(sigmas).for_each(|(s2, other)| {
                let mixed = (sigma + other) / 2.0;
                *s2 = mixed * mixed;
            }),
            SigmaMixing::Geometric => sigma2.zip(sigmas).for_each(|(s2, other)| {
                let mixed = (sigma * other).sqrt();
                *s2 = mixed * mixed;
            }),
        }
        let epsilon = self.epsilon[atom];
        let epsilon2 = block.epsilon2[from..to].iter_mut();
        for (e2, other) in epsilon2.zip(&self.epsilon[range.clone()]) {
            *e2 = epsilon * other;
        }
        // As `product` multiplies them.
        let charge = block.charge[from..to].iter_mut();
        let others = &self.charge[range.clone()];
        if range.start > atom {
            let lower = self.coulomb_constant * self.charge[atom];
            for (q, other) in charge.zip(others) {
                *q = lower * other;
            }
        } else {
            let (constant, upper) = (self.coulomb_constant, self.charge[atom]);
            for (q, other) in charge.zip(others) {
                *q = constant * other * upper;
            }
        }
    }

    /// Computes the pairs of `atom` with its `partners` within the distance
    /// whose square is `limit`, and hands them to `add` in order, a block at a
    /// time.
    #[inline]
    fn listed(
        &self,
        x: &[Point3],
        atom: usize,
        partners: &[u32],
        limit: f64,
        block: &mut Block,
        add: &mut impl FnMut(&Block),
    ) -> Result<(), Singular> {
        let center = x[atom];
        block.len = 0;
        for &partner in partners {
            let r = center - x[(partner & INDEX) as usize];
            let r2 = r.norm_squared();
            // The length is below `BLOCK`, a power of two.
            let k = block.len % BLOCK;
            block.partner[k] = partner;
            block.dx[k] = r.x;
            block.dy[k] = r.y;
            block.dz[k] = r.z;
            block.r2[k] = r2;
            // Without a branch, which a processor could not predict.
            block.len += usize::from(r2 < limit);
            if block.len == BLOCK {
                self.gather(atom, block);
                self.compute(atom, block)?;
                add(block);
                block.len = 0;
            }
        }
        if block.len > 0 {
            self.gather(atom, block);
            self.compute(atom, block)?;
            add(block);
        }
        Ok(())
    }

    /// Looks up the parameters of the partners in `block`.
    #[inline]
    fn gather(&self, atom: usize, block: &mut Block) {
        let (sigma, epsilon) = (self.sigma[atom], self.epsilon[atom]);
        for k in 0..block.len.min(BLOCK) {
            let partner = block.partner[k];
            let other = (partner & INDEX) as usize;
            let (vs, qs) = if partner & SCALED == 0 {
                (1.0, 1.0)
            } else {
                self.scales(atom, other)
            };
            block.vdw_factor[k] = vs;
            let mixed = match self.mixing {
                SigmaMixing::Arithmetic => (sigma + self.sigma[other]) / 2.0,
                SigmaMixing::Geometric => (sigma * self.sigma[other]).sqrt(),
            };
            block.sigma2[k] = mixed * mixed;
            block.epsilon2[k] = epsilon * self.epsilon[other];
            block.charge[k] = self.product(atom, other, qs);
        }
    }

    /// The Coulomb energy of a pair at 1 nm. The rounding of the product
    /// depends on the order of its factors, so the lower atom's comes first.
    #[inline]
    fn product(&self, atom: usize, other: usize, scale: f64) -> f64 {
        let (low, high) = (atom.min(other), atom.max(other));
        scale * self.coulomb_constant * self.charge[low] * self.charge[high]
    }

    /// Computes the energies of a block of pairs of `atom` and their
    /// derivatives by distance, over the distance.
    ///
    /// The loops hold no branches, so they compile to vector instructions. A
    /// pair without an interaction gets zeros, which change no sum.
    #[inline]
    fn compute(&self, atom: usize, block: &mut Block) -> Result<(), Singular> {
        let len = block.len;
        let r2 = &mut block.r2[..len];
        if r2
            .iter()
            .fold(false, |any, r2| any | (*r2 < MIN_DISTANCE_SQUARED))
        {
            let pair = (0..len).find(|&k| {
                r2[k] < MIN_DISTANCE_SQUARED
                    && (block.vdw_factor[k] * block.epsilon2[k] != 0.0 || block.charge[k] != 0.0)
            });
            if let Some(k) = pair {
                let other = (block.partner[k] & INDEX) as usize;
                return Err(singular(
                    TermKey::NONBONDED_PAIR,
                    &[atom.min(other), atom.max(other)],
                    SingularGeometry::CoincidentAtoms,
                ));
            }
            // Atoms at one place that do not interact.
            for r2 in r2 {
                *r2 = r2.max(MIN_DISTANCE_SQUARED);
            }
        }
        let r2 = &block.r2[..len];
        let (energy, scale) = (&mut block.vdw[..len], &mut block.vdw_scale[..len]);
        let sigma2 = &block.sigma2[..len];
        lennard_jones(
            r2,
            sigma2,
            &block.epsilon2[..len],
            &block.vdw_factor[..len],
            energy,
            scale,
        );
        match self.vdw {
            VdwRange::All => {}
            VdwRange::SigmaMultiple(multiple) => end_at(r2, sigma2, multiple, energy, scale),
            VdwRange::Switched { start, end } => switch(r2, energy, scale, start, end),
        }

        let charge = &block.charge[..len];
        let (energy, scale) = (&mut block.coulomb[..len], &mut block.coulomb_scale[..len]);
        coulomb(r2, charge, self.inverse_square, energy, scale);
        match self.coulomb {
            CoulombRange::All => {}
            CoulombRange::ShiftedForce(end) => {
                shift(r2, charge, self.inverse_square, end, energy, scale);
            }
            CoulombRange::Switched { start, end } => switch(r2, energy, scale, start, end),
        }
        Ok(())
    }

    /// The scales of a listed pair.
    fn scales(&self, atom: usize, other: usize) -> (f64, f64) {
        let exceptions = &self.exceptions[atom];
        match exceptions.binary_search_by_key(&other, |e| e.atom as usize) {
            Ok(at) => (exceptions[at].vdw, exceptions[at].electrostatics),
            Err(_) => (1.0, 1.0),
        }
    }
}

// The kernels below take slices of one length. As arguments they are known
// not to overlap, which lets the loops become vector instructions.

fn lennard_jones(
    r2: &[f64],
    sigma2: &[f64],
    epsilon2: &[f64],
    factor: &[f64],
    energy: &mut [f64],
    scale: &mut [f64],
) {
    let len = r2.len();
    let (sigma2, epsilon2, factor) = (&sigma2[..len], &epsilon2[..len], &factor[..len]);
    let (energy, scale) = (&mut energy[..len], &mut scale[..len]);
    for k in 0..len {
        let s2 = sigma2[k] / r2[k];
        let epsilon = epsilon2[k].sqrt();
        let s6 = s2 * s2 * s2;
        let s12 = s6 * s6;
        energy[k] = factor[k] * 4.0 * epsilon * (s12 - s6);
        // (dE/dr) / r
        scale[k] = factor[k] * 24.0 * epsilon * (s6 - 2.0 * s12) / r2[k];
    }
}

/// Leaves out the pairs beyond `multiple` times their sigma.
fn end_at(r2: &[f64], sigma2: &[f64], multiple: f64, energy: &mut [f64], scale: &mut [f64]) {
    let len = r2.len();
    let sigma2 = &sigma2[..len];
    let (energy, scale) = (&mut energy[..len], &mut scale[..len]);
    for k in 0..len {
        let beyond = sigma2[k] / r2[k] * multiple * multiple < 1.0;
        energy[k] = if beyond { 0.0 } else { energy[k] };
        scale[k] = if beyond { 0.0 } else { scale[k] };
    }
}

/// The energies `charge / r`, or `charge / r^2` with `inverse_square`.
fn coulomb(
    r2: &[f64],
    charge: &[f64],
    inverse_square: bool,
    energy: &mut [f64],
    scale: &mut [f64],
) {
    let len = r2.len();
    let charge = &charge[..len];
    let (energy, scale) = (&mut energy[..len], &mut scale[..len]);
    // An energy `c / r^p` has the derivative `-p E / r`.
    if inverse_square {
        for k in 0..len {
            energy[k] = charge[k] / r2[k];
            scale[k] = -2.0 * energy[k] / r2[k];
        }
    } else {
        for k in 0..len {
            energy[k] = charge[k] / r2[k].sqrt();
            scale[k] = -energy[k] / r2[k];
        }
    }
}

/// Shifts the Coulomb force to zero at `end`, and the energy to match.
fn shift(
    r2: &[f64],
    charge: &[f64],
    inverse_square: bool,
    end: f64,
    energy: &mut [f64],
    scale: &mut [f64],
) {
    // The energy of a unit product at `end`, and minus its derivative.
    let (value, slope) = if inverse_square {
        let value = 1.0 / (end * end);
        (value, 2.0 * value / end)
    } else {
        (1.0 / end, 1.0 / end / end)
    };
    let len = r2.len();
    let charge = &charge[..len];
    let (energy, scale) = (&mut energy[..len], &mut scale[..len]);
    for k in 0..len {
        let r = r2[k].sqrt();
        let within = r2[k] < end * end;
        let shifted = energy[k] - charge[k] * (value - slope * (r - end));
        energy[k] = if within { shifted } else { 0.0 };
        let shifted = scale[k] + charge[k] * slope / r;
        scale[k] = if within { shifted } else { 0.0 };
    }
}

#[inline]
fn add_scaled(sum: &mut Vector3, scale: f64, r: Vector3) {
    sum.x += scale * r.x;
    sum.y += scale * r.y;
    sum.z += scale * r.z;
}

/// Multiplies energies by `1 - 10 t^3 + 15 t^4 - 6 t^5`, where `t` runs from 0
/// at `start` to 1 at `end`, and changes the derivatives to match. Up to
/// `start` the factor is exactly 1, and from `end` on exactly 0.
fn switch(r2: &[f64], energy: &mut [f64], scale: &mut [f64], start: f64, end: f64) {
    let width = end - start;
    for ((r2, energy), scale) in r2.iter().zip(energy).zip(scale) {
        let r = r2.sqrt();
        let t = ((r - start) / width).clamp(0.0, 1.0);
        let factor = 1.0 - t * t * t * (10.0 - t * (15.0 - 6.0 * t));
        let slope = -30.0 * t * t * (1.0 - t) * (1.0 - t) / width;
        *scale = *scale * factor + *energy * slope / r;
        *energy *= factor;
    }
}

/// Pairs of one atom, as parallel arrays, of which the first `len` count.
struct Block {
    len: usize,
    /// The other atom, with [`SCALED`] for a listed pair.
    partner: [u32; BLOCK],
    dx: [f64; BLOCK],
    dy: [f64; BLOCK],
    dz: [f64; BLOCK],
    r2: [f64; BLOCK],
    sigma2: [f64; BLOCK],
    /// The product of the two epsilons.
    epsilon2: [f64; BLOCK],
    vdw_factor: [f64; BLOCK],
    /// The Coulomb energy at 1 nm.
    charge: [f64; BLOCK],
    vdw: [f64; BLOCK],
    vdw_scale: [f64; BLOCK],
    coulomb: [f64; BLOCK],
    coulomb_scale: [f64; BLOCK],
}

impl Block {
    fn new() -> Self {
        Self {
            len: 0,
            partner: [0; BLOCK],
            dx: [0.0; BLOCK],
            dy: [0.0; BLOCK],
            dz: [0.0; BLOCK],
            r2: [0.0; BLOCK],
            sigma2: [0.0; BLOCK],
            epsilon2: [0.0; BLOCK],
            vdw_factor: [0.0; BLOCK],
            charge: [0.0; BLOCK],
            vdw: [0.0; BLOCK],
            vdw_scale: [0.0; BLOCK],
            coulomb: [0.0; BLOCK],
            coulomb_scale: [0.0; BLOCK],
        }
    }

    /// Each pair's other atom, its vector from there, and the scales of the
    /// vector in the van der Waals and electrostatics gradients.
    #[inline]
    fn forces(&self) -> impl Iterator<Item = (usize, Vector3, f64, f64)> + '_ {
        (0..self.len.min(BLOCK)).map(|k| {
            (
                (self.partner[k] & INDEX) as usize,
                Vector3::new(self.dx[k], self.dy[k], self.dz[k]),
                self.vdw_scale[k],
                self.coulomb_scale[k],
            )
        })
    }
}

/// The pair energies of one work item, in order.
#[derive(Debug, Default)]
struct Energies {
    vdw: Vec<f64>,
    coulomb: Vec<f64>,
}

/// Adds the pair energies of work items in the items' order, whatever order
/// they finish in.
#[derive(Debug, Default)]
struct Ledger {
    /// The item whose energies come next.
    next: usize,
    sums: (f64, f64),
    /// Whether a thread is adding, outside the lock.
    adding: bool,
    waiting: BTreeMap<usize, Energies>,
    /// Buffers to use again.
    spare: Vec<Energies>,
}

impl Ledger {
    /// Hands in the energies of `item`. One thread at a time adds what is
    /// next in order; the others leave theirs and go on.
    fn enter(ledger: &Mutex<Self>, item: usize, energies: Energies) {
        let mut state = lock(ledger);
        state.waiting.insert(item, energies);
        if state.adding {
            return;
        }
        state.adding = true;
        loop {
            let next = state.next;
            let Some(energies) = state.waiting.remove(&next) else {
                state.adding = false;
                return;
            };
            let (mut vdw, mut coulomb) = state.sums;
            drop(state);
            for (a, b) in energies.vdw.iter().zip(&energies.coulomb) {
                vdw += a;
                coulomb += b;
            }
            state = lock(ledger);
            state.sums = (vdw, coulomb);
            state.next += 1;
            state.spare.push(energies);
        }
    }
}

/// How many atoms' rows of `partners` candidate pairs each are one work item.
pub(super) fn item_atoms(partners: usize) -> usize {
    (ITEM_PAIRS / partners.max(1)).clamp(1, ITEM_ATOMS)
}

/// Runs `work` on each of `items` items on the run's executor. A thread takes
/// the next item when it is done with one.
///
/// Polls the run's cancellation before every item.
pub(super) fn spread_items(
    run: Run<'_>,
    items: usize,
    work: &(dyn Fn(usize) + Sync),
) -> Result<(), Cancelled> {
    let executor: &dyn Executor = run.executor();
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let cancelled = Mutex::new(None);
    executor.run(executor.parallelism().get().min(items), &|_| loop {
        let item = next.fetch_add(1, Ordering::Relaxed);
        if item >= items {
            return;
        }
        if let Err(error) = run.check() {
            next.store(items, Ordering::Relaxed);
            *lock(&cancelled) = Some(error);
            return;
        }
        work(item);
        done.fetch_add(1, Ordering::Relaxed);
    });
    match cancelled
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner)
    {
        Some(error) => Err(error),
        None => {
            assert!(
                done.into_inner() == items,
                "the executor ran every work item"
            );
            Ok(())
        }
    }
}

/// Locks a mutex, also after another thread panicked while holding it: the
/// executor passes that panic on.
pub(super) fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}
