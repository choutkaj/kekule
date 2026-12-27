//! Inverting a stereocenter or a double bond by moving its smaller side.
use std::collections::BTreeSet;

use super::StructureEditor;
use crate::math::{Point3, Vector3};
use crate::molecule::BondOrder;
use crate::structure::placement::{unit, PlacementError};
use crate::topology::edit::{EditAtomId, EditBondId};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

/// Bond directions whose bisector is shorter than this, as a fraction of a
/// unit direction, lie on one line.
const COLLINEAR: f64 = 1.0e-3;

impl StructureEditor {
    /// Inverts the stereocenter at `atom` by moving atoms: its two smallest
    /// branches that leave it outside a ring swap places, each turned half a
    /// turn about the line halfway between their bonds, so that neither is
    /// mirrored and every other configuration stays. A branch is a neighbor
    /// with every atom beyond it; the smaller has fewer atoms, the earlier
    /// neighbor when they are alike. Specified stereo stored at the center
    /// is inverted with it, keeping its group.
    ///
    /// Positions are read as the draft holds them: in a periodic cell, the
    /// moved atoms move as stored, without lattice images. Returns the moved
    /// atoms, in handle order.
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] for an invalid handle,
    /// [`PlacementError::NoMovableBranches`] when fewer than two branches
    /// leave the center outside a ring, and
    /// [`PlacementError::DegenerateGeometry`] when the two branches' bonds
    /// lie on one line. The draft is unchanged on error.
    pub fn invert_stereocenter(
        &mut self,
        atom: EditAtomId,
    ) -> Result<Vec<EditAtomId>, PlacementError> {
        let mut branches = Vec::new();
        for neighbor in self.topology.neighbors(atom)?.collect::<Vec<_>>() {
            if let Some(branch) = self.side(neighbor, atom) {
                branches.push((neighbor, branch));
            }
        }
        // A stable sort keeps neighbor order among branches alike.
        branches.sort_by_key(|(_, branch)| branch.len());
        let [(first, a), (second, b), ..] = &branches[..] else {
            return Err(PlacementError::NoMovableBranches { atom });
        };
        let center = self.canonical_point(atom);
        let direction = |other: EditAtomId| unit(self.canonical_point(other) - center);
        let axis = match (direction(*first), direction(*second)) {
            (Some(a), Some(b)) if (a + b).norm() >= COLLINEAR => unit(a + b),
            _ => None,
        }
        .ok_or(PlacementError::DegenerateGeometry { atom })?;
        let moved = a.union(b).copied().collect::<Vec<_>>();
        self.topology.invert_stored_stereo(Ok(atom))?;
        self.half_turn(&moved, center, axis);
        Ok(moved)
    }

    /// Inverts the double bond `bond` by moving atoms: its smaller side, an
    /// endpoint's substituents with every atom beyond them, turns half a turn
    /// about the bond, so that cis becomes trans and every other
    /// configuration stays. The smaller side has fewer atoms, the second
    /// endpoint's when they are alike. Specified stereo stored on the bond is
    /// inverted with it, keeping its group.
    ///
    /// Positions are read as the draft holds them: in a periodic cell, the
    /// moved atoms move as stored, without lattice images. Returns the moved
    /// atoms, in handle order; none when neither endpoint has substituents.
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] for an invalid handle,
    /// [`PlacementError::NotDoubleBond`] for a bond of another order,
    /// [`PlacementError::RingBond`] for a bond in a ring, whose sides cannot
    /// move alone, and [`PlacementError::DegenerateGeometry`] when its
    /// endpoints coincide. The draft is unchanged on error.
    pub fn flip_double_bond(
        &mut self,
        bond: EditBondId,
    ) -> Result<Vec<EditAtomId>, PlacementError> {
        let edit = self.topology.require_bond(bond)?;
        if edit.order != BondOrder::Double {
            return Err(PlacementError::NotDoubleBond {
                bond,
                order: edit.order,
            });
        }
        let (a, b) = edit.endpoints();
        let (Some(first), Some(second)) = (self.side(a, b), self.side(b, a)) else {
            return Err(PlacementError::RingBond { bond });
        };
        let (end, other, mut moved) = if first.len() < second.len() {
            (a, b, first)
        } else {
            (b, a, second)
        };
        moved.remove(&end);
        let origin = self.canonical_point(end);
        let axis = unit(origin - self.canonical_point(other))
            .ok_or(PlacementError::DegenerateGeometry { atom: end })?;
        let moved = moved.into_iter().collect::<Vec<_>>();
        self.topology.invert_stored_stereo(Err(bond))?;
        self.half_turn(&moved, origin, axis);
        Ok(moved)
    }

    /// `start` with every atom reached from it without passing through
    /// `from`; `None` when a ring leads back to `from`.
    fn side(&self, start: EditAtomId, from: EditAtomId) -> Option<BTreeSet<EditAtomId>> {
        let mut side = BTreeSet::from([start]);
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for neighbor in self.topology.neighbors(atom).ok()? {
                if neighbor == from {
                    if atom != start {
                        return None;
                    }
                } else if side.insert(neighbor) {
                    stack.push(neighbor);
                }
            }
        }
        Some(side)
    }

    /// The position of a live atom in the canonical length unit.
    fn canonical_point(&self, atom: EditAtomId) -> Point3 {
        self.position(atom)
            .expect("live atoms have positions")
            .into_unit(CANONICAL_LENGTH_UNIT)
            .expect("positions are lengths")
            .into_value()
    }

    /// Turns `atoms` half a turn about the line through `origin` along the
    /// unit `axis`.
    fn half_turn(&mut self, atoms: &[EditAtomId], origin: Point3, axis: Vector3) {
        for &atom in atoms {
            let offset = self.canonical_point(atom) - origin;
            let turned = axis * (2.0 * offset.dot(axis)) - offset;
            self.set_position(atom, Quantity::new(origin + turned, CANONICAL_LENGTH_UNIT))
                .expect("a half turn of finite positions is finite");
        }
    }
}
