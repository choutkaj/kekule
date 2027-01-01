//! The bonded molecules of a topology layout, and making them whole across a
//! periodic boundary.

use std::collections::VecDeque;

use crate::math::{Lattice, Point3};
use crate::topology::{BondIndex, Topology};

use crate::diagnostics::GeometryError;

use super::imaging::cell_error;

/// The bonded molecules of one topology layout, by dense atom index, and a
/// traversal of the bonds of each.
pub(super) struct MoleculePlan {
    /// The atoms of each molecule, in molecule order.
    pub(super) groups: Vec<Vec<usize>>,
    /// The position in [`Self::groups`] of each atom's molecule.
    pub(super) atom_group: Vec<usize>,
    /// Parent, child, and the bond joining them, parents first.
    tree: Vec<(usize, usize, usize)>,
    bonds: Vec<(BondIndex, usize, usize)>,
}

impl MoleculePlan {
    pub(super) fn new(topology: &Topology) -> Self {
        let mut adjacency = vec![Vec::new(); topology.atom_count()];
        let mut bonds = Vec::with_capacity(topology.bond_count());
        for (id, bond) in topology.bonds() {
            let (a, b) = (bond.a().index(), bond.b().index());
            adjacency[a].push((b, bonds.len()));
            adjacency[b].push((a, bonds.len()));
            bonds.push((id, a, b));
        }
        let mut groups = Vec::with_capacity(topology.molecule_count());
        let mut atom_group = vec![0; topology.atom_count()];
        let mut tree = Vec::new();
        let mut visited = vec![false; topology.atom_count()];
        for molecule in topology.molecules() {
            let atoms: Vec<_> = molecule
                .atom_indices()
                .iter()
                .map(|atom| atom.index())
                .collect();
            for &atom in &atoms {
                atom_group[atom] = groups.len();
            }
            let root = atoms[0]; // Published molecules are nonempty and connected.
            visited[root] = true;
            let mut queue = VecDeque::from([root]);
            while let Some(parent) = queue.pop_front() {
                for &(child, bond) in &adjacency[parent] {
                    if !visited[child] {
                        visited[child] = true;
                        tree.push((parent, child, bond));
                        queue.push_back(child);
                    }
                }
            }
            groups.push(atoms);
        }
        Self {
            groups,
            atom_group,
            tree,
            bonds,
        }
    }

    /// Makes every molecule of `points` whole in place. Every image is
    /// chosen and checked before any point moves, so failure changes
    /// nothing. The caller checks that the moved points are finite. Errors
    /// name `frame`.
    pub(super) fn make_whole(
        &self,
        points: &mut [Point3],
        lattice: &Lattice,
        frame: usize,
    ) -> Result<(), GeometryError> {
        let mut atom_images = vec![[0_i64; 3]; points.len()];
        // Choose each bond image once, in its authoritative endpoint order. Tree
        // traversal may reverse a bond; reusing its image also makes ties consistent.
        let bond_images = self
            .bonds
            .iter()
            .map(|&(_, a, b)| {
                lattice
                    .nearest_image(points[b] - points[a])
                    .map(|(_, images)| images)
                    .map_err(|error| cell_error(error, frame))
            })
            .collect::<Result<Vec<_>, _>>()?;
        for &(parent, child, bond) in &self.tree {
            let direction = if parent == self.bonds[bond].1 { 1 } else { -1 };
            let images = bond_images[bond];
            for axis in 0..3 {
                let image = atom_images[parent][axis] + direction * images[axis];
                // Beyond 2^52 cells a coordinate cannot tell images apart.
                if image.unsigned_abs() >= 1 << 52 {
                    return Err(GeometryError::frame_numerical_failure(frame));
                }
                atom_images[child][axis] = image;
            }
        }
        for (&(bond, a, b), images) in self.bonds.iter().zip(bond_images) {
            // Check closure in integer lattice space, without a length tolerance
            // that could conceal a winding cycle in a short cell direction.
            if (0..3).any(|axis| atom_images[b][axis] - atom_images[a][axis] != images[axis]) {
                return Err(GeometryError::inconsistent_bond_images(frame, bond));
            }
        }
        for &(_, child, _) in &self.tree {
            points[child] = points[child] - lattice.cartesian(atom_images[child].map(|n| n as f64));
        }
        Ok(())
    }
}
