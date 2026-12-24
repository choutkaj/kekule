//! Making bonded molecules whole across a periodic boundary:
//! [`Structure::make_molecules_whole`], and the plan it shares with
//! `traj::periodic`, which applies it to many frames.

use std::collections::VecDeque;

use crate::math::{Lattice, PeriodicCellError, Point3};
use crate::topology::{InstanceBondId, Topology};

use super::geometry_edit::publish;
use super::{CoordinateError, Structure};

/// The bonded molecules of one topology layout, by dense atom index, and a
/// traversal of the bonds of each.
pub(crate) struct MoleculePlan {
    /// The atoms of each molecule, in instance order.
    pub(crate) groups: Vec<Vec<usize>>,
    /// The position in [`Self::groups`] of each atom's molecule.
    pub(crate) atom_group: Vec<usize>,
    /// Parent, child, and the bond joining them, parents first.
    tree: Vec<(usize, usize, usize)>,
    bonds: Vec<(InstanceBondId, usize, usize)>,
}

impl MoleculePlan {
    pub(crate) fn new(topology: &Topology) -> Self {
        let mut adjacency = vec![Vec::new(); topology.atom_count()];
        let mut bonds = Vec::with_capacity(topology.bond_count());
        for bond in topology.bonds() {
            let id = bond.id();
            let [a, b] = bond.atoms().map(|atom| atom.index().index());
            adjacency[a].push((b, bonds.len()));
            adjacency[b].push((a, bonds.len()));
            bonds.push((id, a, b));
        }
        let mut groups = Vec::with_capacity(topology.instance_count());
        let mut atom_group = vec![0; topology.atom_count()];
        let mut tree = Vec::new();
        let mut visited = vec![false; topology.atom_count()];
        for molecule in topology.instances() {
            let atoms: Vec<_> = molecule.atoms().map(|atom| atom.index().index()).collect();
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
    /// nothing. The caller checks that the moved points are finite.
    pub(crate) fn make_whole(
        &self,
        points: &mut [Point3],
        lattice: &Lattice,
    ) -> Result<(), CoordinateError> {
        let mut atom_images = vec![[0_i64; 3]; points.len()];
        // Choose each bond image once, in its authoritative endpoint order. Tree
        // traversal may reverse a bond; reusing its image also makes ties consistent.
        let bond_images = self
            .bonds
            .iter()
            .map(|&(_, a, b)| {
                lattice
                    .nearest_image_canonical(points[b] - points[a])
                    .map(|(_, images)| images)
                    .map_err(lattice_failure)
            })
            .collect::<Result<Vec<_>, _>>()?;
        for &(parent, child, bond) in &self.tree {
            let direction = if parent == self.bonds[bond].1 { 1 } else { -1 };
            let images = bond_images[bond];
            for axis in 0..3 {
                let image = atom_images[parent][axis] + direction * images[axis];
                // Beyond 2^52 cells a coordinate cannot tell images apart.
                if image.unsigned_abs() >= 1 << 52 {
                    return Err(CoordinateError::NumericalFailure);
                }
                atom_images[child][axis] = image;
            }
        }
        for (&(bond, a, b), images) in self.bonds.iter().zip(bond_images) {
            // Check closure in integer lattice space, without a length tolerance
            // that could conceal a winding cycle in a short cell direction.
            if (0..3).any(|axis| atom_images[b][axis] - atom_images[a][axis] != images[axis]) {
                return Err(CoordinateError::InconsistentBondImages(bond));
            }
        }
        for &(_, child, _) in &self.tree {
            points[child] =
                points[child] - lattice.cartesian_canonical(atom_images[child].map(|n| n as f64));
        }
        Ok(())
    }
}

/// Canonical lengths cannot fail on units, so every failure but an exceeded
/// search is numerical.
fn lattice_failure(error: PeriodicCellError) -> CoordinateError {
    match error {
        PeriodicCellError::LimitExceeded(limit) => CoordinateError::LimitExceeded(limit),
        _ => CoordinateError::NumericalFailure,
    }
}

impl Structure {
    /// Makes each bonded molecule whole across the periodic boundary, in
    /// place.
    ///
    /// The first atom of each molecule stays where it is, and the others move
    /// by whole cell vectors to the images that make every bond shortest. All
    /// bonds, ring closures included, must agree. Molecules are neither
    /// centered nor brought closer to each other, and the topology, cell,
    /// properties, velocities, and forces are kept. A structure whose
    /// molecules are whole does not change.
    ///
    /// [`make_molecules_whole`](crate::traj::periodic::make_molecules_whole)
    /// does the same to every geometry of a set, and
    /// [`MoleculeImager`](crate::traj::periodic::MoleculeImager) to the frames
    /// of a stream.
    ///
    /// ```
    /// use kekule::math::{PeriodicCell, Point3, Vector3};
    /// use kekule::smiles;
    /// use kekule::structure::{Positions, Structure};
    /// use kekule::units::{Quantity, NANOMETER};
    ///
    /// // The C-C bond of an ethane crosses the boundary of a 1 nm cell.
    /// let points = [Point3::new(0.125, 0.0, 0.0), Point3::new(0.875, 0.0, 0.0)];
    /// let positions = Positions::new(Quantity::new(points, NANOMETER))?;
    /// let mut structure = Structure::new(smiles::to_topology("CC")?, positions)?;
    /// let lengths = Quantity::new(Vector3::new(1.0, 1.0, 1.0), NANOMETER);
    /// let cell = PeriodicCell::orthorhombic(lengths, [true; 3])?;
    /// structure.geometry_mut().set_cell(Some(cell));
    ///
    /// structure.make_molecules_whole()?;
    /// let moved = structure.positions().get(1).unwrap().value_in(NANOMETER)?;
    /// assert_eq!(moved, Point3::new(-0.125, 0.0, 0.0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`CoordinateError::MissingCell`] without a cell,
    /// [`CoordinateError::InconsistentBondImages`] when the images around a
    /// ring disagree, as in a chain bonded to its own image, and
    /// [`CoordinateError::LimitExceeded`] or
    /// [`CoordinateError::NumericalFailure`] for an ill-conditioned cell or
    /// out-of-range coordinates. On error nothing changes.
    pub fn make_molecules_whole(&mut self) -> Result<(), CoordinateError> {
        let cell = *self.cell().ok_or(CoordinateError::MissingCell)?;
        let lattice = Lattice::new(cell).map_err(lattice_failure)?;
        let mut points = self.positions().values().value().to_vec();
        MoleculePlan::new(self.topology()).make_whole(&mut points, &lattice)?;
        let moved = points
            .into_iter()
            .zip(self.positions().values().value().iter())
            .enumerate()
            .filter(|(_, (point, before))| point != *before)
            .map(|(index, (point, _))| (index, point))
            .collect::<Vec<_>>();
        publish(self, &moved)
    }
}
