use crate::perception::{Perceived, Perception};
use std::sync::Arc;

use crate::stereo::cip::{bond_reference_atoms, CipAssignmentOptions};
use kekule_core::diagnostics::{GeometryError, GeometryErrorKind, TopologyMismatch};
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_core::units::Angle;

use kekule_core::structure::measure::dihedral;

/// The four atoms that define the dihedral about one bond, chosen once and
/// measured in any structure of the same topology layout.
///
/// For the dihedral A-B-C-D about the bond B-C, A is the neighbor of B and D
/// the neighbor of C with the highest CIP priority, and the lowest atom index
/// among equals. B is the end with the lower index. Any bond qualifies,
/// whatever its order. Because ties go by index, renumbering the atoms can
/// change the quartet.
///
/// Only explicit atoms are chosen, since implicit hydrogens have no position.
/// Ranking needs every implicit hydrogen count of the molecule, fixed or from
/// the valence of the perception. A ranking that cannot be completed is an
/// error, not a tie.
///
/// [`Self::atoms`] is `None` when an end has no other explicit neighbor, or
/// when A and D are the same atom, as in a three-membered ring.
///
/// Prepare once, then measure structures, geometries, or trajectory frames
/// sharing this topology:
/// ```
/// use kekule::structure::{measure::BondDihedral, Structure};
/// # fn example(structure: &Structure) -> Result<(), Box<dyn std::error::Error>> {
/// let topology = structure.shared_topology();
/// let perception = kekule::perception::Perception::perceive(&topology)?;
/// let definitions = topology.bond_indices()
///     .map(|bond| BondDihedral::new(topology.clone(), &perception, bond))
///     .collect::<Result<Vec<_>, _>>()?;
/// for definition in &definitions {
///     let angle = definition.measure(structure)?;
///     // `angle` is None when this bond has no defined dihedral in this frame.
/// }
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone)]
pub struct BondDihedral {
    topology: Arc<Topology>,
    bond: BondIndex,
    atoms: Option<[AtomIndex; 4]>,
}

impl BondDihedral {
    /// Prepares references, ranking ligands within the CIP expansion bounds of
    /// the options and reading inferred hydrogens from `perception`.
    ///
    /// Uses the default options; [`Self::new_with`] takes others.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind [`GeometryErrorKind::TopologyMismatch`]
    /// when `perception` describes another topology,
    /// [`GeometryErrorKind::MissingBond`] when `bond` is not in the topology,
    /// and [`GeometryErrorKind::Ranking`] when ranking the bond's neighbors
    /// fails.
    pub fn new(
        topology: impl Into<Arc<Topology>>,
        perception: &Perception,
        bond: BondIndex,
    ) -> Result<Self, GeometryError> {
        Self::new_with(topology, perception, bond, &Default::default())
    }

    /// [`Self::new`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::new`].
    pub fn new_with(
        topology: impl Into<Arc<Topology>>,
        perception: &Perception,
        bond: BondIndex,
        options: &CipAssignmentOptions,
    ) -> Result<Self, GeometryError> {
        let options = *options;
        let topology = &topology.into();
        let perceived =
            Perceived::new(topology, perception).map_err(GeometryError::topology_mismatch)?;
        topology
            .bond(bond)
            .ok_or_else(|| GeometryError::missing_bond(bond))?;
        let atoms = bond_reference_atoms(perceived, bond, options)
            .map_err(|error| GeometryError::ranking(bond, error.into_stereo()))?;
        Ok(Self {
            topology: Arc::clone(topology),
            bond,
            atoms,
        })
    }

    /// The bond whose dihedral this definition measures.
    pub fn bond(&self) -> BondIndex {
        self.bond
    }

    /// Selected A-B-C-D atoms, independent of the geometry of any frame.
    pub fn atoms(&self) -> Option<[AtomIndex; 4]> {
        self.atoms
    }

    /// Measures the fixed quartet as an angle in radians. Returns `None` for
    /// absent references, zero-length consecutive coordinate differences, or
    /// collinear defining triples. Invalid topology and numerical overflow
    /// remain errors. Periodic cells are ignored; signed angles retain the
    /// ordinary -pi/pi branch cut. No angular unwrapping is applied.
    pub fn measure<'v>(
        &self,
        view: impl Into<StructureView<'v>>,
    ) -> Result<Option<Angle>, GeometryError> {
        let view = view.into();
        if !self.topology.shares_layout(view.topology()) {
            return Err(GeometryError::topology_mismatch(
                TopologyMismatch::Structure,
            ));
        }
        let Some([a, b, c, d]) = self.atoms else {
            return Ok(None);
        };
        match dihedral(view, a, b, c, d) {
            Ok(angle) => Ok(Some(angle)),
            Err(error) if *error.kind() == GeometryErrorKind::DegenerateGeometry => Ok(None),
            Err(error) => Err(error),
        }
    }
}

/// The dihedral about one bond, or `None` when it has none. [`BondDihedral`]
/// states how the four atoms are chosen; prepare one to measure many frames
/// without ranking again.
///
/// # Errors
///
/// Those of [`BondDihedral::new`] and [`BondDihedral::measure`].
pub fn bond_dihedral<'v>(
    view: impl Into<StructureView<'v>>,
    perception: &Perception,
    bond: BondIndex,
) -> Result<Option<Angle>, GeometryError> {
    let view = view.into();
    BondDihedral::new(view.shared_topology(), perception, bond)?.measure(view)
}

/// The [`bond_dihedral`] of every bond, in bond order, each measured when the
/// iterator reaches it.
pub fn bond_dihedrals<'a>(
    view: StructureView<'a>,
    perception: &'a Perception,
) -> impl ExactSizeIterator<Item = (BondIndex, Result<Option<Angle>, GeometryError>)> + 'a {
    view.topology()
        .bond_indices()
        .map(move |bond| (bond, bond_dihedral(view, perception, bond)))
}
