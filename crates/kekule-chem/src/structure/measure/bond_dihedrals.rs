use crate::perception::{Perceived, Perception};
use std::sync::Arc;

use crate::stereo::cip::{bond_reference_atoms, CipAssignmentOptions};
use kekule_core::diagnostics::{GeometryError, GeometryErrorKind, TopologyMismatch};
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, BondIndex, Topology};
use kekule_core::units::Angle;

use kekule_core::structure::measure::{dihedral, ConnectivityCheck};

/// A deterministic reference quartet for a bond, bound to one topology layout.
///
/// For B-C, choose A among B's explicit neighbors other than C, and D among
/// C's explicit neighbors other than B. Highest CIP priority wins; complete
/// priority ties use the smallest local atom ID. B precedes C by atom ID.
/// Bond order and rotatability do not restrict this operation. References are
/// independent of coordinates and are not changed to avoid degenerate geometry.
/// Renumbering atoms can change references, so this is not a numbering-invariant
/// canonical angle. Reversing all four atoms preserves the dihedral sign.
///
/// Implicit hydrogens and phantom atoms have no stored positions and cannot be
/// references. Explicit hydrogens participate normally. When ranking is needed,
/// implicit hydrogen counts throughout the molecule must be known (from fixed
/// declarations or the valence of the supplied perception). Ranking uses
/// represented stereo and path-dependent auxiliary descriptors.
/// Unresolved auxiliary stereo and expansion limits return errors, never ID ties.
///
/// [`Self::atoms`] is `None` if an endpoint lacks an explicit reference or if
/// the selected outer atoms coincide (a three-atom closed walk). Coordinate
/// degeneracy is determined separately by [`Self::measure`].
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
    /// and [`GeometryErrorKind::Ranking`] when ranking the bond's neighbours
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

    /// Measures the fixed quartet as an angle in radians.
    /// Returns `None` for absent references, zero-length consecutive coordinate
    /// differences, or collinear defining triples. Invalid topology and numerical
    /// overflow remain errors. Periodic cells are ignored; signed angles retain
    /// the ordinary -pi/pi branch cut. No angular unwrapping is applied.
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
        match dihedral(view, a, b, c, d, ConnectivityCheck::Unrestricted) {
            Ok(angle) => Ok(Some(angle)),
            Err(error) if *error.kind() == GeometryErrorKind::DegenerateGeometry => Ok(None),
            Err(error) => Err(error),
        }
    }
}

/// Selects and measures one deterministic bond dihedral using default CIP bounds.
/// See [`BondDihedral`] for reference selection and the meaning of `None`.
/// Reuse a prepared definition to avoid reranking on every trajectory frame.
pub fn bond_dihedral<'v>(
    view: impl Into<StructureView<'v>>,
    perception: &Perception,
    bond: BondIndex,
) -> Result<Option<Angle>, GeometryError> {
    let view = view.into();
    BondDihedral::new(view.shared_topology(), perception, bond)?.measure(view)
}

/// Lazily measures every bond in topology dense order, retaining bond identities
/// and individual errors. Bonds without a defined dihedral are not filtered out.
pub fn bond_dihedrals<'a>(
    view: StructureView<'a>,
    perception: &'a Perception,
) -> impl ExactSizeIterator<Item = (BondIndex, Result<Option<Angle>, GeometryError>)> + 'a {
    view.topology()
        .bond_indices()
        .map(move |bond| (bond, bond_dihedral(view, perception, bond)))
}
