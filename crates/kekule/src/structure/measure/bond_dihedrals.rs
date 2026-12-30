use crate::molecule::{Perceived, Perception};
use std::{fmt, sync::Arc};

use crate::algorithms::{bond_reference_atoms, CipAssignmentOptions, StereoError};
use crate::diagnostics::{Capitalized, TopologyMismatch};
use crate::structure::StructureView;
use crate::topology::{AtomIndex, BondIndex, Topology};
use crate::units::Angle;

use super::{dihedral, ConnectivityCheck};
use crate::structure::CoordinateError;

/// Failure to prepare or measure a deterministic bond dihedral.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BondDihedralError {
    /// The bond is not in the topology.
    InvalidBondId(BondIndex),
    /// A prepared definition can only measure views sharing its topology
    /// layout ([`TopologyMismatch::Structure`]).
    TopologyMismatch(TopologyMismatch),
    /// Ranking the bond's neighbours to choose reference atoms failed.
    Ranking {
        /// The central bond.
        bond: BondIndex,
        /// The ranking failure.
        error: StereoError,
    },
    /// Measuring the dihedral failed; see the source.
    Measurement(CoordinateError),
}

impl fmt::Display for BondDihedralError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidBondId(bond) => write!(f, "{} is not in the topology.", Capitalized(bond)),
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::Ranking { bond, .. } => write!(
                f,
                "Cannot choose the reference atoms of the dihedral of {bond}."
            ),
            Self::Measurement(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for BondDihedralError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Ranking { error, .. } => Some(error),
            Self::Measurement(error) => error.source(),
            _ => None,
        }
    }
}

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
/// let perception = kekule::perception::Perception::of(&topology)?;
/// let definitions = topology.bond_ids()
///     .map(|bond| BondDihedral::new(topology.clone(), &perception, bond, Default::default()))
///     .collect::<Result<Vec<_>, _>>()?;
/// for definition in &definitions {
///     let angle = definition.measure(structure.as_structure_view())?;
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
    /// `options` and reading inferred hydrogens from `perception`.
    ///
    /// # Errors
    ///
    /// [`BondDihedralError::TopologyMismatch`] when `perception` describes
    /// another topology, and the other [`BondDihedralError`] cases.
    pub fn new(
        topology: impl Into<Arc<Topology>>,
        perception: &Perception,
        bond: BondIndex,
        options: CipAssignmentOptions,
    ) -> Result<Self, BondDihedralError> {
        let topology = &topology.into();
        let perceived =
            Perceived::new(topology, perception).map_err(BondDihedralError::TopologyMismatch)?;
        topology
            .bond(bond)
            .ok_or(BondDihedralError::InvalidBondId(bond))?;
        let atoms = bond_reference_atoms(perceived, bond, options).map_err(|error| {
            BondDihedralError::Ranking {
                bond,
                error: error.into(),
            }
        })?;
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
    pub fn measure(&self, view: StructureView<'_>) -> Result<Option<Angle>, BondDihedralError> {
        if !self.topology.shares_layout(view.topology()) {
            return Err(BondDihedralError::TopologyMismatch(
                TopologyMismatch::Structure,
            ));
        }
        let Some([a, b, c, d]) = self.atoms else {
            return Ok(None);
        };
        match dihedral(view, a, b, c, d, ConnectivityCheck::Unrestricted) {
            Ok(angle) => Ok(Some(angle)),
            Err(CoordinateError::DegenerateGeometry) => Ok(None),
            Err(error) => Err(BondDihedralError::Measurement(error)),
        }
    }
}

/// Selects and measures one deterministic bond dihedral using default CIP bounds.
/// See [`BondDihedral`] for reference selection and the meaning of `None`.
/// Reuse a prepared definition to avoid reranking on every trajectory frame.
pub fn bond_dihedral(
    view: StructureView<'_>,
    perception: &Perception,
    bond: BondIndex,
) -> Result<Option<Angle>, BondDihedralError> {
    BondDihedral::new(
        view.shared_topology(),
        perception,
        bond,
        CipAssignmentOptions::default(),
    )?
    .measure(view)
}

/// Lazily measures every bond in topology dense order, retaining bond identities
/// and individual errors. Bonds without a defined dihedral are not filtered out.
pub fn bond_dihedrals<'a>(
    view: StructureView<'a>,
    perception: &'a Perception,
) -> impl ExactSizeIterator<Item = (BondIndex, Result<Option<Angle>, BondDihedralError>)> + 'a {
    view.topology()
        .bond_ids()
        .map(move |bond| (bond, bond_dihedral(view, perception, bond)))
}
