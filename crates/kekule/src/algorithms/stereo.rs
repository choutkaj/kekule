use crate::diagnostics::{Capitalized, Countable, LengthMismatch};
use crate::io::AtomPositionSource;
use crate::math::{Point3, Vector3};
use crate::molecule::*;
use crate::structure::Positions;
use std::fmt;

mod axis_geometry;
pub(crate) use axis_geometry::atom_is_atropisomeric_sp2_endpoint;
pub(crate) use edits::{stereo_standing, traded_carrier, Standing};
mod edits;
mod eligibility;
mod nitrogen;
mod perception;
mod stated;
mod symmetry;
use eligibility::{
    has_repeated_terminal_ligands, tetrahedral_carriers, unclassified_tetrahedral_geometry,
};
use perception::prepared;
pub use perception::{
    cleanup_stereo, detect_stereo_candidates, StereoCleanupReport, StereoSearchError,
    StereoSearchOptions,
};
pub use stated::{state_coordinate_stereo, CoordinateStereoStatement};

struct MoleculePositions<'a> {
    atom_to_dense: Vec<Option<usize>>,
    positions: &'a Positions,
}

impl<'a> MoleculePositions<'a> {
    fn new(molecule: &Molecule, positions: &'a Positions) -> Self {
        debug_assert_eq!(molecule.atom_count(), positions.len());
        let capacity = molecule
            .atom_ids()
            .map(AtomId::index)
            .max()
            .map_or(0, |index| index + 1);
        let mut atom_to_dense = vec![None; capacity];
        for (dense_index, atom) in molecule.atom_ids().enumerate() {
            atom_to_dense[atom.index()] = Some(dense_index);
        }
        Self {
            atom_to_dense,
            positions,
        }
    }
}

impl AtomPositionSource for MoleculePositions<'_> {
    fn position_value(&self, atom: AtomId) -> Option<Point3> {
        let index = self.atom_to_dense.get(atom.index()).copied().flatten()?;
        self.positions.get(index).map(|point| point.into_value())
    }
}

/// Options for read-only coordinate-derived stereo inference.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CoordinateStereoOptions {
    infer_axes: bool,
    perception: StereoSearchOptions,
}

impl CoordinateStereoOptions {
    /// Infer the conservative coordinate-axis subset in addition to
    /// tetrahedral and double-bond stereo.
    pub const fn infer_axes(&self) -> bool {
        self.infer_axes
    }

    /// Sets [`Self::infer_axes`].
    #[must_use]
    pub const fn with_infer_axes(mut self, infer_axes: bool) -> Self {
        self.infer_axes = infer_axes;
        self
    }

    /// Bounds for chemical candidate perception before coordinate inference.
    pub const fn perception(&self) -> StereoSearchOptions {
        self.perception
    }

    /// Sets [`Self::perception`].
    #[must_use]
    pub const fn with_perception(mut self, perception: StereoSearchOptions) -> Self {
        self.perception = perception;
        self
    }
}

/// Coordinate-derived stereo for the foci the molecule leaves unasserted, and
/// the asserted stereo the coordinates contradict.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoResult {
    pub(crate) elements: Vec<StereoElement>,
    pub(crate) disagreements: Vec<StereoElementId>,
}

impl CoordinateStereoResult {
    /// New elements for stereocenters, double bonds, and (when enabled) axes
    /// without a stereo element, ready to materialize.
    pub fn elements(&self) -> &[StereoElement] {
        &self.elements
    }

    /// Existing specified elements whose configuration is the opposite of the
    /// one their carriers have in the coordinates, in element order. Unknown
    /// configurations and degenerate or flat geometry are never contradictions.
    pub fn disagreements(&self) -> &[StereoElementId] {
        &self.disagreements
    }
}

/// Stereo elements created by an explicit coordinate-stereo materialization.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoMaterializationReport {
    pub(crate) created_elements: Vec<StereoElementId>,
    pub(crate) disagreements: Vec<StereoElementId>,
}

impl CoordinateStereoMaterializationReport {
    /// The stereo elements added to the editor, in creation order.
    pub fn created_elements(&self) -> &[StereoElementId] {
        &self.created_elements
    }

    /// Existing elements the coordinates contradict; materialization leaves
    /// them unchanged. See [`CoordinateStereoResult::disagreements`].
    pub fn disagreements(&self) -> &[StereoElementId] {
        &self.disagreements
    }
}

/// A stereogenic site found by [`detect_stereo_candidates`], with the
/// carriers a stereo element at that site would use.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StereoCandidate {
    /// A tetrahedral stereocenter.
    Tetrahedral {
        /// The center atom.
        center: AtomId,
        /// The center's ligand carriers, including implicit hydrogens and
        /// lone pairs.
        carriers: Vec<StereoCarrier>,
    },
    /// A stereogenic double bond.
    DoubleBond {
        /// The double bond.
        bond: BondId,
        /// The bond's first endpoint.
        left: AtomId,
        /// The bond's second endpoint.
        right: AtomId,
        /// One or two carriers on `left`, excluding `right`.
        left_carriers: Vec<StereoCarrier>,
        /// One or two carriers on `right`, excluding `left`.
        right_carriers: Vec<StereoCarrier>,
    },
}

/// One way represented stereo is inconsistent with the graph or with the
/// other stereo assertions.
///
/// Elements and groups are named by ID; an element or group being added is
/// named by the ID it would receive.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StereoViolation {
    /// Two elements assert the same focus.
    DuplicateStereoFocus {
        /// The later element.
        element: StereoElementId,
        /// The element that already asserts the focus.
        previous: StereoElementId,
    },
    /// The element references an atom that does not exist.
    MissingStereoAtom {
        /// The element.
        element: StereoElementId,
        /// The missing atom.
        atom: AtomId,
    },
    /// The element references a bond that does not exist.
    MissingStereoBond {
        /// The element.
        element: StereoElementId,
        /// The missing bond.
        bond: BondId,
    },
    /// A tetrahedral center does not have four carriers.
    InvalidTetrahedralCarrierCount {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomId,
        /// The number of carriers.
        carrier_count: usize,
    },
    /// A tetrahedral carrier appears twice.
    DuplicateTetrahedralCarrier {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomId,
        /// The repeated carrier.
        carrier: StereoCarrier,
    },
    /// A neighbor of a tetrahedral center is not one of its carriers.
    UnrepresentedTetrahedralNeighbor {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomId,
        /// The missing neighbor.
        neighbor: AtomId,
    },
    /// A tetrahedral atom carrier is not bonded to the center.
    TetrahedralCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// A double-bond focus is not a double bond.
    InvalidDoubleBondOrder {
        /// The element.
        element: StereoElementId,
        /// The focus bond.
        bond: BondId,
        /// Its order.
        order: BondOrder,
    },
    /// The stated endpoints are not the endpoints of the focus bond.
    DoubleBondFocusMismatch {
        /// The element.
        element: StereoElementId,
        /// The focus bond.
        bond: BondId,
        /// The stated left endpoint.
        left: AtomId,
        /// The stated right endpoint.
        right: AtomId,
    },
    /// A double-bond carrier is the other endpoint of the focus.
    DoubleBondCarrierIsFocusAtom {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomId,
        /// The carrier.
        carrier: AtomId,
    },
    /// A double-bond atom carrier is not bonded to its endpoint.
    DoubleBondCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// The element's implicit-hydrogen carriers on `atom` disagree with the
    /// atom's fixed implicit hydrogen count: a stereo center has exactly one
    /// implicit-hydrogen carrier per fixed implicit hydrogen, and a
    /// double-bond endpoint names one only when it has a fixed implicit
    /// hydrogen.
    ImplicitHydrogenCarrierMismatch {
        /// The element.
        element: StereoElementId,
        /// The center or endpoint.
        atom: AtomId,
        /// The atom's implicit hydrogen count: fixed, or inferred from the
        /// graph.
        implicit_hydrogens: u8,
    },
    /// A double-bond carrier is neither an atom nor an implicit hydrogen.
    UnsupportedDoubleBondCarrier {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// A double-bond endpoint has more than two substituents.
    DoubleBondEndpointOvercoordinated {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomId,
        /// Its substituents, excluding the other endpoint.
        substituent_count: usize,
    },
    /// An axis carrier is an endpoint of the axis.
    AxisCarrierIsFocusAtom {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondId,
        /// The carrier.
        carrier: AtomId,
    },
    /// An axis carrier is not bonded to exactly one axis endpoint.
    AxisCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// An axis carrier is not an explicit atom.
    UnsupportedAxisCarrier {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// The axis carriers do not sit one at each endpoint.
    AxisCarrierEndpointMismatch {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondId,
    },
    /// An axis endpoint has more than two substituents.
    AxisEndpointOvercoordinated {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomId,
        /// Its substituents, excluding the other endpoint.
        substituent_count: usize,
    },
    /// Group membership was set on an element directly; it changes only
    /// through stereo-group operations.
    GroupMembershipOutsideGroupEdit {
        /// The element.
        element: StereoElementId,
    },
    /// The element names a group that does not exist.
    MissingStereoGroup {
        /// The element.
        element: StereoElementId,
        /// The missing group.
        group: StereoGroupId,
    },
    /// The group has no members.
    EmptyStereoGroup {
        /// The group.
        group: StereoGroupId,
    },
    /// The group lists an element twice.
    DuplicateStereoGroupMember {
        /// The group.
        group: StereoGroupId,
        /// The repeated member.
        element: StereoElementId,
    },
    /// The group lists an element that does not exist.
    MissingStereoGroupMember {
        /// The group.
        group: StereoGroupId,
        /// The missing member.
        element: StereoElementId,
    },
    /// A group and an element disagree about the element's membership.
    InconsistentStereoGroupMembership {
        /// The group.
        group: StereoGroupId,
        /// The element.
        element: StereoElementId,
    },
    /// The element already belongs to another group.
    StereoElementAlreadyGrouped {
        /// The element.
        element: StereoElementId,
        /// The group it belongs to.
        group: StereoGroupId,
    },
    /// Splitting the molecule would separate the members of a correlated
    /// (non-absolute) group across molecules.
    SplitCorrelatedStereoGroup {
        /// The group.
        group: StereoGroupId,
    },
}

impl fmt::Display for StereoViolation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateStereoFocus { element, previous } => write!(
                f,
                "{} and {previous} describe the same focus.",
                Capitalized(element)
            ),
            Self::MissingStereoAtom { element, atom } => {
                write!(f, "{} names a missing {atom}.", Capitalized(element))
            }
            Self::MissingStereoBond { element, bond } => {
                write!(f, "{} names a missing {bond}.", Capitalized(element))
            }
            Self::InvalidTetrahedralCarrierCount {
                element,
                center,
                carrier_count,
            } => write!(
                f,
                "{} at {center} has {carrier_count} carriers. A tetrahedral center needs four.",
                Capitalized(element)
            ),
            Self::DuplicateTetrahedralCarrier {
                element,
                center,
                carrier,
            } => write!(
                f,
                "{} at {center} lists {carrier} twice.",
                Capitalized(element)
            ),
            Self::UnrepresentedTetrahedralNeighbor {
                element,
                center,
                neighbor,
            } => write!(
                f,
                "{} at {center} omits its bonded neighbor {neighbor}.",
                Capitalized(element)
            ),
            Self::TetrahedralCarrierNotAdjacent {
                element,
                center,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not bonded to {center}.",
                Capitalized(element)
            ),
            Self::InvalidDoubleBondOrder {
                element,
                bond,
                order,
            } => write!(
                f,
                "The focus {bond} of {element} is a {order} bond, not a double bond."
            ),
            Self::DoubleBondFocusMismatch {
                element,
                bond,
                left,
                right,
            } => write!(
                f,
                "The endpoints {left} and {right} of {element} are not the atoms of {bond}."
            ),
            Self::DoubleBondCarrierIsFocusAtom {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier of {endpoint}. It is the other endpoint of the double bond.",
                Capitalized(element)
            ),
            Self::DoubleBondCarrierNotAdjacent {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not bonded to {endpoint}.",
                Capitalized(element)
            ),
            Self::ImplicitHydrogenCarrierMismatch {
                element,
                atom,
                implicit_hydrogens,
            } => write!(
                f,
                "The implicit hydrogen carriers of {element} on {atom} do not match its {implicit_hydrogens} implicit hydrogens."
            ),
            Self::UnsupportedDoubleBondCarrier {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} cannot use {carrier} as a carrier of {endpoint}. Double-bond carriers are atoms or implicit hydrogens.",
                Capitalized(element)
            ),
            Self::DoubleBondEndpointOvercoordinated {
                element,
                endpoint,
                substituent_count,
            } => write!(
                f,
                "The endpoint {endpoint} of {element} has {substituent_count} substituents. A double-bond endpoint has at most two."
            ),
            Self::AxisCarrierIsFocusAtom {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is an endpoint of the axis {axis}.",
                Capitalized(element)
            ),
            Self::AxisCarrierNotAdjacent {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not bonded to exactly one endpoint of the axis {axis}.",
                Capitalized(element)
            ),
            Self::UnsupportedAxisCarrier {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "{} cannot use {carrier} as a carrier of the axis {axis}. Axis carriers are atoms.",
                Capitalized(element)
            ),
            Self::AxisCarrierEndpointMismatch { element, axis } => write!(
                f,
                "The carriers of {element} are not one at each endpoint of the axis {axis}."
            ),
            Self::AxisEndpointOvercoordinated {
                element,
                endpoint,
                substituent_count,
            } => write!(
                f,
                "The axis endpoint {endpoint} of {element} has {substituent_count} substituents. An axis endpoint has at most two."
            ),
            Self::GroupMembershipOutsideGroupEdit { element } => write!(
                f,
                "The stereo group of {element} changed outside a stereo group edit."
            ),
            Self::MissingStereoGroup { element, group } => {
                write!(f, "{} names a missing {group}.", Capitalized(element))
            }
            Self::EmptyStereoGroup { group } => {
                write!(f, "{} has no members.", Capitalized(group))
            }
            Self::DuplicateStereoGroupMember { group, element } => {
                write!(f, "{} lists {element} twice.", Capitalized(group))
            }
            Self::MissingStereoGroupMember { group, element } => {
                write!(f, "{} lists a missing {element}.", Capitalized(group))
            }
            Self::InconsistentStereoGroupMembership { group, element } => write!(
                f,
                "{} and {element} disagree about membership.",
                Capitalized(group)
            ),
            Self::StereoElementAlreadyGrouped { element, group } => write!(
                f,
                "{} already belongs to {group}.",
                Capitalized(element)
            ),
            Self::SplitCorrelatedStereoGroup { group } => write!(
                f,
                "Splitting the molecule would separate the members of {group}."
            ),
        }
    }
}

/// The molecule's represented stereo elements and groups are inconsistent.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoValidationError {
    /// Every violation found.
    pub violations: Vec<StereoViolation>,
}

/// Writes the first violation; [`Self::violations`] holds them all.
impl fmt::Display for StereoValidationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.violations.first() {
            None => formatter.write_str("The represented stereo is invalid."),
            Some(issue) => write!(formatter, "{issue}"),
        }
    }
}

impl std::error::Error for StereoValidationError {}

/// Failure while inferring or explicitly materializing coordinate stereo.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum CoordinateStereoError {
    /// Stereo candidate detection failed; see the source.
    Perception(StereoSearchError),
    /// `positions` does not hold one position per atom.
    PositionCountMismatch(LengthMismatch),
    /// Represented stereo fails validation before or after materialization;
    /// see the source.
    InvalidStereo(StereoValidationError),
    /// Adding an inferred stereo element to the editor failed; see the source.
    CouldNotCreateElement(MoleculeError),
}

impl fmt::Display for CoordinateStereoError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Perception(_) => {
                formatter.write_str("Cannot find the stereo elements of the molecule.")
            }
            Self::PositionCountMismatch(error) => error.fmt(formatter),
            Self::InvalidStereo(_) => formatter.write_str("The represented stereo is invalid."),
            Self::CouldNotCreateElement(_) => {
                formatter.write_str("Cannot add a stereo element perceived from coordinates.")
            }
        }
    }
}

impl std::error::Error for CoordinateStereoError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception(error) => Some(error),
            Self::PositionCountMismatch { .. } => None,
            Self::InvalidStereo(error) => Some(error),
            Self::CouldNotCreateElement(error) => Some(error),
        }
    }
}

impl From<StereoValidationError> for CoordinateStereoError {
    fn from(error: StereoValidationError) -> Self {
        Self::InvalidStereo(error)
    }
}

/// Infers coordinate-derived stereo without changing the molecule.
///
/// Only foci without a stereo element are inferred: an asserted center,
/// double bond, or axis keeps its element, including an explicitly unknown
/// configuration, so the result can be materialized as is. Asserted
/// configurations the coordinates contradict are reported in
/// [`CoordinateStereoResult::disagreements`] rather than overridden.
///
/// `options` selects whether axes are inferred. Asserted axes are compared
/// with the coordinates whether or not axis inference is enabled.
///
/// `positions` must be dense and follow the molecule's atom iteration order.
///
/// # Errors
///
/// - [`CoordinateStereoError::PositionCountMismatch`] when `positions` does
///   not hold one position per atom.
/// - [`CoordinateStereoError::InvalidStereo`] when represented stereo fails
///   stereo validation.
/// - [`CoordinateStereoError::Perception`] when perceiving a temporary copy or
///   detecting candidates fails; see [`detect_stereo_candidates`].
pub fn infer_coordinate_stereo(
    mol: &Molecule,
    positions: &Positions,
    options: CoordinateStereoOptions,
) -> Result<CoordinateStereoResult, CoordinateStereoError> {
    if positions.len() != mol.atom_count() {
        return Err(CoordinateStereoError::PositionCountMismatch(
            LengthMismatch::new(Countable::Position, mol.atom_count(), positions.len()),
        ));
    }
    crate::molecule::validate_represented_stereo(mol)?;
    let perceived = perception::prepared(mol).map_err(CoordinateStereoError::Perception)?;
    let mol = perceived.as_ref();
    let candidates = detect_stereo_candidates(mol, options.perception)
        .map_err(CoordinateStereoError::Perception)?;
    let source = MoleculePositions::new(mol, positions);
    let disagreements = mol
        .stereo_elements()
        .filter(|(_, element)| coordinates_contradict(mol, &source, &element.kind))
        .map(|(id, _)| id)
        .collect();
    Ok(CoordinateStereoResult {
        elements: infer_coordinate_stereo_elements(mol, &source, options.infer_axes, &candidates),
        disagreements,
    })
}

/// Materializes inferred coordinate stereo as represented chemistry.
///
/// Adds elements only for unasserted foci; asserted stereo, including
/// configurations the coordinates contradict, is left unchanged and the
/// contradictions are reported. See [`infer_coordinate_stereo`].
///
/// `options` selects whether axes are inferred, as for
/// [`infer_coordinate_stereo`].
///
/// `positions` must be dense and follow the edited molecule's atom iteration
/// order. The operation is transactional: on failure the editor is unchanged.
///
/// # Errors
///
/// The errors of [`infer_coordinate_stereo`];
/// [`CoordinateStereoError::CouldNotCreateElement`] when the editor rejects an
/// inferred element; and [`CoordinateStereoError::InvalidStereo`] when the
/// result fails stereo validation.
pub fn materialize_coordinate_stereo(
    editor: &mut MoleculeEditor,
    positions: &Positions,
    options: CoordinateStereoOptions,
) -> Result<CoordinateStereoMaterializationReport, CoordinateStereoError> {
    let (snapshot, compaction) = editor.snapshot();
    let inferred = infer_coordinate_stereo(&snapshot, positions, options)?;
    let mut staged = editor.clone();
    let mut created_elements = Vec::with_capacity(inferred.elements.len());
    for mut element in inferred.elements {
        compaction.restore_draft_references(&mut element);
        let id = staged
            .add_stereo_element(element)
            .map_err(CoordinateStereoError::CouldNotCreateElement)?;
        created_elements.push(id);
    }
    crate::molecule::validate_represented_stereo(staged.graph())?;
    *editor = staged;
    Ok(CoordinateStereoMaterializationReport {
        created_elements,
        disagreements: inferred
            .disagreements
            .into_iter()
            .map(|id| compaction.draft_stereo_element(id))
            .collect(),
    })
}

fn tetrahedral_candidates(mol: &Molecule) -> Vec<StereoCandidate> {
    let mut candidates = Vec::new();
    for center in mol.atom_ids() {
        let Some(atom_carriers) = tetrahedral_carriers(mol, center) else {
            continue;
        };
        if has_repeated_terminal_ligands(mol, center, &atom_carriers) {
            continue;
        }
        candidates.push(StereoCandidate::Tetrahedral {
            center,
            carriers: atom_carriers,
        });
    }
    candidates
}

fn double_bond_candidates(mol: &Molecule) -> Vec<StereoCandidate> {
    let mut candidates = Vec::new();
    for (bond_id, bond) in mol.bonds() {
        if !double_bond_geometry_is_supported(mol, bond_id, bond)
            || mol
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id))
                == Some(true)
        {
            continue;
        }
        let left = bond.a();
        let right = bond.b();
        let left_carriers = double_bond_endpoint_carriers(mol, left, right, bond_id);
        let right_carriers = double_bond_endpoint_carriers(mol, right, left, bond_id);
        if (1..=2).contains(&left_carriers.len())
            && (1..=2).contains(&right_carriers.len())
            && !has_repeated_terminal_ligands(mol, left, &left_carriers)
            && !has_repeated_terminal_ligands(mol, right, &right_carriers)
        {
            candidates.push(StereoCandidate::DoubleBond {
                bond: bond_id,
                left,
                right,
                left_carriers,
                right_carriers,
            });
        }
    }
    candidates
}

/// Double bonds that are stereo candidates before graph-symmetry analysis:
/// supported geometry, not aromatic, and one or two carriers at each endpoint,
/// neither endpoint bearing two identical terminal ligands. Unlike the full
/// candidate set, this does not depend on the molecule's stereo elements.
pub(crate) fn locally_eligible_double_bonds(
    mol: &Molecule,
) -> Result<std::collections::BTreeSet<BondId>, StereoSearchError> {
    let perceived = prepared(mol)?;
    Ok(double_bond_candidates(&perceived)
        .into_iter()
        .filter_map(|candidate| match candidate {
            StereoCandidate::DoubleBond { bond, .. } => Some(bond),
            StereoCandidate::Tetrahedral { .. } => None,
        })
        .collect())
}

/// Shared represented-graph geometry bounds for source decoding and perception.
/// Ring size is graph-theoretic and independent of the selected ring basis.
/// A heteroatom endpoint does not by itself exclude cis/trans stereochemistry.
pub(crate) fn double_bond_geometry_is_supported<L: SlotLiveness>(
    mol: &Graph<L>,
    bond_id: BondId,
    bond: &Bond,
) -> bool {
    bond.order == BondOrder::Double
        && [bond.a(), bond.b()].into_iter().all(|endpoint| {
            mol.neighbors(endpoint)
                .map(|neighbors| neighbors.count() <= 3)
                .unwrap_or(false)
        })
        && !super::rings::bond_in_ring_smaller_than(mol, bond_id, 8)
}

pub(crate) fn double_bond_endpoint_carriers(
    mol: &Molecule,
    endpoint: AtomId,
    other_endpoint: AtomId,
    focus_bond: BondId,
) -> Vec<StereoCarrier> {
    let mut carriers = Vec::new();
    if let Some(incident) = mol.incident_bonds(endpoint) {
        for (bond_id, bond) in incident {
            if bond_id == focus_bond || bond.order != BondOrder::Single {
                continue;
            }
            let other = bond.other_atom(endpoint);
            if other != other_endpoint {
                carriers.push(StereoCarrier::Atom(other));
            }
        }
    }
    carriers.sort_by_key(|carrier| carrier.canonical_order_key());
    if atom_hydrogen_count(mol, endpoint) == 1 {
        carriers.push(StereoCarrier::ImplicitHydrogen);
    }
    carriers
}

pub(crate) fn atom_axis_carriers<L: SlotLiveness>(
    mol: &Graph<L>,
    endpoint: AtomId,
    axis: BondId,
) -> Option<Vec<AtomId>> {
    let mut carriers = Vec::new();
    for (bond_id, bond) in mol.incident_bonds(endpoint)? {
        if bond_id != axis {
            carriers.push(bond.other_atom(endpoint));
        }
    }
    carriers.sort();
    Some(carriers)
}

fn infer_coordinate_stereo_elements(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    infer_axes: bool,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    assigned.extend(infer_coordinate_tetrahedral(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_double_bonds(mol, coordinates, candidates));
    if infer_axes {
        assigned.extend(infer_coordinate_axes(mol, coordinates));
    }
    assigned
}

fn infer_coordinate_tetrahedral(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates.iter().cloned() {
        let StereoCandidate::Tetrahedral { center, carriers } = candidate else {
            continue;
        };
        if has_tetrahedral_stereo(mol, center) {
            continue;
        }
        let Some(orientation) = tetrahedral_orientation_at(coordinates, center, &carriers) else {
            continue;
        };
        assigned.push(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: carriers
                    .try_into()
                    .expect("tetrahedral candidates have four carriers"),
                orientation: Some(orientation),
            },
        )));
    }
    assigned
}

fn infer_coordinate_double_bonds(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates.iter().cloned() {
        let StereoCandidate::DoubleBond {
            bond,
            left,
            right,
            left_carriers,
            right_carriers,
        } = candidate
        else {
            continue;
        };
        if has_double_bond_stereo(mol, bond) {
            continue;
        }
        let Some(left_carrier) = first_atom_carrier(&left_carriers) else {
            continue;
        };
        let Some(right_carrier) = first_atom_carrier(&right_carriers) else {
            continue;
        };
        let Some(points) =
            double_bond_points(coordinates, left, right, left_carrier, right_carrier)
        else {
            continue;
        };
        let Some(orientation) = double_bond_orientation_from_points(points) else {
            continue;
        };
        assigned.push(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond,
                left,
                right,
                left_carrier: StereoCarrier::Atom(left_carrier),
                right_carrier: StereoCarrier::Atom(right_carrier),
                orientation: Some(orientation),
            },
        )));
    }
    assigned
}

fn infer_coordinate_axes(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for (axis, bond) in mol.bonds() {
        if bond.order != BondOrder::Single || has_axis_stereo(mol, axis) {
            continue;
        }
        let (left, right) = bond.endpoints();
        if !atom_is_atropisomeric_sp2_endpoint(mol, left, atom_hydrogen_count(mol, left))
            || !atom_is_atropisomeric_sp2_endpoint(mol, right, atom_hydrogen_count(mol, right))
        {
            continue;
        }
        let Some(left_carriers) = atom_axis_carriers(mol, left, axis) else {
            continue;
        };
        let Some(right_carriers) = atom_axis_carriers(mol, right, axis) else {
            continue;
        };
        if left_carriers.len() != 2 || right_carriers.len() != 2 {
            continue;
        }
        let left_reference = left_carriers[0];
        let right_reference = right_carriers[0];
        let Some(orientation) = axis_orientation_from_3d_coordinates(
            coordinates,
            bond,
            left_reference,
            right_reference,
        ) else {
            continue;
        };
        assigned.push(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [
                StereoCarrier::Atom(left_reference),
                StereoCarrier::Atom(right_reference),
            ],
            orientation: Some(orientation),
        })));
    }
    assigned
}

/// Whether the coordinates give an asserted configuration's own carriers the
/// opposite configuration. Unknown configurations and degenerate geometry are
/// not contradictions.
pub(crate) fn coordinates_contradict(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    kind: &StereoElementKind,
) -> bool {
    match kind {
        StereoElementKind::Tetrahedral(stereo) => stereo
            .orientation
            .zip(tetrahedral_orientation_at(
                coordinates,
                stereo.center,
                &stereo.carriers,
            ))
            .is_some_and(|(asserted, observed)| asserted != observed),
        StereoElementKind::DoubleBond(stereo) => stereo
            .orientation
            .zip(double_bond_orientation_at(mol, coordinates, stereo))
            .is_some_and(|(asserted, observed)| asserted != observed),
        StereoElementKind::Axis(stereo) => stereo
            .orientation
            .zip(axis_orientation_at(mol, coordinates, stereo))
            .is_some_and(|(asserted, observed)| asserted != observed),
    }
}

/// The configuration of four tetrahedral carriers in `coordinates`.
pub(crate) fn tetrahedral_orientation_at(
    coordinates: &dyn AtomPositionSource,
    center: AtomId,
    carriers: &[StereoCarrier],
) -> Option<TetrahedralOrientation> {
    let center_point = coordinates.position_value(center)?;
    // For three explicit ligands, using the center as the fourth point
    // has the same determinant sign as a virtual ligand opposite their
    // vector sum. No hydrogen coordinate needs to be guessed or stored.
    let point = |carrier: &StereoCarrier| match carrier {
        StereoCarrier::Atom(atom) => coordinates.position_value(*atom),
        StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => Some(center_point),
    };
    let [first, second, third, fourth] = carriers else {
        return None;
    };
    tetrahedral_orientation_from_points([
        center_point,
        point(first)?,
        point(second)?,
        point(third)?,
        point(fourth)?,
    ])
}

/// The configuration of a double bond's carriers in `coordinates`. An
/// implicit-hydrogen carrier is located through the endpoint's one explicit
/// substituent, which lies on the opposite side.
fn double_bond_orientation_at(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    stereo: &DoubleBondStereo,
) -> Option<DoubleBondOrientation> {
    let reference = |endpoint: AtomId, other: AtomId, carrier: StereoCarrier| match carrier {
        StereoCarrier::Atom(atom) => Some((atom, false)),
        StereoCarrier::ImplicitHydrogen => {
            let mut substituents = mol
                .neighbors(endpoint)?
                .filter(|neighbor| *neighbor != other);
            let substituent = substituents.next()?;
            substituents.next().is_none().then_some((substituent, true))
        }
        StereoCarrier::ImplicitLonePair => None,
    };
    let (left, left_inverted) = reference(stereo.left, stereo.right, stereo.left_carrier)?;
    let (right, right_inverted) = reference(stereo.right, stereo.left, stereo.right_carrier)?;
    let orientation = double_bond_orientation_from_points(double_bond_points(
        coordinates,
        stereo.left,
        stereo.right,
        left,
        right,
    )?)?;
    Some(if left_inverted != right_inverted {
        orientation.inverted()
    } else {
        orientation
    })
}

/// The configuration of an axis's two atom carriers in `coordinates`. The
/// handedness is unchanged when both endpoint roles swap, so it does not depend
/// on which endpoint the first carrier is attached to.
fn axis_orientation_at(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    stereo: &AxisStereo,
) -> Option<AxisOrientation> {
    let [StereoCarrier::Atom(first), StereoCarrier::Atom(second)] = stereo.carriers[..] else {
        return None;
    };
    let bond = mol.bond(stereo.axis)?;
    let (start, _) = bond.endpoints();
    let first_on_start = mol.bond_between(start, first).is_some();
    let (left_reference, right_reference) = if first_on_start {
        (first, second)
    } else {
        (second, first)
    };
    axis_orientation_from_3d_coordinates(coordinates, bond, left_reference, right_reference)
}

fn first_atom_carrier(carriers: &[StereoCarrier]) -> Option<AtomId> {
    carriers.iter().find_map(|carrier| match carrier {
        StereoCarrier::Atom(atom) => Some(*atom),
        StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => None,
    })
}

fn double_bond_points(
    coordinates: &dyn AtomPositionSource,
    left: AtomId,
    right: AtomId,
    left_carrier: AtomId,
    right_carrier: AtomId,
) -> Option<[Point3; 4]> {
    Some([
        coordinates.position_value(left)?,
        coordinates.position_value(right)?,
        coordinates.position_value(left_carrier)?,
        coordinates.position_value(right_carrier)?,
    ])
}

pub(crate) fn tetrahedral_orientation_from_points(
    points: [Point3; 5],
) -> Option<TetrahedralOrientation> {
    let a = normalized_direction(points[1] - points[4])?;
    let b = normalized_direction(points[2] - points[4])?;
    let c = normalized_direction(points[3] - points[4])?;
    let volume = a.cross(b).dot(c);
    if volume.abs() <= COORDINATE_EPSILON {
        return None;
    }
    Some(if volume > 0.0 {
        TetrahedralOrientation::Clockwise
    } else {
        TetrahedralOrientation::CounterClockwise
    })
}

pub(crate) fn double_bond_orientation_from_points(
    points: [Point3; 4],
) -> Option<DoubleBondOrientation> {
    let axis = normalized_direction(points[1] - points[0])?;
    let left_vector = normalized_direction(points[2] - points[0])?;
    let right_vector = normalized_direction(points[3] - points[1])?;
    let sidedness = axis.cross(left_vector).dot(axis.cross(right_vector));
    if sidedness.abs() <= COORDINATE_EPSILON {
        return None;
    }
    Some(if sidedness > 0.0 {
        DoubleBondOrientation::Together
    } else {
        DoubleBondOrientation::Opposite
    })
}

fn axis_orientation_from_3d_coordinates(
    coordinates: &dyn AtomPositionSource,
    axis_bond: &Bond,
    left_reference: AtomId,
    right_reference: AtomId,
) -> Option<AxisOrientation> {
    let (left, right) = axis_bond.endpoints();
    let left_point = coordinates.position_value(left)?;
    let right_point = coordinates.position_value(right)?;
    let left_reference_point = coordinates.position_value(left_reference)?;
    let right_reference_point = coordinates.position_value(right_reference)?;
    let axis = normalized_direction(right_point - left_point)?;
    let left_vector = normalized_direction(left_reference_point - left_point)?;
    let right_vector = normalized_direction(right_reference_point - right_point)?;
    let handedness = axis.dot(left_vector.cross(right_vector));
    if handedness.abs() <= COORDINATE_EPSILON {
        return None;
    }
    Some(if handedness > 0.0 {
        AxisOrientation::Clockwise
    } else {
        AxisOrientation::CounterClockwise
    })
}

pub(crate) fn coordinates_are_planar(points: &[Point3]) -> bool {
    let Some(first) = points.first() else {
        return false;
    };
    points
        .iter()
        .all(|point| (point.z - first.z).abs() <= COORDINATE_EPSILON)
}

const COORDINATE_EPSILON: f64 = 1.0e-8;

// Test angular degeneracy instead of comparing a dimensional volume with a
// fixed threshold. The orientation must not depend on coordinate scale.
fn normalized_direction(vector: Vector3) -> Option<Vector3> {
    let norm = vector.norm();
    (norm.is_finite() && norm > 0.0).then(|| vector / norm)
}

/// Whether a nitrogen's lone pair is a tetrahedral stereo carrier under the
/// shared eligibility model (a three-membered ring or a bridgehead), so source
/// annotations decode the same nitrogen centers that coordinate inference
/// finds. Without the default profile's installed perception it is read from
/// a detached perceived copy; a graph outside the valence model has no such
/// nitrogen.
pub(crate) fn nitrogen_lone_pair_is_stereogenic<L: SlotLiveness>(
    mol: &Graph<L>,
    center: AtomId,
) -> bool {
    if mol
        .atom(center)
        .is_none_or(|atom| atom.element.symbol() != "N")
    {
        return false;
    }
    let (molecule, compaction) = mol.to_molecule();
    prepared(&molecule)
        .is_ok_and(|mol| nitrogen::lone_pair_is_stereogenic(&mol, compaction.atom(center)))
}

pub(crate) fn atom_hydrogen_count(mol: &Molecule, atom: AtomId) -> u8 {
    let count = mol.implicit_hydrogens(atom).unwrap_or(0);
    // Stereo eligibility only needs small ligand counts. Preserve the existing
    // saturation for oversized expert-supplied perception assignments.
    u8::try_from(count).unwrap_or(u8::MAX)
}

#[cfg(test)]
mod tests;
