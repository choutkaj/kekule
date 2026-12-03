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
pub(crate) use perception::stereo_cleanup_plan;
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
    /// A stereogenic double bond, or an odd cumulene with cis/trans
    /// stereo, named by its middle bond.
    DoubleBond {
        /// The double bond, or the cumulene's middle bond.
        bond: BondId,
        /// The bond's first endpoint, or the cumulene's first end.
        left: AtomId,
        /// The bond's second endpoint, or the cumulene's second end.
        right: AtomId,
        /// One or two carriers on `left`, outside the double bond or chain.
        left_carriers: Vec<StereoCarrier>,
        /// One or two carriers on `right`, outside the double bond or chain.
        right_carriers: Vec<StereoCarrier>,
    },
    /// A stereogenic allene or longer even cumulene, an axis named by the
    /// middle atom of its chain.
    Allene {
        /// The middle atom of the cumulated chain.
        center: AtomId,
        /// The chain's first end.
        left: AtomId,
        /// The chain's second end.
        right: AtomId,
        /// The two carriers on `left`, outside the chain.
        left_carriers: Vec<StereoCarrier>,
        /// The two carriers on `right`, outside the chain.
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
    /// The stated ends are neither the endpoints of the focus bond nor the
    /// ends of an odd cumulene whose middle bond it is.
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
    /// A double-bond carrier is the other endpoint of the focus, or the next
    /// atom of the cumulated chain.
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
    /// The stated ends are not the ends of a cumulated chain with an even
    /// number of double bonds whose middle atom is the center.
    AlleneChainMismatch {
        /// The element.
        element: StereoElementId,
        /// The stated center.
        center: AtomId,
        /// The stated left end.
        left: AtomId,
        /// The stated right end.
        right: AtomId,
    },
    /// An allene carrier is neither an atom nor an implicit hydrogen.
    UnsupportedAlleneCarrier {
        /// The element.
        element: StereoElementId,
        /// The end.
        end: AtomId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// An allene atom carrier is not a neighbor of its end outside the chain.
    AlleneCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The end.
        end: AtomId,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// An allene end has more than two substituents.
    AlleneEndOvercoordinated {
        /// The element.
        element: StereoElementId,
        /// The end.
        end: AtomId,
        /// Its substituents, excluding its chain neighbor.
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
                "The ends {left} and {right} of {element} are neither the atoms of {bond} nor the ends of a cumulene centered on it."
            ),
            Self::DoubleBondCarrierIsFocusAtom {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier of {endpoint}. It is part of the double bond or cumulene.",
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
            Self::AlleneChainMismatch {
                element,
                center,
                left,
                right,
            } => write!(
                f,
                "The ends {left} and {right} of {element} are not the ends of an allene centered on {center}."
            ),
            Self::UnsupportedAlleneCarrier {
                element,
                end,
                carrier,
            } => write!(
                f,
                "{} cannot use {carrier} as a carrier of {end}. Allene carriers are atoms or implicit hydrogens.",
                Capitalized(element)
            ),
            Self::AlleneCarrierNotAdjacent {
                element,
                end,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not a substituent of {end}.",
                Capitalized(element)
            ),
            Self::AlleneEndOvercoordinated {
                element,
                end,
                substituent_count,
            } => write!(
                f,
                "The end {end} of {element} has {substituent_count} substituents. An allene end has at most two."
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
/// configuration, so the result can be materialized as is. A configuration
/// the others fix, as at the bridgeheads of a chiral
/// bicyclo[2.2.2]octane-2,6-diol, is not inferred, as interpretation drops
/// it. Asserted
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
    let axes = if options.infer_axes {
        stereogenic_axes(mol, options.perception).map_err(CoordinateStereoError::Perception)?
    } else {
        Vec::new()
    };
    let source = MoleculePositions::new(mol, positions);
    let disagreements = mol
        .stereo_elements()
        .filter(|(_, element)| coordinates_contradict(mol, &source, &element.kind))
        .map(|(id, _)| id)
        .collect();
    let elements = infer_coordinate_stereo_elements(mol, &source, &axes, &candidates);
    Ok(CoordinateStereoResult {
        elements: without_dependent_configurations(mol, elements, options.perception),
        disagreements,
    })
}

/// Drops the inferred configurations that the others fix, as interpretation
/// drops such assertions: the bridgeheads of a chiral
/// bicyclo[2.2.2]octane-2,6-diol follow its carbinols. So a molecule read from
/// coordinates has the canonical SMILES of the molecule read from its
/// SMILES. Keeps every inference when the analysis fails.
fn without_dependent_configurations(
    mol: &Molecule,
    elements: Vec<StereoElement>,
    options: StereoSearchOptions,
) -> Vec<StereoElement> {
    if elements.is_empty() {
        return elements;
    }
    let mut staged = mol.to_editor();
    let mut ids = Vec::with_capacity(elements.len());
    for element in &elements {
        match staged.add_stereo_element(element.clone()) {
            Ok(id) => ids.push(id),
            Err(_) => return elements,
        }
    }
    let Ok(plan) = perception::stereo_cleanup_plan(&staged, options) else {
        return elements;
    };
    elements
        .into_iter()
        .zip(ids)
        .filter(|(_, id)| !plan.removed_elements().contains(id))
        .map(|(element, _)| element)
        .collect()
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
        if has_repeated_terminal_ligands(mol, center, &atom_carriers)
            || nitrogen::exchanges_hydrogen(mol, center, &atom_carriers)
        {
            continue;
        }
        candidates.push(StereoCandidate::Tetrahedral {
            center,
            carriers: atom_carriers,
        });
    }
    candidates
}

/// The cumulenes with stereo before symmetry analysis: odd ones as
/// double-bond candidates in the order of their middle bonds, then
/// allenes in the order of their chains' lowest bonds. See [`cumulene_candidate`].
fn cumulene_candidates(mol: &Molecule) -> Vec<StereoCandidate> {
    let mut odd = Vec::new();
    let mut even = Vec::new();
    for (bond_id, bond) in mol.bonds() {
        if bond.order != BondOrder::Double
            || !(mol.is_cumulated_interior(bond.a()) || mol.is_cumulated_interior(bond.b()))
        {
            continue;
        }
        let Some(chain) = mol.cumulated_chain(bond_id) else {
            continue;
        };
        // Each chain once: at its lowest bond.
        let lowest = chain
            .windows(2)
            .filter_map(|pair| mol.bond_between(pair[0], pair[1]))
            .min();
        if lowest != Some(bond_id) {
            continue;
        }
        match cumulene_candidate(mol, &chain) {
            Some(candidate @ StereoCandidate::DoubleBond { .. }) => odd.push(candidate),
            Some(candidate) => even.push(candidate),
            None => {}
        }
    }
    odd.sort_by_key(|candidate| match candidate {
        StereoCandidate::DoubleBond { bond, .. } => *bond,
        _ => unreachable!("odd cumulenes are double-bond candidates"),
    });
    odd.extend(even);
    odd
}

/// How many atoms a ring through an odd cumulene needs beyond the chain's
/// own for the cumulene to have E/Z: 14 for a butatriene.
const ODD_CUMULENE_RING_MARGIN: usize = 10;

/// The candidate a cumulated chain of at least two double bonds gives before
/// symmetry analysis: carbon chain atoms without hydrogens, charge or
/// radical electrons, no chain bond aromatic or in a ring smaller than eight
/// atoms (an allene) or than the chain's atoms plus
/// [`ODD_CUMULENE_RING_MARGIN`] (an odd cumulene), and exactly two
/// substituents at each end (an implicit hydrogen
/// counts), neither end bearing two identical terminal ligands. An odd
/// cumulene is a double-bond candidate named by its middle bond, an even one
/// an allene named by its middle atom.
pub(crate) fn cumulene_candidate(mol: &Molecule, chain: &[AtomId]) -> Option<StereoCandidate> {
    if chain.len() < 3 {
        return None;
    }
    let last = chain.len() - 1;
    let interior_supported = chain[1..last].iter().all(|&atom| {
        mol.atom(atom).is_some_and(|value| {
            value.element.atomic_number() == 6
                && value.formal_charge == 0
                && value.radical.is_none()
                && atom_hydrogen_count(mol, atom) == 0
        })
    });
    if !interior_supported {
        return None;
    }
    let aromaticity = mol.perception().aromaticity();
    // A ring holds an allene's ends at right angles from eight atoms on, as
    // cycloocta-1,2-diene shows. An odd cumulene's E form must bridge the
    // opposite sides of its straight chain; below the chain's atoms plus
    // ten, rings are taken to hold only the Z form.
    let smallest_ring = if last % 2 == 1 {
        chain.len() + ODD_CUMULENE_RING_MARGIN
    } else {
        8
    };
    for pair in chain.windows(2) {
        let bond = mol.bond_between(pair[0], pair[1])?;
        if aromaticity.is_some_and(|aromaticity| aromaticity.bond_is_aromatic(bond))
            || super::rings::bond_in_ring_smaller_than(mol, bond, smallest_ring)
        {
            return None;
        }
    }
    let first_bond = mol.bond_between(chain[0], chain[1])?;
    let (left, right) = (chain[0], chain[last]);
    let carriers = |end: AtomId, other: AtomId| {
        let carriers = double_bond_endpoint_carriers(mol, end, other, first_bond);
        let neighbors = mol
            .neighbors(end)
            .map_or(usize::MAX, |neighbors| neighbors.count());
        (carriers.len() == 2
            && neighbors <= 3
            && !has_repeated_terminal_ligands(mol, end, &carriers))
        .then_some(carriers)
    };
    let left_carriers = carriers(left, right)?;
    let right_carriers = carriers(right, left)?;
    Some(if last % 2 == 1 {
        StereoCandidate::DoubleBond {
            bond: mol.bond_between(chain[last / 2], chain[last / 2 + 1])?,
            left,
            right,
            left_carriers,
            right_carriers,
        }
    } else {
        StereoCandidate::Allene {
            center: chain[last / 2],
            left,
            right,
            left_carriers,
            right_carriers,
        }
    })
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
        .chain(cumulene_candidates(&perceived))
        .filter_map(|candidate| match candidate {
            StereoCandidate::DoubleBond { bond, .. } => Some(bond),
            StereoCandidate::Tetrahedral { .. } | StereoCandidate::Allene { .. } => None,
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
    axes: &[StereoCandidate],
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    assigned.extend(infer_coordinate_tetrahedral(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_double_bonds(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_allenes(mol, coordinates, candidates));
    assigned.extend(infer_coordinate_axes(mol, coordinates, axes));
    assigned
}

fn infer_coordinate_allenes(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    candidates: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in candidates {
        let StereoCandidate::Allene {
            center,
            left,
            right,
            left_carriers,
            right_carriers,
        } = candidate
        else {
            continue;
        };
        if has_allene_stereo(mol, *center) {
            continue;
        }
        let (Some(left_carrier), Some(right_carrier)) = (
            first_atom_carrier(left_carriers),
            first_atom_carrier(right_carriers),
        ) else {
            continue;
        };
        let mut stereo = AlleneStereo {
            center: *center,
            left: *left,
            right: *right,
            left_carrier: StereoCarrier::Atom(left_carrier),
            right_carrier: StereoCarrier::Atom(right_carrier),
            orientation: None,
        };
        stereo.orientation = allene_orientation_at(mol, coordinates, &stereo);
        if stereo.orientation.is_some() {
            assigned.push(StereoElement::new(StereoElementKind::Allene(stereo)));
        }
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
        let Some(orientation) = tetrahedral_orientation_at(mol, coordinates, center, &carriers)
        else {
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
        let mut stereo = DoubleBondStereo {
            bond,
            left,
            right,
            left_carrier: StereoCarrier::Atom(left_carrier),
            right_carrier: StereoCarrier::Atom(right_carrier),
            orientation: None,
        };
        stereo.orientation = double_bond_orientation_at(mol, coordinates, &stereo);
        if stereo.orientation.is_some() {
            assigned.push(StereoElement::new(StereoElementKind::DoubleBond(stereo)));
        }
    }
    assigned
}

fn infer_coordinate_axes(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    axes: &[StereoCandidate],
) -> Vec<StereoElement> {
    let mut assigned = Vec::new();
    for candidate in axes {
        let StereoCandidate::DoubleBond {
            bond: axis,
            left_carriers,
            right_carriers,
            ..
        } = candidate
        else {
            continue;
        };
        let (Some(left_reference), Some(right_reference)) = (
            first_atom_carrier(left_carriers),
            first_atom_carrier(right_carriers),
        ) else {
            continue;
        };
        let Some(orientation) = mol.bond(*axis).and_then(|bond| {
            axis_orientation_in(mol, coordinates, bond, left_reference, right_reference)
        }) else {
            continue;
        };
        assigned.push(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis: *axis,
            carriers: [
                StereoCarrier::Atom(left_reference),
                StereoCarrier::Atom(right_reference),
            ],
            orientation: Some(orientation),
        })));
    }
    assigned
}

/// The unasserted single bonds between two atropisomeric sp2 endpoints with
/// two substituents each whose axis is stereogenic, in bond order, shaped as
/// double-bond candidates. An end whose two substituents are equivalent, as
/// the ortho carbons of an unsubstituted phenyl are, makes no axis: the
/// symmetry analysis of the other candidates decides it.
fn stereogenic_axes(
    mol: &Molecule,
    options: StereoSearchOptions,
) -> Result<Vec<StereoCandidate>, StereoSearchError> {
    let axes = mol
        .bonds()
        .filter(|&(axis, _)| !has_axis_stereo(mol, axis))
        .filter_map(|(axis, _)| axis_candidate(mol, axis))
        .collect();
    stereogenic_axis_candidates(mol, axes, options)
}

/// The axis `axis` as a candidate before symmetry analysis, written as a
/// double-bond candidate on the single bond: both ends trigonal
/// ([`atom_is_atropisomeric_sp2_endpoint`]) with two atom substituents
/// besides the axis.
pub(crate) fn axis_candidate(mol: &Molecule, axis: BondId) -> Option<StereoCandidate> {
    let bond = mol.bond(axis)?;
    if bond.order != BondOrder::Single {
        return None;
    }
    let (left, right) = bond.endpoints();
    if !atom_is_atropisomeric_sp2_endpoint(mol, left, atom_hydrogen_count(mol, left))
        || !atom_is_atropisomeric_sp2_endpoint(mol, right, atom_hydrogen_count(mol, right))
    {
        return None;
    }
    let left_carriers = atom_axis_carriers(mol, left, axis)?;
    let right_carriers = atom_axis_carriers(mol, right, axis)?;
    if left_carriers.len() != 2 || right_carriers.len() != 2 {
        return None;
    }
    Some(StereoCandidate::DoubleBond {
        bond: axis,
        left,
        right,
        left_carriers: left_carriers.into_iter().map(StereoCarrier::Atom).collect(),
        right_carriers: right_carriers
            .into_iter()
            .map(StereoCarrier::Atom)
            .collect(),
    })
}

/// The axis candidates `axes` ([`axis_candidate`]) the full symmetry
/// analysis keeps, analyzed with every other candidate of `mol`.
pub(crate) fn stereogenic_axis_candidates(
    mol: &Molecule,
    axes: Vec<StereoCandidate>,
    options: StereoSearchOptions,
) -> Result<Vec<StereoCandidate>, StereoSearchError> {
    if axes.is_empty() {
        return Ok(axes);
    }
    let mut sites = tetrahedral_candidates(mol);
    sites.extend(double_bond_candidates(mol));
    sites.extend(cumulene_candidates(mol));
    sites.extend(axes);
    Ok(symmetry::filter(mol, sites, options)?
        .into_iter()
        .filter(|candidate| {
            matches!(candidate, StereoCandidate::DoubleBond { bond, .. }
                if mol.bond(*bond).is_some_and(|bond| bond.order == BondOrder::Single))
        })
        .collect())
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
                mol,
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
        StereoElementKind::Allene(stereo) => stereo
            .orientation
            .zip(allene_orientation_at(mol, coordinates, stereo))
            .is_some_and(|(asserted, observed)| asserted != observed),
    }
}

/// The configuration of four tetrahedral carriers in `coordinates`, or
/// `None` when the geometry does not define one. Bond lengths and scale do
/// not matter: the arrangement is read from unit bond directions.
///
/// An explicit protium is read as an implicit hydrogen when three other
/// carriers are atoms: hydrogens added to a flat drawing would otherwise
/// decide a configuration the drawing does not state, and a center reads
/// alike with and without explicit hydrogens. Only a center with fewer other
/// atom carriers, such as a secondary phosphine, reads its protium.
/// Deuterium and tritium are ligands like any other atom.
///
/// Four atom carriers give the configuration of their arrangement: the sign
/// of the volume of the tetrahedron the four bond directions span. The
/// center itself may lie outside that tetrahedron, as a bicyclo[1.1.0]butane
/// bridgehead does. The arrangement must be closer to tetrahedral than to
/// square planar, the geometry index τ4 = (360° − α − β) / 141° from the two
/// largest bond angles being at least 0.5, and must span at least
/// [`MINIMUM_TETRAHEDRAL_VOLUME_FRACTION`] of a regular tetrahedron's
/// volume.
///
/// Three atom carriers and a hydrogen or lone pair, which lies opposite
/// them, give a configuration when the center lies at least
/// [`STEREO_ANGLE_TOLERANCE_DEGREES`] out of the plane of the three: an ideal
/// tetrahedral center lies 19.5° out of that plane, a flat one 0°.
pub(crate) fn tetrahedral_orientation_at<L: SlotLiveness>(
    mol: &Graph<L>,
    coordinates: &dyn AtomPositionSource,
    center: AtomId,
    carriers: &[StereoCarrier],
) -> Option<TetrahedralOrientation> {
    let center_point = coordinates.position_value(center)?;
    if carriers.len() != 4 {
        return None;
    }
    let protium = |atom: AtomId| {
        mol.atom(atom).is_some_and(|atom| {
            atom.element.atomic_number() == 1 && atom.isotope.is_none_or(|mass| mass.get() == 1)
        })
    };
    let ligands = carriers
        .iter()
        .filter(|carrier| matches!(carrier, StereoCarrier::Atom(atom) if !protium(*atom)))
        .count();
    let mut points = [center_point; 4];
    let mut directions = Vec::with_capacity(4);
    for (index, carrier) in carriers.iter().enumerate() {
        if let StereoCarrier::Atom(atom) = carrier {
            if ligands >= 3 && protium(*atom) {
                continue;
            }
            points[index] = coordinates.position_value(*atom)?;
            directions.push(normalized_direction(points[index] - center_point)?);
        }
    }
    match directions[..] {
        [first, second, third, fourth] => {
            if square_planar_side(&directions) {
                return None;
            }
            let volume = (first - fourth).cross(second - fourth).dot(third - fourth);
            // A regular tetrahedron of unit bond directions spans 16 / (3√3).
            let regular = 16.0 / (3.0 * 3f64.sqrt());
            if volume.abs() < MINIMUM_TETRAHEDRAL_VOLUME_FRACTION * regular {
                return None;
            }
            Some(if volume > 0.0 {
                TetrahedralOrientation::Clockwise
            } else {
                TetrahedralOrientation::CounterClockwise
            })
        }
        [first, second, third] => {
            if out_of_plane_sine(first, second, third)?
                < STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin()
            {
                return None;
            }
            let [first, second, third, fourth] = points;
            tetrahedral_orientation_from_points([center_point, first, second, third, fourth])
        }
        _ => None,
    }
}

/// The smallest fraction of a regular tetrahedron's volume that four unit
/// bond directions must span to define a configuration. Coplanar directions
/// span none. Real centers span about 0.5 at the bridgeheads of
/// bicyclo[1.1.0]butane, which lie outside their ligands' tetrahedron, 0.6
/// and more in three- and four-membered rings, and 0.8 and more elsewhere,
/// with force-field coordinates under 0.06 Å of noise taking off at most
/// 0.15. A quarter keeps every such center and rejects arrangements whose
/// four ligands crowd into one cone.
pub(crate) const MINIMUM_TETRAHEDRAL_VOLUME_FRACTION: f64 = 0.25;

/// The sine of the angle by which the origin lies out of the plane through
/// the tips of three unit vectors, `None` when the tips are on one line.
fn out_of_plane_sine(a: Vector3, b: Vector3, c: Vector3) -> Option<f64> {
    let normal = (b - a).cross(c - a);
    let area = normal.norm();
    (area > COORDINATE_EPSILON).then(|| a.dot(normal).abs() / area)
}

/// Whether four bond directions are closer to square planar than to
/// tetrahedral: τ4 below 0.5 (Yang, Powell and Houser, Dalton Trans. 2007,
/// 955).
fn square_planar_side(directions: &[Vector3]) -> bool {
    let mut angles: Vec<f64> = directions
        .iter()
        .enumerate()
        .flat_map(|(i, a)| {
            directions[i + 1..]
                .iter()
                .map(move |b| a.dot(*b).clamp(-1.0, 1.0).acos().to_degrees())
        })
        .collect();
    angles.sort_by(|a, b| b.total_cmp(a));
    (360.0 - angles[0] - angles[1]) / 141.0 < 0.5
}

/// The configuration of a double bond's carriers in `coordinates`: the one
/// every pair of substituents across the bond agrees on, each pair read by
/// [`double_bond_orientation_from_points`]. A substituent other than the
/// endpoint's carrier, like an implicit hydrogen, is on its opposite side.
pub(crate) fn double_bond_orientation_at<L: SlotLiveness>(
    mol: &Graph<L>,
    coordinates: &dyn AtomPositionSource,
    stereo: &DoubleBondStereo,
) -> Option<DoubleBondOrientation> {
    agreed_reading(
        mol,
        coordinates,
        (stereo.left, stereo.left_carrier),
        (stereo.right, stereo.right_carrier),
        |points| {
            double_bond_orientation_from_points(points)
                .map(|orientation| orientation == DoubleBondOrientation::Together)
        },
    )
    .map(|together| {
        if together {
            DoubleBondOrientation::Together
        } else {
            DoubleBondOrientation::Opposite
        }
    })
}

/// The handedness of an allene's carriers in `coordinates`: the one every
/// pair of substituents across the chain agrees on, each pair read from the
/// sign of its dihedral angle about the line through the chain's ends. A
/// substituent other than the end's carrier, like an implicit hydrogen,
/// reverses its reading. `None` when a pair's dihedral angle lies within
/// [`STEREO_ANGLE_TOLERANCE_DEGREES`] of 0° or 180°, as in a flat drawing,
/// or a substituent within that tolerance of the line.
pub(crate) fn allene_orientation_at<L: SlotLiveness>(
    mol: &Graph<L>,
    coordinates: &dyn AtomPositionSource,
    stereo: &AlleneStereo,
) -> Option<AxisOrientation> {
    agreed_reading(
        mol,
        coordinates,
        (stereo.left, stereo.left_carrier),
        (stereo.right, stereo.right_carrier),
        |points| {
            let sine = dihedral_cosine_and_sine(points)?.1;
            (sine.abs() >= STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin()).then_some(sine > 0.0)
        },
    )
    .map(|clockwise| {
        if clockwise {
            AxisOrientation::Clockwise
        } else {
            AxisOrientation::CounterClockwise
        }
    })
}

/// The reading every pair of substituents of `left` and `right` agrees on.
/// `read` takes `[left, right, left substituent, right substituent]`; a
/// substituent other than its endpoint's carrier reverses its reading.
/// `None` when a pair gives none or two pairs disagree.
fn agreed_reading<L: SlotLiveness>(
    mol: &Graph<L>,
    coordinates: &dyn AtomPositionSource,
    (left, left_carrier): (AtomId, StereoCarrier),
    (right, right_carrier): (AtomId, StereoCarrier),
    read: impl Fn([Point3; 4]) -> Option<bool>,
) -> Option<bool> {
    let substituents = |endpoint: AtomId, other: AtomId, carrier: StereoCarrier| {
        let mut atoms: Vec<AtomId> = mol
            .incident_bonds(endpoint)?
            .filter(|(_, bond)| bond.order == BondOrder::Single)
            .map(|(_, bond)| bond.other_atom(endpoint))
            .filter(|&atom| atom != other)
            .collect();
        match carrier {
            StereoCarrier::Atom(atom) if !atoms.contains(&atom) => atoms.push(atom),
            StereoCarrier::ImplicitLonePair => return None,
            _ => {}
        }
        (1..=2).contains(&atoms.len()).then_some(atoms)
    };
    let left_atoms = substituents(left, right, left_carrier)?;
    let right_atoms = substituents(right, left, right_carrier)?;
    let left_point = coordinates.position_value(left)?;
    let right_point = coordinates.position_value(right)?;
    let mut agreed = None;
    for &left_atom in &left_atoms {
        for &right_atom in &right_atoms {
            let observed = read([
                left_point,
                right_point,
                coordinates.position_value(left_atom)?,
                coordinates.position_value(right_atom)?,
            ])? ^ (StereoCarrier::Atom(left_atom) != left_carrier)
                ^ (StereoCarrier::Atom(right_atom) != right_carrier);
            if agreed.is_some_and(|previous| previous != observed) {
                return None;
            }
            agreed = Some(observed);
        }
    }
    agreed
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
    axis_orientation_in(mol, coordinates, bond, left_reference, right_reference)
}

/// The handedness of an axis with these references that every pair of
/// substituents across it agrees on, as for a double bond.
fn axis_orientation_in(
    mol: &Molecule,
    coordinates: &dyn AtomPositionSource,
    axis_bond: &Bond,
    left_reference: AtomId,
    right_reference: AtomId,
) -> Option<AxisOrientation> {
    let (left, right) = axis_bond.endpoints();
    let substituents = |endpoint: AtomId, other: AtomId| -> Option<Vec<AtomId>> {
        let atoms: Vec<_> = mol
            .neighbors(endpoint)?
            .filter(|&atom| atom != other)
            .collect();
        (1..=2).contains(&atoms.len()).then_some(atoms)
    };
    let left_atoms = substituents(left, right)?;
    let right_atoms = substituents(right, left)?;
    let mut agreed = None;
    for &left_atom in &left_atoms {
        for &right_atom in &right_atoms {
            let observed = axis_orientation_from_3d_coordinates(
                coordinates,
                axis_bond,
                left_atom,
                right_atom,
            )?;
            let observed = if (left_atom != left_reference) != (right_atom != right_reference) {
                observed.inverted()
            } else {
                observed
            };
            if agreed.is_some_and(|previous| previous != observed) {
                return None;
            }
            agreed = Some(observed);
        }
    }
    agreed
}

fn first_atom_carrier(carriers: &[StereoCarrier]) -> Option<AtomId> {
    carriers.iter().find_map(|carrier| match carrier {
        StereoCarrier::Atom(atom) => Some(*atom),
        StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => None,
    })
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

/// Whether two double-bond substituents are on one side (`Together`) or
/// opposite sides, read as `[left, right, left substituent, right
/// substituent]`. `None` when a substituent lies within
/// [`STEREO_ANGLE_TOLERANCE_DEGREES`] of the bond's line, or the dihedral
/// angle between them is within that tolerance of 90°.
pub(crate) fn double_bond_orientation_from_points(
    points: [Point3; 4],
) -> Option<DoubleBondOrientation> {
    let cosine = dihedral_cosine_and_sine(points)?.0;
    if cosine.abs() < STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin() {
        return None;
    }
    Some(if cosine > 0.0 {
        DoubleBondOrientation::Together
    } else {
        DoubleBondOrientation::Opposite
    })
}

/// The cosine and sine of the dihedral angle of `[left, right, left
/// substituent, right substituent]` about the left-to-right line, `None`
/// when a substituent lies within [`STEREO_ANGLE_TOLERANCE_DEGREES`] of that
/// line.
fn dihedral_cosine_and_sine(points: [Point3; 4]) -> Option<(f64, f64)> {
    let axis = normalized_direction(points[1] - points[0])?;
    let left = axis.cross(normalized_direction(points[2] - points[0])?);
    let right = axis.cross(normalized_direction(points[3] - points[1])?);
    let minimum = STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin();
    let (left_norm, right_norm) = (left.norm(), right.norm());
    if left_norm < minimum || right_norm < minimum {
        return None;
    }
    let scale = left_norm * right_norm;
    Some((left.dot(right) / scale, axis.dot(left.cross(right)) / scale))
}

/// The handedness of the two references about the axis, `None` when a
/// reference lies within [`STEREO_ANGLE_TOLERANCE_DEGREES`] of the axis line
/// or the dihedral angle is within that tolerance of 0° or 180°.
fn axis_orientation_from_3d_coordinates(
    coordinates: &dyn AtomPositionSource,
    axis_bond: &Bond,
    left_reference: AtomId,
    right_reference: AtomId,
) -> Option<AxisOrientation> {
    let (left, right) = axis_bond.endpoints();
    let sine = dihedral_cosine_and_sine([
        coordinates.position_value(left)?,
        coordinates.position_value(right)?,
        coordinates.position_value(left_reference)?,
        coordinates.position_value(right_reference)?,
    ])?
    .1;
    if sine.abs() < STEREO_ANGLE_TOLERANCE_DEGREES.to_radians().sin() {
        return None;
    }
    Some(if sine > 0.0 {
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

/// The smallest angle by which coordinates define a configuration: how far
/// a center with three atom neighbors lies out of their plane, a
/// double bond's dihedral angle from 90°, an axis's from 0° and 180°, and a
/// substituent from the line of its bond or axis. Coordinates closer to
/// these degeneracies, as noise around a flat or twisted geometry is, give
/// no configuration, and an asserted one stands.
pub(crate) const STEREO_ANGLE_TOLERANCE_DEGREES: f64 = 5.0;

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

/// Whether a tetrahedral nitrogen center loses its configuration by
/// hydrogen exchange: a protonated amine (`R3NH+`) whose neutral amine
/// inverts, under the model of [`nitrogen_lone_pair_is_stereogenic`]. Source
/// annotations then assert no configuration there, as coordinate inference
/// finds none. A graph that cannot be perceived keeps its assertion.
pub(crate) fn nitrogen_exchanges_hydrogen<L: SlotLiveness>(
    mol: &Graph<L>,
    center: AtomId,
    carriers: &[StereoCarrier],
) -> bool {
    if mol
        .atom(center)
        .is_none_or(|atom| atom.element.symbol() != "N" || atom.formal_charge != 1)
    {
        return false;
    }
    let (molecule, compaction) = mol.to_molecule();
    let carriers: Vec<_> = carriers
        .iter()
        .map(|carrier| match carrier {
            StereoCarrier::Atom(atom) => StereoCarrier::Atom(compaction.atom(*atom)),
            other => *other,
        })
        .collect();
    prepared(&molecule)
        .is_ok_and(|mol| nitrogen::exchanges_hydrogen(&mol, compaction.atom(center), &carriers))
}

pub(crate) fn atom_hydrogen_count(mol: &Molecule, atom: AtomId) -> u8 {
    let count = mol.implicit_hydrogens(atom).unwrap_or(0);
    // Stereo eligibility only needs small ligand counts. Preserve the existing
    // saturation for oversized expert-supplied perception assignments.
    u8::try_from(count).unwrap_or(u8::MAX)
}

#[cfg(test)]
mod tests;
