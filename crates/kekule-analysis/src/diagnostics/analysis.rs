//! A failure of an analysis or of building: alignment, clustering, DSSP,
//! interactions, structure validation, selection evaluation, placement, solvent
//! boxes and assemblies.

use std::ops::Range;

use crate::alignment::{AlignmentGeometry, AmbiguousLabel, CorrespondenceSide};
use crate::interactions::InteractionCriterion;
use crate::structure::validation::ValidationOption;
use kekule_core::diagnostics::error_type;
use kekule_core::diagnostics::{
    CapacityExceeded, EditError, GeometryError, IndexOutOfRange, LengthMismatch, LimitExceeded,
    TopologyMismatch, UnknownHydrogenCount,
};
use kekule_core::molecule::{BondOrder, Element};
use kekule_core::topology::polymer::BackboneRole;
use kekule_core::topology::{AtomIndex, BondIndex, ResidueIndex};

error_type!(
    /// A failure of an analysis or of building: alignment, clustering, DSSP,
    /// interactions, structure validation, selection evaluation, placement,
    /// solvent boxes and assemblies. [`kind`](AnalysisError::kind) classifies
    /// what a caller can act on, the `Display` text is the message, and
    /// `source()` is the typed cause.
    AnalysisError,
    AnalysisErrorKind
);

impl AnalysisError {
    /// A topology mismatch, with the payload's text.
    pub(crate) fn topology_mismatch(mismatch: TopologyMismatch) -> Self {
        Self::new(
            AnalysisErrorKind::TopologyMismatch(mismatch),
            mismatch.to_string(),
        )
    }

    /// An index out of range, with the payload's text.
    pub(crate) fn index_out_of_range(error: IndexOutOfRange) -> Self {
        let message = error.to_string();
        Self::new(AnalysisErrorKind::IndexOutOfRange(error), message)
    }

    /// A length mismatch, with the payload's text.
    pub(crate) fn length_mismatch(error: LengthMismatch) -> Self {
        let message = error.to_string();
        Self::new(AnalysisErrorKind::LengthMismatch(error), message)
    }

    /// An exceeded capacity, with the payload's text.
    pub(crate) fn capacity(error: CapacityExceeded) -> Self {
        let message = error.to_string();
        Self::new(AnalysisErrorKind::Capacity(error), message)
    }

    /// A rejected selection or edit, with the edit error's text and cause.
    pub(crate) fn edit(error: EditError) -> Self {
        let message = error.to_string();
        let source = error.shared_source();
        Self::new(AnalysisErrorKind::Edit(error), message).with_shared_source(source)
    }

    /// A rejected geometry input, with the geometry error's text and cause.
    pub(crate) fn geometry(error: GeometryError) -> Self {
        let message = error.to_string();
        let source = error.shared_source();
        Self::new(AnalysisErrorKind::Geometry(error), message).with_shared_source(source)
    }

    /// The byte span, in the parsed text, of the `select` term whose
    /// evaluation failed; `None` for other failures.
    pub fn span(&self) -> Option<Range<usize>> {
        use AnalysisErrorKind as Kind;
        match self.kind() {
            Kind::RequiresStructure { span }
            | Kind::MissingPerception { span }
            | Kind::UnknownProperty { span }
            | Kind::AmbiguousProperty { span }
            | Kind::PropertyType { span }
            | Kind::InvalidSmarts { span }
            | Kind::SmartsMatch { span }
            | Kind::NoResolver { span }
            | Kind::Host { span }
            | Kind::HostTopologyMismatch { span }
            | Kind::HostPoints { span } => Some(span.clone()),
            _ => None,
        }
    }
}

/// What kind of analysis or build failed.
#[derive(Debug, Clone, PartialEq)]
pub enum AnalysisErrorKind {
    // Shared facts.
    /// An input does not share the topology layout it must; the payload says which.
    TopologyMismatch(TopologyMismatch),
    /// An index names no item: a reference, geometry, or cluster.
    IndexOutOfRange(IndexOutOfRange),
    /// A count of weights or radii differs from the count it must match.
    LengthMismatch(LengthMismatch),
    /// A work limit was exceeded; the payload names the limit.
    Limit(LimitExceeded),
    /// There are more items than can be held.
    Capacity(CapacityExceeded),
    /// An input selection or an edit of the structure was rejected; the payload
    /// is the edit error.
    Edit(EditError),
    /// A geometry input, cell, log weight, or observation was rejected; the
    /// payload is that error.
    Geometry(GeometryError),
    /// An option value is out of its range: a cutoff, radius, height, padding,
    /// strength, or stretch.
    InvalidOption,

    // Alignment.
    /// Dense-order pairing was asked for topologies with different layouts.
    LayoutMismatch,
    /// An atom pair names an atom absent from that side's topology.
    InvalidAtom {
        /// The side whose atom is absent.
        side: CorrespondenceSide,
        /// The position of the pair in the input.
        pair_index: usize,
        /// The absent atom.
        atom: AtomIndex,
    },
    /// An atom pair repeats an atom already paired on the same side.
    DuplicateAtom {
        /// The side with the repeated atom.
        side: CorrespondenceSide,
        /// The position of the repeating pair in the input.
        pair_index: usize,
        /// The repeated atom.
        atom: AtomIndex,
    },
    /// Hierarchy labels name more than one selected atom on a side.
    AmbiguousLabels {
        /// The side whose selection repeats the labels.
        side: CorrespondenceSide,
        /// Every repeated label of that side, in the dense order of its first atom.
        labels: Vec<AmbiguousLabel>,
    },
    /// No monomer of a polymer chain has a selected atom on a side.
    NoPolymerChain {
        /// The side without a polymer chain.
        side: CorrespondenceSide,
    },
    /// Perceiving the topology failed: the hydrogen counts a symmetry search
    /// needs, or the chemistry that selection text reads; see the source.
    Perception,
    /// Selection text does not parse; the source is the parse error, with
    /// its place in the text.
    SelectionText,
    /// An atom's hydrogen count is unknown even after perception.
    UnknownHydrogenCount(UnknownHydrogenCount),
    /// Fewer atoms were selected than a rigid fit needs.
    InsufficientSelectedAtoms {
        /// The selected atom count.
        selected: usize,
        /// The required minimum.
        minimum: usize,
    },
    /// Selected geometry does not span two dimensions.
    DegenerateGeometry {
        /// The rank-deficient geometry.
        geometry: AlignmentGeometry,
    },
    /// An explicit alignment weight is NaN or infinite.
    NonFiniteWeight {
        /// Zero-based position in selection order.
        selection_index: usize,
    },
    /// An explicit alignment weight is zero or negative.
    NonPositiveWeight {
        /// Zero-based position in selection order.
        selection_index: usize,
    },
    /// Periodic coordinates were rejected by policy.
    PeriodicCoordinates {
        /// Whether the moving structure has a cell.
        moving: bool,
        /// Whether the reference structure has a cell.
        reference: bool,
    },
    /// The alignment's numerical solution is not finite or did not converge.
    NumericalFailure,
    /// The fitted result is not a valid rigid transform; see the source.
    InvalidRigidTransform,
    /// RMSD needs at least one atom pair and the selection is empty.
    EmptySelection,
    /// One item of a collection failed to align; the source is its failure.
    Item {
        /// The index of the failed item.
        index: usize,
    },
    /// A fitted transform could not be applied to an item; see the source.
    Transform,

    // Clustering.
    /// A distance matrix or dendrogram covers another member count.
    MatrixMismatch {
        /// The number of members to cluster.
        expected: usize,
        /// The matrix's member count.
        actual: usize,
    },
    /// Condensed distances have the wrong length for their member count.
    CondensedLength {
        /// The stated member count.
        members: usize,
        /// The condensed length for that member count.
        expected: usize,
        /// The number of distances supplied.
        actual: usize,
    },
    /// A condensed distance is negative or not finite.
    InvalidDistance {
        /// The condensed index of the invalid distance.
        index: usize,
    },
    /// The pairwise distances of this many members are not addressable.
    MatrixTooLarge {
        /// The requested member count.
        members: usize,
    },
    /// The RMSD of one pair of members failed; the source is the alignment failure.
    PairRmsd {
        /// The geometry index of the first, moving member.
        first: usize,
        /// The geometry index of the second member.
        second: usize,
    },
    /// A requested cluster count is zero or exceeds the member count.
    InvalidClusterCount {
        /// The requested cluster count.
        requested: usize,
        /// The number of members.
        members: usize,
    },
    /// Distances between members were asked for over an atom correspondence.
    DirectedCorrespondence,
    /// A geometry is in a cluster without a representative.
    ClusterOutOfRange {
        /// The geometry's index.
        geometry: usize,
        /// Its cluster.
        cluster: usize,
        /// The number of clusters, one per representative.
        clusters: usize,
    },
    /// A representative is not in its cluster.
    RepresentativeNotMember {
        /// The cluster.
        cluster: usize,
        /// The representative geometry.
        geometry: usize,
    },
    /// Fitting the members failed; the source is the alignment failure.
    Alignment,

    // DSSP.
    /// A character is not a DSSP secondary-structure code.
    InvalidCode {
        /// The rejected character.
        code: char,
    },
    /// A residue has more than one atom with this backbone name.
    AmbiguousBackboneAtom {
        /// The residue.
        residue: ResidueIndex,
        /// The repeated backbone atom.
        atom: BackboneRole,
    },
    /// A residue's preceding carbonyl bond is degenerate.
    DegenerateBackboneGeometry {
        /// The residue.
        residue: ResidueIndex,
    },
    /// A hydrogen-bond energy of this donor residue is not finite.
    NonFiniteGeometry {
        /// The donor residue.
        residue: ResidueIndex,
    },
    /// A backbone coordinate of the residue is outside DSSP's numeric range.
    CoordinateOutOfRange {
        /// The residue.
        residue: ResidueIndex,
    },
    /// No residue has a complete N, CA, C and O backbone.
    NoAnalyzableProteinResidues,

    // Interactions.
    /// An interaction criterion is not a finite, nonnegative length, or not an
    /// angle from 0 to 180°.
    InvalidCriterion(InteractionCriterion),
    /// An aromatic ring's atoms have no plane.
    DegenerateRing,
    /// An observation comes from another kind of search than earlier ones.
    ObservationMismatch {
        /// The caller's index of the observation.
        index: usize,
    },
    /// Two accumulators observed different searches and cannot be merged.
    MergeMismatch,

    // Structure validation.
    /// A validation threshold is out of its range.
    InvalidValidationOption(ValidationOption),

    // Selection evaluation; each span locates the term in the parsed text.
    /// The term reads coordinates and evaluation has only a topology.
    RequiresStructure {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// The term reads perception that the options do not supply.
    MissingPerception {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// Neither the structure nor the topology holds the atom property.
    UnknownProperty {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// Both the structure and its topology hold the atom property.
    AmbiguousProperty {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// A value does not fit the property column's type.
    PropertyType {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// The term's SMARTS pattern did not parse; see the source.
    InvalidSmarts {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// Matching the term's SMARTS pattern failed; see the source.
    SmartsMatch {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// The expression has a host term and the options have no resolver.
    NoResolver {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// The resolver failed on a host term or `within` reference; see the source.
    Host {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// The resolver returned atoms of another topology layout.
    HostTopologyMismatch {
        /// The term's byte span.
        span: Range<usize>,
    },
    /// The resolver returned points where atoms are required.
    HostPoints {
        /// The term's byte span.
        span: Range<usize>,
    },

    // Placement.
    /// The element is not in the builder's table.
    UnknownBuilderElement {
        /// The atom, when the error is about a draft atom.
        atom: Option<AtomIndex>,
        /// The element.
        element: Element,
    },
    /// The builder does not give the element this charge.
    UnsupportedBuilderCharge {
        /// The atom, when the error is about a draft atom.
        atom: Option<AtomIndex>,
        /// The element.
        element: Element,
        /// The charge asked for.
        formal_charge: i8,
        /// The charges the builder gives the element, ascending.
        charges: &'static [i8],
    },
    /// The valence passes every builder valence of the state.
    ExcessBuilderValence {
        /// The atom, when the error is about a draft atom.
        atom: Option<AtomIndex>,
        /// The element.
        element: Element,
        /// The charge.
        formal_charge: i8,
        /// The bond orders to the other neighbors plus radical electrons.
        valence: usize,
        /// The valences of the state, ascending.
        valences: &'static [u8],
    },
    /// The atom's represented valence exceeds what its element allows.
    InvalidValence {
        /// The atom.
        atom: AtomIndex,
    },
    /// The atom has no free site for a new substituent.
    NoFreePosition {
        /// The atom.
        atom: AtomIndex,
    },
    /// The atom would arrange more than six electron domains.
    UnsupportedGeometry {
        /// The atom.
        atom: AtomIndex,
        /// Its domain count.
        domains: usize,
    },
    /// The atom's neighbors give it no orientation.
    DegenerateNeighbors {
        /// The atom.
        atom: AtomIndex,
    },
    /// An element of the bond has no covalent radius.
    UnknownBondLength {
        /// One element of the bond.
        first: Element,
        /// The other element.
        second: Element,
    },
    /// The atom named as the hydrogen to replace is not an explicit hydrogen
    /// singly bonded to the parent.
    NotReplaceableHydrogen {
        /// The parent.
        atom: AtomIndex,
        /// The atom named.
        hydrogen: AtomIndex,
    },
    /// The direction is zero or not finite.
    InvalidDirection,
    /// The atom's stereo names an implicit hydrogen placement cannot materialize.
    StereoHydrogen {
        /// The atom.
        atom: AtomIndex,
    },
    /// No placement realizes the atom's stored tetrahedral configuration.
    StereoPlacement {
        /// The atom.
        atom: AtomIndex,
    },
    /// Collapsing would give the atom more implicit hydrogens than a count can hold.
    HydrogenCountOverflow {
        /// The atom.
        atom: AtomIndex,
        /// The count.
        count: usize,
    },
    /// No library fragment has the name.
    UnknownFragment,
    /// The fragment atom asked to attach through carries no hydrogen.
    FragmentAtomWithoutHydrogen {
        /// The atom of the fragment's molecule.
        atom: AtomIndex,
    },
    /// The fragment asked to fuse is a group, not a ring.
    NotRingFragment,
    /// An atom of the target bond is a hydrogen.
    FusionAtHydrogen {
        /// The bond.
        bond: BondIndex,
    },
    /// The target bond is neither single nor double.
    FusionBondOrder {
        /// The bond.
        bond: BondIndex,
        /// Its order.
        order: BondOrder,
    },
    /// The target bond already belongs to two small rings.
    SharedFusionBond {
        /// The bond.
        bond: BondIndex,
    },
    /// An atom of the target bond carries no hydrogen for the fused ring's bond
    /// to replace.
    FusionAtomWithoutHydrogen {
        /// The bond.
        bond: BondIndex,
        /// The atom.
        atom: AtomIndex,
    },
    /// The target bond's stereo puts the fused ring's bonds trans.
    TransFusionBond {
        /// The bond.
        bond: BondIndex,
    },
    /// Fewer than two branches of the atom can move outside a ring.
    NoMovableBranches {
        /// The atom.
        atom: AtomIndex,
    },
    /// The bond to flip is not a double bond.
    NotDoubleBond {
        /// The bond.
        bond: BondIndex,
        /// Its order.
        order: BondOrder,
    },
    /// The bond lies in a ring, so neither side moves alone.
    RingBond {
        /// The bond.
        bond: BondIndex,
    },

    // Solvent boxes.
    /// The structure has no periodic cell.
    MissingCell,
    /// The cell is not periodic along all three axes.
    NotFullyPeriodic,
    /// A solute radius is negative or not finite.
    InvalidSoluteRadius,
    /// No reference van der Waals radius is known for this atom's element.
    MissingElementRadius {
        /// The atom.
        atom: AtomIndex,
    },
    /// No water fits in the cell without clashing with the solute.
    NoSolventSpace,
    /// Too few water sites satisfy the ion separation for the requested ions.
    InsufficientIonSites {
        /// The number of ions to place.
        requested: usize,
        /// The number of eligible sites found.
        placed: usize,
    },
    /// Building the solvated structure failed; see the source.
    SolvatedStructure,

    // Assemblies.
    /// None of the chains the assembly lists has atoms in the structure.
    NoAtoms,
    /// Two copies of one chain would take the same identifiers.
    RepeatedCopy,
    /// Selecting, taking apart, or publishing the assembly's chains failed; see
    /// the source.
    AssemblyBuild,
}

#[cfg(test)]
mod tests;
