//! A failure of work on coordinates: positions, periodic cells and imaging,
//! rigid transforms, measurements, observation weights and crystal symmetry.

use std::error::Error;

use super::{error_type, Count, LimitExceeded, TopologyMismatch};
use crate::structure::MergeMismatch;
use crate::topology::{AtomIndex, BondIndex};

error_type!(
    /// A failure of work on coordinates: positions, periodic cells and imaging,
    /// rigid transforms, measurements, observation weights and crystal
    /// symmetry. [`kind`](GeometryError::kind) classifies what a caller can act
    /// on, the `Display` text is the message, and `source()` is the typed
    /// cause.
    GeometryError,
    GeometryErrorKind
);

/// What kind of coordinate work failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GeometryErrorKind {
    /// A measurement or reference atom is not in the topology.
    MissingAtom(AtomIndex),
    /// A bond is not in the topology.
    MissingBond(BondIndex),
    /// A reference atom of an edit appears more than once.
    RepeatedAtom(AtomIndex),
    /// Consecutive atoms lack a direct bond, in argument order.
    NotBonded {
        /// The earlier atom of the pair.
        a: AtomIndex,
        /// The later atom of the pair.
        b: AtomIndex,
    },
    /// An input does not share the topology layout of the operation.
    TopologyMismatch(TopologyMismatch),
    /// Removing the traversal bond did not separate moving and fixed references.
    InseparableFragment,
    /// The last reference must be selected and the first must be excluded.
    InvalidMovingSelection,
    /// An edit target is not finite, a target distance is not positive, or a
    /// target angle is outside [0, pi].
    InvalidTarget,
    /// A distance cutoff is negative, not positive where it must be, or not
    /// finite.
    InvalidCutoff,
    /// An input value (an origin, axis, displacement, cell vector or origin,
    /// rotation or translation) is not finite.
    NonFinite,
    /// A direction, rotation plane, angle, or dihedral is undefined because a
    /// direction has zero length.
    DegenerateGeometry,
    /// Arithmetic overflow or loss of precision prevents the calculation.
    NumericalFailure,
    /// A work limit was reached, such as the lattice images of a
    /// nearest-image search or the copies of a symmetry search.
    Limit(LimitExceeded),
    /// No cell axis is marked periodic.
    NoPeriodicAxes,
    /// The cell vectors span zero or non-finite volume.
    DegenerateCell,
    /// A cell length is not positive and finite, or a cell angle is not
    /// strictly between 0° and 180°.
    InvalidCellParameters,
    /// The cell is not periodic along all three vectors.
    PartiallyPeriodic,
    /// The cell is not in the standard crystallographic orientation.
    NonstandardOrientation,
    /// The rotation matrix is not orthonormal with determinant +1.
    NonRigidRotation,
    /// Ranking a bond's neighbors to choose dihedral reference atoms failed;
    /// see the source.
    Ranking {
        /// The central bond.
        bond: BondIndex,
    },
    /// A frame has no periodic cell.
    MissingCell {
        /// The frame index.
        frame: usize,
    },
    /// A selection names no atom, pair or anchor.
    EmptySelection,
    /// Selected shortest bond images do not form a consistent finite molecule.
    InconsistentBondImages {
        /// The frame index.
        frame: usize,
        /// The bond whose images are inconsistent.
        bond: BondIndex,
    },
    /// A frame's positions are invalid; see the source.
    InvalidPositions {
        /// The frame index.
        frame: usize,
    },
    /// Valid positions could not be published into the destination; see the
    /// source.
    Publication,
    /// Unwrapping needs consecutive frame indices.
    NonSequentialFrame {
        /// The previously unwrapped frame index.
        previous: usize,
        /// The frame index that does not follow it.
        frame: usize,
    },
    /// A frame's time is earlier than an earlier frame's, across frames
    /// without a time.
    NonMonotonicTime {
        /// The frame index whose time decreases.
        frame: usize,
    },
    /// The periodic axes of the cell change between unwrapped frames.
    PeriodicAxesChanged {
        /// The frame index whose axes differ.
        frame: usize,
    },
    /// An atom moves exactly half a cell between frames, so its image in
    /// time is ambiguous.
    AmbiguousDisplacement {
        /// The frame index.
        frame: usize,
        /// The atom whose displacement is ambiguous.
        atom: AtomIndex,
        /// The cell axis (0, 1 or 2) of the ambiguity.
        axis: usize,
    },
    /// An atom selection is invalid; see the source.
    InvalidSelection,
    /// A statistic was finished before any observation.
    NoObservations,
    /// A contact pair names the same atom or group twice.
    SelfPair {
        /// The index of the pair in the input.
        pair: usize,
    },
    /// A contact pair repeats an earlier unordered pair.
    DuplicatePair {
        /// The index of the repeated pair in the input.
        pair: usize,
    },
    /// A contact group has no atom.
    EmptyGroup {
        /// The index of the group in the input.
        group: usize,
    },
    /// A contact pair names a group past the last.
    UnknownGroup {
        /// The index of the pair in the input.
        pair: usize,
    },
    /// A contact pair names two groups that share an atom.
    OverlappingGroups {
        /// The index of the pair in the input.
        pair: usize,
    },
    /// An observation weight is not finite and positive.
    InvalidWeight {
        /// The caller's index of the observation.
        index: usize,
    },
    /// The total observed weight left the finite numerical range.
    WeightOverflow {
        /// The caller's index of the observation.
        index: usize,
    },
    /// An accumulated value left the finite numerical range.
    StatisticOverflow {
        /// The caller's index of the observation.
        index: usize,
        /// The atom whose value overflowed.
        atom: AtomIndex,
    },
    /// Two accumulators measure different things and cannot be merged.
    MergeMismatch(MergeMismatch),
    /// The merged total weight would leave the finite numerical range.
    MergeWeightOverflow,
    /// A merged value would leave the finite numerical range.
    MergeStatisticOverflow {
        /// The atom whose value overflowed.
        atom: AtomIndex,
    },
    /// There is not one log weight per geometry of the set.
    LogWeightCount {
        /// The number of geometries.
        geometries: usize,
        /// The number of log weights.
        log_weights: usize,
    },
    /// A log weight is not finite.
    NonFiniteLogWeight {
        /// The geometry's index.
        geometry: usize,
    },
    /// No tabulated space group setting has the name in the message.
    UnknownSpaceGroup,
    /// The text in the message is not a symmetry operation.
    InvalidOperation,
    /// The operations are not the complete list of a space group.
    NotAGroup {
        /// The number of operations given.
        operations: usize,
    },
    /// The cell is not that of a crystal; the source, if any, says why.
    InvalidCell,
    /// An operation of the space group does not keep the cell's lengths and
    /// angles.
    CellContradictsSpaceGroup {
        /// The operation's number, from one.
        operation: usize,
    },
    /// A symmetry copy names an operation the space group does not have.
    UnknownOperation {
        /// The operation's number, from one.
        operation: usize,
        /// The number of operations of the space group.
        operations: usize,
    },
    /// The text in the message is not a symmetry copy.
    InvalidCopy,
    /// A copy under an operation that does not keep handedness is not built.
    ImproperCopy {
        /// The operation's number, from one.
        operation: usize,
    },
    /// The structure of the symmetry mates could not be built; see the source.
    MateStructure,
}

impl GeometryError {
    // Coordinates and measurements.

    /// `atom` is not in the topology.
    #[doc(hidden)]
    pub fn missing_atom(atom: AtomIndex) -> Self {
        Self::new(
            GeometryErrorKind::MissingAtom(atom),
            format!("Atom {} is not in the topology.", atom.index()),
        )
    }

    /// `atom` appears twice among the reference atoms of an edit.
    pub(crate) fn repeated_atom(atom: AtomIndex) -> Self {
        Self::new(
            GeometryErrorKind::RepeatedAtom(atom),
            format!(
                "Atom {} appears twice among the reference atoms.",
                atom.index()
            ),
        )
    }

    /// An input of another topology layout, with the payload's own text.
    #[doc(hidden)]
    pub fn topology_mismatch(mismatch: TopologyMismatch) -> Self {
        Self::new(
            GeometryErrorKind::TopologyMismatch(mismatch),
            mismatch.to_string(),
        )
    }

    /// Consecutive atoms `a` and `b` are not bonded.
    pub(crate) fn not_bonded(a: AtomIndex, b: AtomIndex) -> Self {
        Self::new(
            GeometryErrorKind::NotBonded { a, b },
            format!("Atom {} and {b} are not bonded.", a.index()),
        )
    }

    /// The moving fragment of an edit reaches a fixed reference atom.
    pub(crate) fn inseparable_fragment() -> Self {
        Self::new(
            GeometryErrorKind::InseparableFragment,
            "The moving fragment reaches a fixed reference atom.",
        )
    }

    /// The moving selection lacks the last reference or holds the first.
    pub(crate) fn invalid_moving_selection() -> Self {
        Self::new(
            GeometryErrorKind::InvalidMovingSelection,
            "The moving selection lacks the last reference atom or contains the first.",
        )
    }

    /// An edit target outside its range.
    pub(crate) fn invalid_target() -> Self {
        Self::new(
            GeometryErrorKind::InvalidTarget,
            "The target is not finite, or its distance is not positive, or its angle is outside 0 to 180 degrees.",
        )
    }

    /// The distance cutoff of a spatial selection is invalid.
    pub(crate) fn invalid_distance_cutoff() -> Self {
        Self::new(
            GeometryErrorKind::InvalidCutoff,
            "The distance cutoff is negative or not finite.",
        )
    }

    /// A rigid-motion origin, axis or displacement is not finite.
    pub(crate) fn non_finite_motion() -> Self {
        Self::new(
            GeometryErrorKind::NonFinite,
            "The origin, axis or displacement is not finite.",
        )
    }

    /// The atoms define no direction, plane, angle or dihedral.
    #[doc(hidden)]
    pub fn degenerate_geometry() -> Self {
        Self::new(
            GeometryErrorKind::DegenerateGeometry,
            "The atoms define no direction, plane, angle or dihedral.",
        )
    }

    /// The coordinates exceed the numerical range or precision.
    #[doc(hidden)]
    pub fn numerical_failure() -> Self {
        Self::new(
            GeometryErrorKind::NumericalFailure,
            "The coordinates exceed the numerical range or precision.",
        )
    }

    /// `bond` is not in the topology.
    #[doc(hidden)]
    pub fn missing_bond(bond: BondIndex) -> Self {
        Self::new(
            GeometryErrorKind::MissingBond(bond),
            format!("Bond {} is not in the topology.", bond.index()),
        )
    }

    /// Ranking the neighbors of `bond` failed with `source`.
    #[doc(hidden)]
    pub fn ranking(bond: BondIndex, source: impl Error + Send + Sync + 'static) -> Self {
        Self::new(
            GeometryErrorKind::Ranking { bond },
            format!("Cannot choose the reference atoms of the dihedral of {bond}."),
        )
        .with_source(source)
    }

    // Periodic cells and rigid transforms.

    /// No cell axis is periodic.
    pub(crate) fn no_periodic_axes() -> Self {
        Self::new(
            GeometryErrorKind::NoPeriodicAxes,
            "The cell has no periodic axis.",
        )
    }

    /// A cell vector is not finite.
    pub(crate) fn non_finite_cell_vector() -> Self {
        Self::new(GeometryErrorKind::NonFinite, "A cell vector is not finite.")
    }

    /// The cell origin is not finite.
    pub(crate) fn non_finite_cell_origin() -> Self {
        Self::new(
            GeometryErrorKind::NonFinite,
            "The cell origin is not finite.",
        )
    }

    /// The cell vectors span no finite, nonzero volume.
    pub(crate) fn degenerate_cell() -> Self {
        Self::new(
            GeometryErrorKind::DegenerateCell,
            "The cell vectors span no finite, nonzero volume.",
        )
    }

    /// An orthorhombic length is not finite and positive.
    pub(crate) fn invalid_orthorhombic_lengths() -> Self {
        Self::new(
            GeometryErrorKind::InvalidCellParameters,
            "An orthorhombic cell length is not finite and positive.",
        )
    }

    /// A cell length or angle out of range.
    pub(crate) fn invalid_cell_parameters() -> Self {
        Self::new(
            GeometryErrorKind::InvalidCellParameters,
            "A cell length is not positive, or a cell angle is not between 0 and 180 degrees.",
        )
    }

    /// A lattice calculation exceeds the numerical precision or range.
    #[doc(hidden)]
    pub fn cell_numerical_failure() -> Self {
        Self::new(
            GeometryErrorKind::NumericalFailure,
            "The periodic calculation exceeds the numerical precision or range.",
        )
    }

    /// The nearest-image search exceeded `limit`.
    pub(crate) fn image_search_limit(limit: LimitExceeded) -> Self {
        Self::new(
            GeometryErrorKind::Limit(limit),
            format!(
                "The nearest-image search exceeded its {}.",
                limit.describe()
            ),
        )
    }

    /// The cell is not periodic along all three axes.
    pub(crate) fn partially_periodic() -> Self {
        Self::new(
            GeometryErrorKind::PartiallyPeriodic,
            "The cell is not periodic along all three axes.",
        )
    }

    /// The cell is not in the standard orientation.
    pub(crate) fn nonstandard_orientation() -> Self {
        Self::new(
            GeometryErrorKind::NonstandardOrientation,
            "Cell vector a is not along x, or b is not in the xy plane.",
        )
    }

    /// A rotation or translation is not finite.
    pub(crate) fn non_finite_transform() -> Self {
        Self::new(
            GeometryErrorKind::NonFinite,
            "The rotation or translation is not finite.",
        )
    }

    /// The rotation matrix is not a proper rotation.
    pub(crate) fn non_rigid_rotation() -> Self {
        Self::new(
            GeometryErrorKind::NonRigidRotation,
            "The rotation matrix is not orthonormal with determinant +1.",
        )
    }

    // Periodic imaging.

    /// Frame `frame` has no periodic cell.
    pub(crate) fn missing_cell(frame: usize) -> Self {
        Self::new(
            GeometryErrorKind::MissingCell { frame },
            format!("Frame {frame} has no periodic cell."),
        )
    }

    /// Imaging was requested with no anchor atom.
    pub(crate) fn empty_anchors() -> Self {
        Self::new(
            GeometryErrorKind::EmptySelection,
            "No anchor atom is selected.",
        )
    }

    /// The images around `bond` in frame `frame` disagree.
    pub(crate) fn inconsistent_bond_images(frame: usize, bond: BondIndex) -> Self {
        Self::new(
            GeometryErrorKind::InconsistentBondImages { frame, bond },
            format!("The periodic images around {bond} in frame {frame} are inconsistent."),
        )
    }

    /// The nearest-image search in frame `frame` exceeded `limit`.
    pub(crate) fn frame_image_search_limit(frame: usize, limit: LimitExceeded) -> Self {
        Self::new(
            GeometryErrorKind::Limit(limit),
            format!(
                "The nearest-image search in frame {frame} exceeded its {}.",
                limit.describe()
            ),
        )
    }

    /// A periodic coordinate of frame `frame` left the numerical range.
    pub(crate) fn frame_numerical_failure(frame: usize) -> Self {
        Self::new(
            GeometryErrorKind::NumericalFailure,
            format!(
                "A periodic coordinate in frame {frame} exceeds the precision or range of double-precision numbers."
            ),
        )
    }

    /// The positions of frame `frame` are invalid, for `source`.
    pub(crate) fn invalid_frame_positions(
        frame: usize,
        source: impl Error + Send + Sync + 'static,
    ) -> Self {
        Self::new(
            GeometryErrorKind::InvalidPositions { frame },
            format!("Frame {frame} has invalid positions."),
        )
        .with_source(source)
    }

    /// The periodic coordinates could not be published, for `source`.
    pub(crate) fn publication(source: impl Error + Send + Sync + 'static) -> Self {
        Self::new(
            GeometryErrorKind::Publication,
            "Cannot publish the periodic coordinates.",
        )
        .with_source(source)
    }

    // Unwrapping through time.

    /// Frame `frame` does not follow frame `previous`.
    pub(crate) fn non_sequential_frame(previous: usize, frame: usize) -> Self {
        Self::new(
            GeometryErrorKind::NonSequentialFrame { previous, frame },
            format!("Frame {frame} does not follow frame {previous}."),
        )
    }

    /// The time decreases at frame `frame`.
    pub(crate) fn non_monotonic_time(frame: usize) -> Self {
        Self::new(
            GeometryErrorKind::NonMonotonicTime { frame },
            format!("Time decreases at frame {frame}."),
        )
    }

    /// The periodic axes change at frame `frame`.
    pub(crate) fn periodic_axes_changed(frame: usize) -> Self {
        Self::new(
            GeometryErrorKind::PeriodicAxesChanged { frame },
            format!("The periodic axes change at frame {frame}."),
        )
    }

    /// `atom` moves half a cell along `axis` into frame `frame`.
    pub(crate) fn ambiguous_displacement(frame: usize, atom: AtomIndex, axis: usize) -> Self {
        let axis_name = ["a", "b", "c"].get(axis).copied().unwrap_or("?");
        Self::new(
            GeometryErrorKind::AmbiguousDisplacement { frame, atom, axis },
            format!(
                "The displacement of {atom} along cell axis {axis_name} in frame {frame} is half a cell. Its image is ambiguous."
            ),
        )
    }

    // Weighted observation.

    /// The selection of an accumulator is invalid, for `source`.
    #[doc(hidden)]
    pub fn invalid_selection(source: impl Error + Send + Sync + 'static) -> Self {
        Self::new(
            GeometryErrorKind::InvalidSelection,
            "The selection is invalid.",
        )
        .with_source(source)
    }

    /// The selection of an accumulator names no atom or pair.
    #[doc(hidden)]
    pub fn empty_selection() -> Self {
        Self::new(
            GeometryErrorKind::EmptySelection,
            "The selection names no atom or pair.",
        )
    }

    /// The statistic has no observations.
    #[doc(hidden)]
    pub fn no_observations() -> Self {
        Self::new(
            GeometryErrorKind::NoObservations,
            "The statistic has no observations.",
        )
    }

    /// The contact cutoff is negative or not finite.
    #[doc(hidden)]
    pub fn invalid_contact_cutoff() -> Self {
        Self::new(
            GeometryErrorKind::InvalidCutoff,
            "The contact cutoff is negative or not finite.",
        )
    }

    /// Contact pair `pair` names the same atom twice.
    #[doc(hidden)]
    pub fn self_pair(pair: usize) -> Self {
        Self::new(
            GeometryErrorKind::SelfPair { pair },
            format!("Contact pair {pair} names the same atom twice."),
        )
    }

    /// Contact pair `pair` repeats an earlier pair.
    #[doc(hidden)]
    pub fn duplicate_pair(pair: usize) -> Self {
        Self::new(
            GeometryErrorKind::DuplicatePair { pair },
            format!("Contact pair {pair} repeats an earlier pair."),
        )
    }

    /// Contact group `group` has no atom.
    #[doc(hidden)]
    pub fn empty_group(group: usize) -> Self {
        Self::new(
            GeometryErrorKind::EmptyGroup { group },
            format!("Contact group {group} has no atom."),
        )
    }

    /// Contact pair `pair` names a group past the last.
    #[doc(hidden)]
    pub fn unknown_group(pair: usize) -> Self {
        Self::new(
            GeometryErrorKind::UnknownGroup { pair },
            format!("Contact pair {pair} names a group past the last."),
        )
    }

    /// Contact pair `pair` names two groups that share an atom.
    #[doc(hidden)]
    pub fn overlapping_groups(pair: usize) -> Self {
        Self::new(
            GeometryErrorKind::OverlappingGroups { pair },
            format!("Contact pair {pair} names two groups that share an atom."),
        )
    }

    /// The weight of observation `index` is not finite and positive.
    pub(crate) fn invalid_weight(index: usize) -> Self {
        Self::new(
            GeometryErrorKind::InvalidWeight { index },
            format!("The weight of observation {index} is not positive or not finite."),
        )
    }

    /// The total weight overflows at observation `index`.
    pub(crate) fn weight_overflow(index: usize) -> Self {
        Self::new(
            GeometryErrorKind::WeightOverflow { index },
            format!("The total weight overflows at observation {index}."),
        )
    }

    /// The statistic of `atom` overflows at observation `index`.
    #[doc(hidden)]
    pub fn statistic_overflow(index: usize, atom: AtomIndex) -> Self {
        Self::new(
            GeometryErrorKind::StatisticOverflow { index, atom },
            format!("The statistic of {atom} overflows at observation {index}."),
        )
    }

    /// Accumulators that differ in `mismatch` cannot be merged.
    #[doc(hidden)]
    pub fn merge_mismatch(mismatch: MergeMismatch) -> Self {
        Self::new(
            GeometryErrorKind::MergeMismatch(mismatch),
            format!("Cannot merge accumulators with different {mismatch}."),
        )
    }

    /// The merged total weight overflows.
    pub(crate) fn merge_weight_overflow() -> Self {
        Self::new(
            GeometryErrorKind::MergeWeightOverflow,
            "The merged total weight overflows.",
        )
    }

    /// The merged statistic of `atom` overflows.
    #[doc(hidden)]
    pub fn merge_statistic_overflow(atom: AtomIndex) -> Self {
        Self::new(
            GeometryErrorKind::MergeStatisticOverflow { atom },
            format!("The merged statistic of {atom} overflows."),
        )
    }

    /// `log_weights` log weights for a set of `geometries` geometries.
    pub(crate) fn log_weight_count(geometries: usize, log_weights: usize) -> Self {
        let weights = if log_weights == 1 {
            "log weight"
        } else {
            "log weights"
        };
        let set = if geometries == 1 {
            "geometry"
        } else {
            "geometries"
        };
        Self::new(
            GeometryErrorKind::LogWeightCount {
                geometries,
                log_weights,
            },
            format!(
                "There are {} {weights}, but the structure set has {} {set}.",
                Count(log_weights),
                Count(geometries)
            ),
        )
    }

    /// The log weight of geometry `geometry` is not finite.
    pub(crate) fn non_finite_log_weight(geometry: usize) -> Self {
        Self::new(
            GeometryErrorKind::NonFiniteLogWeight { geometry },
            format!("The log weight of geometry {geometry} is not finite."),
        )
    }

    // Crystal symmetry.

    /// No space group setting is named `name`, already cut to length.
    pub(crate) fn unknown_space_group(name: &str) -> Self {
        Self::new(
            GeometryErrorKind::UnknownSpaceGroup,
            format!("No space group setting is named {name:?}."),
        )
    }

    /// `text`, already cut to length, is not a symmetry operation.
    pub(crate) fn invalid_operation(text: &str) -> Self {
        Self::new(
            GeometryErrorKind::InvalidOperation,
            format!("{text:?} is not a symmetry operation."),
        )
    }

    /// The `operations` operations are not those of a space group.
    pub(crate) fn not_a_group(operations: usize) -> Self {
        Self::new(
            GeometryErrorKind::NotAGroup { operations },
            format!("The {operations} symmetry operations are not those of a space group."),
        )
    }

    /// The cell is not that of a crystal, for `source` if known.
    #[doc(hidden)]
    pub fn invalid_cell(source: Option<GeometryError>) -> Self {
        let error = Self::new(
            GeometryErrorKind::InvalidCell,
            "The cell is not that of a crystal.",
        );
        match source {
            Some(source) => error.with_source(source),
            None => error,
        }
    }

    /// Operation `operation` does not keep the cell's lengths and angles.
    pub(crate) fn cell_contradicts_space_group(operation: usize) -> Self {
        Self::new(
            GeometryErrorKind::CellContradictsSpaceGroup { operation },
            format!(
                "Symmetry operation {operation} does not keep the lengths and angles of the cell."
            ),
        )
    }

    /// Operation `operation` is not among the `operations` of the group.
    pub(crate) fn unknown_operation(operation: usize, operations: usize) -> Self {
        Self::new(
            GeometryErrorKind::UnknownOperation {
                operation,
                operations,
            },
            format!(
                "Symmetry operation {operation} does not exist. The space group has {operations}."
            ),
        )
    }

    /// `text`, already cut to length, is not a symmetry copy.
    pub(crate) fn invalid_copy(text: &str) -> Self {
        Self::new(
            GeometryErrorKind::InvalidCopy,
            format!("{text:?} is not a symmetry copy such as \"2_655\"."),
        )
    }

    /// The search distance for symmetry mates is not a positive length.
    pub(crate) fn invalid_mate_distance() -> Self {
        Self::new(
            GeometryErrorKind::InvalidCutoff,
            "The distance is not a positive length.",
        )
    }

    /// Too many copies lie within the distance; `limit` is the source.
    pub(crate) fn copy_limit(limit: LimitExceeded) -> Self {
        Self::new(
            GeometryErrorKind::Limit(limit),
            "Too many copies of the structure lie within the distance.",
        )
        .with_source(limit)
    }

    /// Operation `operation` gives a mirror image, which is not built.
    pub(crate) fn improper_copy(operation: usize) -> Self {
        Self::new(
            GeometryErrorKind::ImproperCopy { operation },
            format!("Symmetry operation {operation} gives a mirror image, which is not built."),
        )
    }

    /// The structure of the symmetry mates could not be built, for `source`.
    pub(crate) fn mate_structure(source: impl Error + Send + Sync + 'static) -> Self {
        Self::new(
            GeometryErrorKind::MateStructure,
            "Cannot build the structure of the symmetry mates.",
        )
        .with_source(source)
    }
}
