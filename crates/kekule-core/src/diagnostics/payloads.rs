//! Error payloads that several areas share, so that each fact has one type
//! and one message.

use std::fmt;

use super::Count;

/// A kind of numbered item that a shared error payload counts or indexes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Countable {
    /// Atoms.
    Atom,
    /// Bonds.
    Bond,
    /// Stereo elements of a molecule.
    StereoElement,
    /// Stereo groups of a molecule.
    StereoGroup,
    /// Molecules of a topology.
    Molecule,
    /// Chains of a hierarchy.
    Chain,
    /// Residues of a hierarchy.
    Residue,
    /// Rows of a dense per-atom array or property table.
    Row,
    /// Positions, one per atom.
    Position,
    /// Geometries of a structure set.
    Geometry,
    /// Topologies of a multi-topology set.
    Topology,
    /// Topology indices, one per geometry of a multi-topology set.
    TopologyIndex,
    /// Structures of a collection.
    Structure,
    /// Clusters of a clustering.
    Cluster,
    /// Weights, one per atom.
    Weight,
    /// Values of an order, one per geometry of a structure set.
    OrderValue,
    /// Resonance contributors.
    ResonanceContributor,
    /// Solute radii, one per atom.
    SoluteRadius,
    /// Ions to place.
    Ion,
    /// Water molecules to place.
    Water,
    /// Provenance records, one per structure written.
    Provenance,
    /// Values of a property column.
    Value,
    /// Energy gradients, one per atom.
    Gradient,
    /// Partial charges, one per atom.
    PartialCharge,
    /// Van der Waals parameters, one per atom.
    VdwParameter,
    /// Atomic masses, one per atom.
    Mass,
    /// Origins of partial charges, one per molecule instance.
    ChargeOrigin,
}

impl Countable {
    const fn singular(self) -> &'static str {
        match self {
            Self::Atom => "atom",
            Self::Bond => "bond",
            Self::StereoElement => "stereo element",
            Self::StereoGroup => "stereo group",
            Self::Molecule => "molecule",
            Self::Chain => "chain",
            Self::Residue => "residue",
            Self::Row => "row",
            Self::Position => "position",
            Self::Geometry => "geometry",
            Self::Topology => "topology",
            Self::TopologyIndex => "topology index",
            Self::Structure => "structure",
            Self::Cluster => "cluster",
            Self::Weight => "weight",
            Self::OrderValue => "order value",
            Self::ResonanceContributor => "resonance contributor",
            Self::SoluteRadius => "solute radius",
            Self::Ion => "ion",
            Self::Water => "water molecule",
            Self::Provenance => "provenance record",
            Self::Value => "value",
            Self::Gradient => "gradient",
            Self::PartialCharge => "partial charge",
            Self::VdwParameter => "vdW parameter",
            Self::Mass => "mass",
            Self::ChargeOrigin => "charge origin",
        }
    }

    const fn plural(self) -> &'static str {
        match self {
            Self::Atom => "atoms",
            Self::Bond => "bonds",
            Self::StereoElement => "stereo elements",
            Self::StereoGroup => "stereo groups",
            Self::Molecule => "molecules",
            Self::Chain => "chains",
            Self::Residue => "residues",
            Self::Row => "rows",
            Self::Position => "positions",
            Self::Geometry => "geometries",
            Self::Topology => "topologies",
            Self::TopologyIndex => "topology indices",
            Self::Structure => "structures",
            Self::Cluster => "clusters",
            Self::Weight => "weights",
            Self::OrderValue => "order values",
            Self::ResonanceContributor => "resonance contributors",
            Self::SoluteRadius => "solute radii",
            Self::Ion => "ions",
            Self::Water => "water molecules",
            Self::Provenance => "provenance records",
            Self::Value => "values",
            Self::Gradient => "gradients",
            Self::PartialCharge => "partial charges",
            Self::VdwParameter => "vdW parameters",
            Self::Mass => "masses",
            Self::ChargeOrigin => "charge origins",
        }
    }

    /// `count` of this item with its verb, such as `is 1 weight` or `are 4
    /// weights`.
    const fn there(self, count: usize) -> There {
        There { item: self, count }
    }
}

struct There {
    item: Countable,
    count: usize,
}

impl fmt::Display for There {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let verb = if self.count == 1 { "is" } else { "are" };
        let noun = if self.count == 1 {
            self.item.singular()
        } else {
            self.item.plural()
        };
        write!(formatter, "{verb} {} {noun}", Count(self.count))
    }
}

/// Writes the singular noun, such as `geometry`.
impl fmt::Display for Countable {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.singular())
    }
}

/// An index names no item of a collection.
///
/// Writes `Geometry 7 does not exist. There are 5 geometries.`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct IndexOutOfRange {
    item: Countable,
    index: usize,
    len: usize,
}

impl IndexOutOfRange {
    /// Reports that `index` names no `item` of a collection of `len` items.
    pub const fn new(item: Countable, index: usize, len: usize) -> Self {
        Self { item, index, len }
    }

    /// What the collection holds.
    pub const fn item(&self) -> Countable {
        self.item
    }

    /// The requested index.
    pub const fn index(&self) -> usize {
        self.index
    }

    /// The number of items in the collection.
    pub const fn item_count(&self) -> usize {
        self.len
    }
}

impl fmt::Display for IndexOutOfRange {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "{}{} {} does not exist. There {}.",
            self.item.singular()[..1].to_ascii_uppercase(),
            &self.item.singular()[1..],
            self.index,
            self.item.there(self.len)
        )
    }
}

impl std::error::Error for IndexOutOfRange {}

/// A text is not the name of any value of an enum.
///
/// Writes `There is no bond order "triplet".`
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnknownName {
    what: &'static str,
    name: String,
}

impl UnknownName {
    /// The error for `name`, which names no `what`, such as no `"bond
    /// order"`.
    pub fn new(what: &'static str, name: &str) -> Self {
        Self {
            what,
            name: name.to_owned(),
        }
    }

    /// The rejected text.
    pub fn name(&self) -> &str {
        &self.name
    }
}

impl fmt::Display for UnknownName {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "There is no {} {:?}.", self.what, self.name)
    }
}

impl std::error::Error for UnknownName {}

/// A number of items differs from the number required.
///
/// Writes `There are 4 weights instead of 5.`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct LengthMismatch {
    item: Countable,
    expected: usize,
    actual: usize,
}

impl LengthMismatch {
    /// Reports `actual` items of `item` where `expected` are required.
    pub const fn new(item: Countable, expected: usize, actual: usize) -> Self {
        Self {
            item,
            expected,
            actual,
        }
    }

    /// What was counted.
    pub const fn item(&self) -> Countable {
        self.item
    }

    /// The required number.
    pub const fn expected(&self) -> usize {
        self.expected
    }

    /// The supplied number.
    pub const fn actual(&self) -> usize {
        self.actual
    }
}

impl fmt::Display for LengthMismatch {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "There {} instead of {}.",
            self.item.there(self.actual),
            self.expected
        )
    }
}

impl std::error::Error for LengthMismatch {}

/// More items than their fixed-width identifiers or addressable storage can
/// hold.
///
/// Writes `There are too many atoms.` Unlike a [`LimitExceeded`], no option
/// raises this bound.
///
/// [`LimitExceeded`]: super::LimitExceeded
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CapacityExceeded {
    item: Countable,
}

impl CapacityExceeded {
    /// Reports more of `item` than can be held.
    pub const fn new(item: Countable) -> Self {
        Self { item }
    }

    /// What there are too many of.
    pub const fn item(&self) -> Countable {
        self.item
    }
}

impl fmt::Display for CapacityExceeded {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "There are too many {}.", self.item.plural())
    }
}

impl std::error::Error for CapacityExceeded {}

/// What has a topology layout other than the one an operation requires.
///
/// Layouts are compared with `Topology::shares_layout`: a topology built
/// independently with equal contents does not share the layout. Each error
/// variant carrying this payload documents what the subject is compared
/// against.
///
/// Writes `The atom selection has a different topology layout.`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TopologyMismatch {
    /// An atom selection.
    Selection,
    /// The structure, view, or frame an operation reads.
    Structure,
    /// The moving structure of an alignment.
    Moving,
    /// The reference structure of an alignment or of imaging.
    Reference,
    /// The frame with this index.
    Frame(usize),
    /// The observation with this index.
    Observation(usize),
    /// Solute radii.
    SoluteRadii,
    /// A perception, computed for a topology of another layout.
    Perception,
}

impl fmt::Display for TopologyMismatch {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Selection => formatter.write_str("The atom selection has"),
            Self::Structure => formatter.write_str("The structure has"),
            Self::Moving => formatter.write_str("The moving structure has"),
            Self::Reference => formatter.write_str("The reference structure has"),
            Self::Frame(frame) => write!(formatter, "Frame {frame} has"),
            Self::Observation(index) => write!(formatter, "Observation {index} has"),
            Self::SoluteRadii => formatter.write_str("The solute radii have"),
            Self::Perception => {
                return formatter.write_str("The perception describes a different topology.")
            }
        }?;
        formatter.write_str(" a different topology layout.")
    }
}

impl std::error::Error for TopologyMismatch {}
