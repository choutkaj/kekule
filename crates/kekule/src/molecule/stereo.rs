use super::*;

mod violation;

pub use violation::{StereoValidationError, StereoViolation};

/// A canonical local stereochemical assertion.
///
/// Absence of an element means stereo is not asserted. A present element whose
/// kind has no orientation is an explicit assertion of unknown configuration.
/// Parser provenance and source-format marks are deliberately not canonical
/// stereo payload.
/// Each atom or bond focus has at most one assertion; changing a configuration
/// uses [`MoleculeEditor::replace_stereo_element`].
/// Structural equality compares the stored assertion and group ID. It does not
/// identify equivalent enhanced-group representatives under joint inversion;
/// canonical SMILES normalizes that equivalence for supported encodings.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoElement {
    /// The focus, carriers, and orientation of the assertion.
    pub kind: StereoElementKind,
    pub(crate) group: Option<StereoGroupId>,
}

impl StereoElement {
    /// Creates an ungrouped stereo assertion for checked molecule insertion.
    ///
    /// [`MoleculeEditor::add_stereo_element`] canonicalizes carrier and endpoint
    /// conventions before storing it.
    pub fn new(kind: StereoElementKind) -> Self {
        Self { kind, group: None }
    }

    /// Owning relation group, assigned only by [`MoleculeEditor::add_stereo_group`].
    ///
    /// An element read from a molecule reports its group;
    /// [`MoleculeEditor::add_stereo_element`] rejects a grouped element, and
    /// [`MoleculeEditor::remove_stereo_element`] returns the element ungrouped.
    pub const fn group(&self) -> Option<StereoGroupId> {
        self.group
    }

    /// Whether this element asserts a concrete local configuration.
    pub fn is_specified(&self) -> bool {
        self.kind.is_specified()
    }

    /// Whether stereo is asserted while its local configuration is unknown.
    pub fn is_explicitly_unknown(&self) -> bool {
        !self.is_specified()
    }

    /// Whether `atom` is this element's focus, an axis or double-bond
    /// endpoint, an end of its cumulated chain, or one of its carriers.
    pub fn references_atom(&self, atom: AtomId) -> bool {
        self.kind.references_atom(atom)
    }

    /// Whether `bond` is this element's double-bond or axis focus.
    pub fn references_bond(&self, bond: BondId) -> bool {
        self.kind.references_bond(bond)
    }

    /// Rewrites every atom and bond reference into another ID space.
    pub(crate) fn map_references(
        &mut self,
        atom: impl Fn(AtomId) -> AtomId,
        bond: impl Fn(BondId) -> BondId,
    ) {
        let carrier = |value| match value {
            StereoCarrier::Atom(id) => StereoCarrier::Atom(atom(id)),
            other => other,
        };
        match &mut self.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                stereo.center = atom(stereo.center);
                for value in &mut stereo.carriers {
                    *value = carrier(*value);
                }
            }
            StereoElementKind::DoubleBond(stereo) => {
                stereo.bond = bond(stereo.bond);
                stereo.left = atom(stereo.left);
                stereo.right = atom(stereo.right);
                stereo.left_carrier = carrier(stereo.left_carrier);
                stereo.right_carrier = carrier(stereo.right_carrier);
            }
            StereoElementKind::Axis(stereo) => {
                stereo.axis = bond(stereo.axis);
                for value in &mut stereo.carriers {
                    *value = carrier(*value);
                }
            }
            StereoElementKind::Allene(stereo) => {
                stereo.center = atom(stereo.center);
                stereo.left = atom(stereo.left);
                stereo.right = atom(stereo.right);
                stereo.left_carrier = carrier(stereo.left_carrier);
                stereo.right_carrier = carrier(stereo.right_carrier);
            }
        }
    }
}

/// The geometry of one stereo assertion and its focus.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StereoElementKind {
    /// Tetrahedral configuration around a center atom.
    Tetrahedral(TetrahedralStereo),
    /// Cis/trans configuration about a double bond, or about a cumulene
    /// with an odd number of cumulated double bonds (butatriene).
    DoubleBond(DoubleBondStereo),
    /// Axial configuration about a bond, as in an atropisomer.
    Axis(AxisStereo),
    /// Axial configuration of an allene, or of a cumulene with another even
    /// number of cumulated double bonds (pentatetraene).
    Allene(AlleneStereo),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum StereoFocus {
    Atom(AtomId),
    Bond(BondId),
}

impl StereoElementKind {
    pub(crate) fn focus(&self) -> StereoFocus {
        match self {
            Self::Tetrahedral(stereo) => StereoFocus::Atom(stereo.center),
            Self::DoubleBond(stereo) => StereoFocus::Bond(stereo.bond),
            Self::Axis(stereo) => StereoFocus::Bond(stereo.axis),
            Self::Allene(stereo) => StereoFocus::Atom(stereo.center),
        }
    }

    /// Whether the assertion has a concrete orientation; `false` for an
    /// explicitly unknown configuration.
    pub fn is_specified(&self) -> bool {
        match self {
            Self::Tetrahedral(stereo) => stereo.orientation.is_some(),
            Self::DoubleBond(stereo) => stereo.orientation.is_some(),
            Self::Axis(stereo) => stereo.orientation.is_some(),
            Self::Allene(stereo) => stereo.orientation.is_some(),
        }
    }

    fn references_atom(&self, atom: AtomId) -> bool {
        match self {
            Self::Tetrahedral(stereo) => {
                stereo.center == atom
                    || stereo
                        .carriers
                        .iter()
                        .any(|carrier| matches!(carrier, StereoCarrier::Atom(id) if *id == atom))
            }
            Self::DoubleBond(stereo) => {
                stereo.left == atom
                    || stereo.right == atom
                    || matches!(stereo.left_carrier, StereoCarrier::Atom(id) if id == atom)
                    || matches!(stereo.right_carrier, StereoCarrier::Atom(id) if id == atom)
            }
            Self::Axis(stereo) => stereo
                .carriers
                .iter()
                .any(|carrier| matches!(carrier, StereoCarrier::Atom(id) if *id == atom)),
            Self::Allene(stereo) => {
                stereo.center == atom
                    || stereo.left == atom
                    || stereo.right == atom
                    || matches!(stereo.left_carrier, StereoCarrier::Atom(id) if id == atom)
                    || matches!(stereo.right_carrier, StereoCarrier::Atom(id) if id == atom)
            }
        }
    }

    fn references_bond(&self, bond: BondId) -> bool {
        match self {
            Self::Tetrahedral(_) | Self::Allene(_) => false,
            Self::DoubleBond(stereo) => stereo.bond == bond,
            Self::Axis(stereo) => stereo.axis == bond,
        }
    }
}

/// Tetrahedral configuration around one center atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TetrahedralStereo {
    /// The stereocenter.
    pub center: AtomId,
    /// Four distinct carriers in the order used by `orientation`. The explicit
    /// atom carriers are exactly the center's bonded neighbors.
    pub carriers: [StereoCarrier; 4],
    /// `None` represents an explicit assertion of unknown configuration.
    pub orientation: Option<TetrahedralOrientation>,
}

/// Cis/trans configuration about one double bond, stated for one reference
/// carrier at each end.
///
/// The ends are the endpoints of `bond`, or, when `bond` is the middle bond
/// of a cumulene with an odd number of cumulated double bonds
/// (`C/C=C=C=C/C`), the ends of that cumulated chain, whose substituents lie
/// in one plane as an alkene's do. Each chain atom between the ends has
/// exactly two bonds, both double.
///
/// Checked insertion requires a [`BondOrder::Double`] focus bond and stores
/// the ends in ascending ID order, exchanging the carriers with them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DoubleBondStereo {
    /// The double bond, or the middle bond of the cumulated chain.
    pub bond: BondId,
    /// One end: an endpoint of `bond`, or an end of its cumulated chain.
    pub left: AtomId,
    /// The other end.
    pub right: AtomId,
    /// The reference at `left`: a neighbor outside the double bond or the
    /// chain, or its implicit hydrogen.
    pub left_carrier: StereoCarrier,
    /// The reference at `right`: a neighbor outside the double bond or the
    /// chain, or its implicit hydrogen.
    pub right_carrier: StereoCarrier,
    /// `None` represents an explicit assertion of unknown configuration.
    pub orientation: Option<DoubleBondOrientation>,
}

/// Axial configuration about one bond, stated for one reference atom at each
/// axis endpoint.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AxisStereo {
    /// The bond whose endpoints define the axis.
    pub axis: BondId,
    /// Two explicit atom references, one bonded exclusively to each axis
    /// endpoint. Checked insertion canonicalizes endpoint and reference order.
    pub carriers: [StereoCarrier; 2],
    /// `None` represents an explicit assertion of unknown configuration.
    pub orientation: Option<AxisOrientation>,
}

/// Axial configuration of an allene-like cumulene, stated for one reference
/// carrier at each end of its cumulated chain.
///
/// The chain has an even number of cumulated double bonds: two in an allene
/// (`CC=C=CC`), four in a pentatetraene. Each chain atom between the ends has
/// exactly two bonds, both double; `center` is the middle one, the atom
/// where SMILES writes `@` or `@@`. The substituents of one end lie in a
/// plane at right angles to those of the other, so the chain is a
/// stereogenic axis when each end bears two different substituents.
///
/// Checked insertion stores the ends in ascending ID order, exchanging the
/// carriers with them, and prefers an atom reference to an implicit
/// hydrogen, inverting the orientation with each exchanged reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlleneStereo {
    /// The middle atom of the cumulated chain.
    pub center: AtomId,
    /// One end of the chain.
    pub left: AtomId,
    /// The other end of the chain.
    pub right: AtomId,
    /// The reference at `left`: a neighbor outside the chain, or its implicit
    /// hydrogen.
    pub left_carrier: StereoCarrier,
    /// The reference at `right`: a neighbor outside the chain, or its
    /// implicit hydrogen.
    pub right_carrier: StereoCarrier,
    /// The handedness of the references about the chain, read as an
    /// [`AxisOrientation`] with `left` and `right` as the axis ends; `None`
    /// represents an explicit assertion of unknown configuration.
    pub orientation: Option<AxisOrientation>,
}

/// One reference around a stereo focus.
///
/// Implicit carriers stand for a non-graph hydrogen or a lone pair of the focus
/// atom they are listed for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum StereoCarrier {
    /// A graph atom bonded to the focus.
    Atom(AtomId),
    /// An implicit (non-graph) hydrogen of the focus atom.
    ImplicitHydrogen,
    /// A lone pair of the focus atom, as at a tetrahedral nitrogen or sulfur.
    /// Not accepted for double-bond, axis or allene stereo.
    ImplicitLonePair,
}

/// Writes `atom 3`, `the implicit hydrogen` or `the lone pair`.
impl std::fmt::Display for StereoCarrier {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Atom(atom) => write!(f, "{atom}"),
            Self::ImplicitHydrogen => f.write_str("the implicit hydrogen"),
            Self::ImplicitLonePair => f.write_str("the lone pair"),
        }
    }
}

impl StereoCarrier {
    pub(crate) const fn canonical_order_key(self) -> (u8, u32) {
        match self {
            Self::Atom(atom) => (0, atom.raw()),
            Self::ImplicitHydrogen => (1, 0),
            Self::ImplicitLonePair => (2, 0),
        }
    }
}

/// The handedness of four tetrahedral carriers in their stored order.
///
/// This enum is closed: a tetrahedral arrangement has exactly two
/// handednesses.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TetrahedralOrientation {
    /// Positive signed volume `(p0 - p3) × (p1 - p3) · (p2 - p3)`
    /// for carrier coordinates in their stored order.
    Clockwise,
    /// Negative signed volume for the stored carrier order.
    CounterClockwise,
}

impl TetrahedralOrientation {
    pub(crate) const fn inverted(self) -> Self {
        match self {
            Self::Clockwise => Self::CounterClockwise,
            Self::CounterClockwise => Self::Clockwise,
        }
    }
}

/// Whether two double-bond reference carriers lie on the same side.
///
/// This enum is closed: two references are either together or opposite.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DoubleBondOrientation {
    /// The two references are on the same side (cis).
    Together,
    /// The two references are on opposite sides (trans).
    Opposite,
}

impl DoubleBondOrientation {
    pub(crate) const fn inverted(self) -> Self {
        match self {
            Self::Together => Self::Opposite,
            Self::Opposite => Self::Together,
        }
    }
}

/// The handedness of an axis and its endpoint references.
///
/// For an [`AlleneStereo`], `left` and `right` are the ends of the cumulated
/// chain and the references their carriers.
///
/// This enum is closed: the signed triple product has two signs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AxisOrientation {
    /// Positive `(right - left) · ((left_reference - left) ×
    /// (right_reference - right))`. Exchanging both endpoints and their
    /// references preserves this handedness.
    Clockwise,
    /// Negative signed triple product for the endpoint references.
    CounterClockwise,
}

impl AxisOrientation {
    pub(crate) const fn inverted(self) -> Self {
        match self {
            Self::Clockwise => Self::CounterClockwise,
            Self::CounterClockwise => Self::Clockwise,
        }
    }
}

pub(crate) fn has_tetrahedral_stereo<L: SlotLiveness>(molecule: &Graph<L>, center: AtomId) -> bool {
    molecule.stereo_elements().any(|(_, element)| {
        matches!(
            &element.kind,
            StereoElementKind::Tetrahedral(stereo) if stereo.center == center
        )
    })
}

pub(crate) fn has_double_bond_stereo<L: SlotLiveness>(molecule: &Graph<L>, bond: BondId) -> bool {
    molecule.stereo_elements().any(|(_, element)| {
        matches!(
            &element.kind,
            StereoElementKind::DoubleBond(stereo) if stereo.bond == bond
        )
    })
}

pub(crate) fn has_allene_stereo<L: SlotLiveness>(molecule: &Graph<L>, center: AtomId) -> bool {
    molecule.stereo_elements().any(|(_, element)| {
        matches!(
            &element.kind,
            StereoElementKind::Allene(stereo) if stereo.center == center
        )
    })
}

pub(crate) fn has_axis_stereo<L: SlotLiveness>(molecule: &Graph<L>, axis: BondId) -> bool {
    molecule.stereo_elements().any(|(_, element)| {
        matches!(
            &element.kind,
            StereoElementKind::Axis(stereo) if stereo.axis == axis
        )
    })
}

/// A CIP stereodescriptor assigned to one stereo element.
///
/// Descriptors are derived perception, installed by CIP assignment; they are
/// never part of represented stereo.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum StereoDescriptor {
    /// `R` at a stereogenic center.
    R,
    /// `S` at a stereogenic center.
    S,
    /// `r` at a pseudoasymmetric center.
    LowerR,
    /// `s` at a pseudoasymmetric center.
    LowerS,
    /// `seqTrans` at a pseudoasymmetric double bond.
    SeqTrans,
    /// `seqCis` at a pseudoasymmetric double bond.
    SeqCis,
    /// `E` at a stereogenic double bond.
    E,
    /// `Z` at a stereogenic double bond.
    Z,
    /// `M` at a stereogenic axis or allene.
    M,
    /// `P` at a stereogenic axis or allene.
    P,
    /// `m` at a pseudoasymmetric axis or allene.
    LowerM,
    /// `p` at a pseudoasymmetric axis or allene.
    LowerP,
}

/// Writes the descriptor in CIP notation: `R`, `r`, `seqCis`, `E`, `M`, `p`.
impl std::fmt::Display for StereoDescriptor {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::R => "R",
            Self::S => "S",
            Self::LowerR => "r",
            Self::LowerS => "s",
            Self::SeqTrans => "seqTrans",
            Self::SeqCis => "seqCis",
            Self::E => "E",
            Self::Z => "Z",
            Self::M => "M",
            Self::P => "P",
            Self::LowerM => "m",
            Self::LowerP => "p",
        })
    }
}

/// An enhanced stereo group: stereo elements whose specified configurations
/// are related as `kind` states.
///
/// A valid group has at least one member and no repeated member, and each
/// element belongs to at most one group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoGroup {
    /// How the members' configurations are related.
    pub kind: StereoGroupKind,
    /// The member stereo elements; order carries no chemical meaning.
    pub members: Vec<StereoElementId>,
}

/// Relationship between the specified configurations of group members.
///
/// Group identifiers and member order are not chemical information. For a
/// non-absolute group the reference configuration may be inverted jointly at
/// every member without changing the relationship; inverting only some members
/// generally changes the represented diastereomer relationship. Separate groups
/// make independent choices. The kinds remain distinct even when they admit the
/// same pair of configurations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum StereoGroupKind {
    /// Every member has the specified absolute configuration.
    Absolute,
    /// Relative configuration only, without asserting purity or composition.
    Relative,
    /// An equal mixture of the represented configuration and its enantiomer.
    /// Standard CX AND groups do not specify this quantitative composition.
    Racemic,
    /// A mixture containing the correlated configurations; proportions unspecified.
    And,
    /// One of the correlated configurations, without specifying which one.
    Or,
}

impl<L: SlotLiveness> Graph<L> {
    /// Whether `atom` lies inside a cumulated chain: it has exactly two
    /// bonds, both double.
    pub(crate) fn is_cumulated_interior(&self, atom: AtomId) -> bool {
        let Some(mut bonds) = self.incident_bonds(atom) else {
            return false;
        };
        let (Some((_, first)), Some((_, second)), None) =
            (bonds.next(), bonds.next(), bonds.next())
        else {
            return false;
        };
        first.order == BondOrder::Double && second.order == BondOrder::Double
    }

    /// The atoms of the maximal cumulated chain through the double bond
    /// `bond`, from the end beyond `bond.a()` to the end beyond `bond.b()`;
    /// `[a, b]` for a double bond with no cumulated neighbor. `None` when
    /// `bond` is not double or the chain closes on itself.
    pub(crate) fn cumulated_chain(&self, bond: BondId) -> Option<Vec<AtomId>> {
        let focus = self.bond(bond)?;
        if focus.order != BondOrder::Double {
            return None;
        }
        let walk = |start: AtomId, from: AtomId| -> Option<Vec<AtomId>> {
            let mut atoms = vec![start];
            let (mut previous, mut current) = (from, start);
            while self.is_cumulated_interior(current) {
                let next = self
                    .neighbors(current)?
                    .find(|&neighbor| neighbor != previous)?;
                if next == start || atoms.len() > self.atom_count() {
                    return None;
                }
                atoms.push(next);
                (previous, current) = (current, next);
            }
            Some(atoms)
        };
        let mut chain = walk(focus.a(), focus.b())?;
        let forward = walk(focus.b(), focus.a())?;
        if forward.iter().any(|atom| chain.contains(atom)) {
            return None;
        }
        chain.reverse();
        chain.extend(forward);
        Some(chain)
    }

    /// The ends of the cumulated chain whose middle atom is `center`, each
    /// with its chain neighbor, in chain order: `Some` when the chain has an
    /// even number of double bonds, as an allene does.
    pub(crate) fn allene_chain_ends(&self, center: AtomId) -> Option<[(AtomId, AtomId); 2]> {
        if !self.is_cumulated_interior(center) {
            return None;
        }
        let (bond, _) = self.incident_bonds(center)?.next()?;
        let chain = self.cumulated_chain(bond)?;
        let middle = (chain.len() - 1) / 2;
        (chain.len() % 2 == 1 && chain[middle] == center).then(|| chain_ends(&chain))
    }

    /// The ends of the cumulated chain whose middle bond is `bond`, each with
    /// its chain neighbor, in chain order: `Some` when the chain has an odd
    /// number, at least three, of double bonds, as a butatriene does.
    pub(crate) fn odd_cumulene_ends(&self, bond: BondId) -> Option<[(AtomId, AtomId); 2]> {
        let chain = self.cumulated_chain(bond)?;
        let focus = self.bond(bond)?;
        let middle = chain.len() / 2;
        (chain.len() >= 4
            && chain.len() % 2 == 0
            && focus.connects(chain[middle - 1], chain[middle]))
        .then(|| chain_ends(&chain))
    }

    /// The ends of a double-bond assertion's focus, `left` then `right`, each
    /// with the atom next to it on the way to the other: the endpoints of an
    /// ordinary double bond, or the ends of an odd cumulene whose middle
    /// bond is the focus. `None` when `left` and `right` are neither.
    pub(crate) fn double_bond_stereo_ends(
        &self,
        stereo: &DoubleBondStereo,
    ) -> Option<[(AtomId, AtomId); 2]> {
        let bond = self.bond(stereo.bond)?;
        if bond.connects(stereo.left, stereo.right) && stereo.left != stereo.right {
            return Some([(stereo.left, stereo.right), (stereo.right, stereo.left)]);
        }
        ordered_ends(
            self.odd_cumulene_ends(stereo.bond)?,
            stereo.left,
            stereo.right,
        )
    }

    /// The ends of an allene assertion's chain, `left` then `right`, each with
    /// its chain neighbor; `None` when they are not the ends of the cumulated
    /// chain centered at its center.
    pub(crate) fn allene_stereo_ends(
        &self,
        stereo: &AlleneStereo,
    ) -> Option<[(AtomId, AtomId); 2]> {
        ordered_ends(
            self.allene_chain_ends(stereo.center)?,
            stereo.left,
            stereo.right,
        )
    }
}

fn chain_ends(chain: &[AtomId]) -> [(AtomId, AtomId); 2] {
    let last = chain.len() - 1;
    [(chain[0], chain[1]), (chain[last], chain[last - 1])]
}

fn ordered_ends(
    ends: [(AtomId, AtomId); 2],
    left: AtomId,
    right: AtomId,
) -> Option<[(AtomId, AtomId); 2]> {
    let [first, second] = ends;
    if (first.0, second.0) == (left, right) {
        Some([first, second])
    } else if (first.0, second.0) == (right, left) {
        Some([second, first])
    } else {
        None
    }
}

impl StereoElementKind {
    /// The ends of a double-bond or allene assertion with their reference
    /// carriers, `left` first; `None` for other kinds.
    pub(crate) fn end_carriers(&self) -> Option<[(AtomId, StereoCarrier); 2]> {
        match self {
            Self::DoubleBond(DoubleBondStereo {
                left,
                right,
                left_carrier,
                right_carrier,
                ..
            })
            | Self::Allene(AlleneStereo {
                left,
                right,
                left_carrier,
                right_carrier,
                ..
            }) => Some([(*left, *left_carrier), (*right, *right_carrier)]),
            Self::Tetrahedral(_) | Self::Axis(_) => None,
        }
    }
}
