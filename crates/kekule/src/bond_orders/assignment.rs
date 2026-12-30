//! Bond orders, formal charges and hydrogen counts assigned from coordinates:
//! options, the typed result, and the operations on a molecule and on a
//! structure draft.
use std::collections::BTreeMap;
use std::fmt;

use crate::algorithms::{
    assign_orders_from_geometry, GeometryAlternative, GeometryAssignment, GeometryAtom,
    GeometryBond, GeometrySettings,
};
use crate::failure::{Countable, LengthMismatch, LimitExceeded, Resource};
use crate::math::Point3;
use crate::molecule::valence_model::rdkit_hydrogens_at_valence;
use crate::molecule::{Atom, BondOrder, Element, Graph, ImplicitHydrogens};
use crate::structure::Positions;
use crate::topology::{AtomIndex, BondIndex, EditMap, Topology, TopologyEditError};
use crate::units::{Angle, Length, ANGSTROM_PER_NM};

/// The [`Default`] bound of [`BondOrderOptions::max_search_states`].
///
/// A drug-like molecule needs some hundreds of states and a fused polycycle
/// of a hundred atoms some thousands.
pub const DEFAULT_BOND_ORDER_MAX_SEARCH_STATES: usize = 1 << 20;

/// The [`Default`] of [`BondOrderOptions::ambiguity_margin`].
pub const DEFAULT_BOND_ORDER_AMBIGUITY_MARGIN: f64 = 2.0;

/// The penalty of each implicit hydrogen under
/// [`HydrogenCompleteness::Incomplete`].
const INCOMPLETE_HYDROGEN_PENALTY: f64 = 8.0;

/// How much the penalty must fall when atoms may take implicit hydrogens
/// before [`HydrogenCompleteness::Auto`] reads hydrogens as incomplete: more
/// than a missing hydrogen costs. Over the Chemical Component Dictionary's
/// model coordinates with every hydrogen, this adds hydrogens to 0.06 % of
/// the components, and it finds 93 % of those that lack a fifth of theirs.
const INCOMPLETE_HYDROGEN_GAIN: f64 = 10.0;

/// What geometry weighs for an atom whose explicit hydrogens are all it
/// has: they decide its valence, and its geometry only chooses between the
/// assignments that fit them.
const COMPLETE_HYDROGEN_GEOMETRY_WEIGHT: f64 = 0.1;

/// Which hydrogens of the assigned atoms are atoms of the model.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum HydrogenCompleteness {
    /// Decided from the atoms: [`Self::Missing`] when none of them is a
    /// hydrogen, [`Self::PolarOnly`] when some are but no carbon holds one,
    /// and otherwise [`Self::Complete`], or [`Self::Incomplete`] when the
    /// complete reading must charge an atom or leave one without a valence
    /// and the geometry fits far better with hydrogens added, as it does for
    /// a tetrahedral carbon that lacks a hydrogen. The result reports which
    /// ([`BondOrderAssignment::hydrogens`]), and
    /// [`BondOrderIssue::HydrogensIncomplete`] for the last. Two neighbours
    /// that each lack a hydrogen read as a double bond: state
    /// [`Self::Incomplete`] where hydrogens are known to be missing. A
    /// hydroxyl group that lacks its hydrogen reads as an alkoxide, unless
    /// [`BondOrderOptions::with_hydroxyl_hydrogens_added`] says otherwise.
    #[default]
    Auto,
    /// Every hydrogen is an atom, so no atom takes implicit hydrogens.
    Complete,
    /// Hydrogens of atoms other than carbon are atoms; a carbon takes the
    /// implicit hydrogens its valence lacks.
    PolarOnly,
    /// Hydrogens are left out, so every atom takes the implicit hydrogens
    /// its valence lacks.
    Missing,
    /// Most hydrogens are atoms, but any atom may lack some. An implicit
    /// hydrogen is assigned only where no multiple bond or charge fits. The
    /// charge of an alkoxide does not fit an oxygen on a carbon that stands
    /// as a saturated one, by the directions of its bonds: it is a hydroxyl
    /// group. On a flat carbon, as in a phenolate, an enolate or a
    /// carboxylate, the oxygen keeps the charge.
    Incomplete,
}

/// Options of [`infer_bond_orders`], [`assign_bond_orders`] and
/// [`assign_listed_bond_orders`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BondOrderOptions {
    hydrogens: HydrogenCompleteness,
    total_charge: Option<i32>,
    ambiguity_margin: f64,
    max_search_states: usize,
    strong_acids_ionized: bool,
    hydroxyl_hydrogens_added: bool,
}

impl Default for BondOrderOptions {
    fn default() -> Self {
        Self {
            hydrogens: HydrogenCompleteness::Auto,
            total_charge: None,
            ambiguity_margin: DEFAULT_BOND_ORDER_AMBIGUITY_MARGIN,
            max_search_states: DEFAULT_BOND_ORDER_MAX_SEARCH_STATES,
            strong_acids_ionized: false,
            hydroxyl_hydrogens_added: false,
        }
    }
}

impl BondOrderOptions {
    /// Which hydrogens are atoms; [`HydrogenCompleteness::Auto`] by default.
    pub const fn hydrogens(&self) -> HydrogenCompleteness {
        self.hydrogens
    }

    /// Sets [`Self::hydrogens`].
    #[must_use]
    pub const fn with_hydrogens(mut self, hydrogens: HydrogenCompleteness) -> Self {
        self.hydrogens = hydrogens;
        self
    }

    /// The sum of formal charges the atoms in scope must have, metals and
    /// other atoms that keep their charge included; `None`, the default,
    /// leaves it free. When no assignment reaches it, the unconstrained one
    /// is returned with [`BondOrderIssue::TotalChargeUnreachable`].
    pub const fn total_charge(&self) -> Option<i32> {
        self.total_charge
    }

    /// Sets [`Self::total_charge`].
    #[must_use]
    pub const fn with_total_charge(mut self, total_charge: Option<i32>) -> Self {
        self.total_charge = total_charge;
        self
    }

    /// The penalty above the chosen assignment's within which other
    /// assignments are reported as [`BondOrderAssignment::alternatives`];
    /// [`DEFAULT_BOND_ORDER_AMBIGUITY_MARGIN`] by default. A penalty of one
    /// is a bond length one standard error (0.04 Å) outside the range of its
    /// order. Zero, a negative number or NaN reports none. An alternative
    /// that [`BondOrderAlternative::is_without_disputed_bonds`] is reported
    /// whatever its penalty and whatever the margin.
    pub const fn ambiguity_margin(&self) -> f64 {
        self.ambiguity_margin
    }

    /// Sets [`Self::ambiguity_margin`].
    #[must_use]
    pub const fn with_ambiguity_margin(mut self, ambiguity_margin: f64) -> Self {
        self.ambiguity_margin = ambiguity_margin;
        self
    }

    /// The most partial assignments the search may hold at once;
    /// [`DEFAULT_BOND_ORDER_MAX_SEARCH_STATES`] by default.
    pub const fn max_search_states(&self) -> usize {
        self.max_search_states
    }

    /// Sets [`Self::max_search_states`].
    #[must_use]
    pub const fn with_max_search_states(mut self, max_search_states: usize) -> Self {
        self.max_search_states = max_search_states;
        self
    }

    /// Whether the acids of phosphorus, sulfur, arsenic and selenium, and
    /// nitric acid, are assigned as their anions where hydrogens are
    /// missing; `false` by default. An oxygen whose only neighbor is one of
    /// these elements, or a nitrogen that holds three such oxygens and
    /// nothing else, and that may take implicit hydrogens, then takes -1
    /// where it would take a hydrogen: a phosphate monoester is the
    /// dianion, a sulfonate and a phosphate diester the anion, and a
    /// nitrogen with three oxygens nitrate. These acids are ionized in
    /// water at any pH a structure is determined at, the second hydrogen of
    /// a phosphate (pKa near 6.5) mostly so. An oxygen with a hydrogen atom
    /// or a stated charge keeps it, and so do carboxylic acids, nitro
    /// groups, nitrate esters and the oxygens that metals hold.
    pub const fn strong_acids_ionized(&self) -> bool {
        self.strong_acids_ionized
    }

    /// Sets [`Self::strong_acids_ionized`].
    #[must_use]
    pub const fn with_strong_acids_ionized(mut self, strong_acids_ionized: bool) -> Self {
        self.strong_acids_ionized = strong_acids_ionized;
        self
    }

    /// Whether [`HydrogenCompleteness::Auto`] reads the hydrogens as
    /// [incomplete](HydrogenCompleteness::Incomplete) when the complete
    /// reading makes an alkoxide of a hydroxyl group: an oxygen without a
    /// hydrogen atom whose one neighbor is a carbon that stands as a
    /// saturated one, by the directions of its bonds; `false` by default.
    /// The oxygen then takes an implicit hydrogen, and the result reports
    /// [`BondOrderIssue::HydrogensIncomplete`].
    ///
    /// Set it for a deposited model. A model with hydrogen atoms often
    /// lacks those of hydroxyl groups, whose positions the data seldom
    /// show, and hardly ever means an alkoxide. It is off by default
    /// because, when every hydrogen is an atom, such an oxygen is an
    /// alkoxide, and the atoms alone do not say which is the case.
    ///
    /// It decides nothing where the hydrogens are stated
    /// ([`Self::with_hydrogens`]), where no carbon holds a hydrogen atom,
    /// or for an oxygen on a flat carbon, as in a phenolate or an enolate.
    pub const fn hydroxyl_hydrogens_added(&self) -> bool {
        self.hydroxyl_hydrogens_added
    }

    /// Sets [`Self::hydroxyl_hydrogens_added`].
    #[must_use]
    pub const fn with_hydroxyl_hydrogens_added(mut self, hydroxyl_hydrogens_added: bool) -> Self {
        self.hydroxyl_hydrogens_added = hydroxyl_hydrogens_added;
        self
    }
}

/// One atom's assigned state, with the geometry it was read from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AssignedAtom<A = AtomIndex> {
    atom: A,
    element: Element,
    formal_charge: i8,
    implicit_hydrogens: u8,
    neighbors: usize,
    pyramidality: Option<f64>,
    angle: Option<f64>,
}

impl<A: Copy> AssignedAtom<A> {
    /// The atom.
    pub const fn atom(&self) -> A {
        self.atom
    }

    /// Its element.
    pub const fn element(&self) -> Element {
        self.element
    }

    /// The assigned formal charge.
    pub const fn formal_charge(&self) -> i8 {
        self.formal_charge
    }

    /// The assigned implicit hydrogens: those the atom has beyond its
    /// hydrogen neighbors.
    pub const fn implicit_hydrogens(&self) -> u8 {
        self.implicit_hydrogens
    }

    /// The number of its bonded neighbors, hydrogens and metals included.
    pub const fn neighbors(&self) -> usize {
        self.neighbors
    }

    /// How far an atom with three neighbors is from their plane: zero when
    /// flat, one at tetrahedral angles. `None` for another number of
    /// neighbors, or when two of them coincide.
    pub const fn pyramidality(&self) -> Option<f64> {
        self.pyramidality
    }

    /// The angle between the bonds of an atom with two neighbors.
    pub fn angle(&self) -> Option<Angle> {
        self.angle.map(Angle::from_degrees)
    }
}

/// One bond's assigned order, with its length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AssignedBond<B = BondIndex> {
    bond: B,
    order: BondOrder,
    length: f64,
}

impl<B: Copy> AssignedBond<B> {
    /// The bond.
    pub const fn bond(&self) -> B {
        self.bond
    }

    /// The assigned order: single, double or triple.
    pub const fn order(&self) -> BondOrder {
        self.order
    }

    /// The distance between its atoms.
    pub fn length(&self) -> Length {
        Length::from_angstrom(self.length)
    }
}

/// Another assignment within [`BondOrderOptions::ambiguity_margin`] of the
/// chosen one: a tautomer, another protonation state, or another total
/// charge. One more is listed whatever its penalty: the assignment
/// [`Self::is_without_disputed_bonds`].
#[derive(Debug, Clone, PartialEq)]
pub struct BondOrderAlternative<A = AtomIndex, B = BondIndex> {
    without_disputed_bonds: bool,
    penalty: f64,
    atoms: Vec<AssignedAtom<A>>,
    bonds: Vec<AssignedBond<B>>,
}

impl<A, B> BondOrderAlternative<A, B> {
    /// Its penalty less the chosen assignment's; never negative.
    pub const fn penalty(&self) -> f64 {
        self.penalty
    }

    /// Whether this is the assignment in which no bond between two carbons
    /// is multiple where its length and the shape of its atoms disagree.
    /// The chosen assignment has such a bond where one is as short as a
    /// double or triple bond between carbons whose other bonds stand as a
    /// saturated carbon's do, as short as a triple bond between carbons
    /// whose bonds are not in line, or as long as a single bond (1.48 Å or
    /// more) between carbons that lie flat. Deposited models have all
    /// three: a restraint that was too short, or a group refined flat.
    /// Geometry alone cannot tell such a model from the molecule it shows,
    /// so the reading with these bonds single is listed even when its
    /// penalty is beyond the margin. It is listed only where atoms take
    /// implicit hydrogens.
    pub const fn is_without_disputed_bonds(&self) -> bool {
        self.without_disputed_bonds
    }

    /// The atoms whose charge or implicit hydrogens differ from the chosen
    /// assignment's, with the state they have here.
    pub fn atoms(&self) -> &[AssignedAtom<A>] {
        &self.atoms
    }

    /// The bonds whose order differs from the chosen assignment's, with the
    /// order they have here.
    pub fn bonds(&self) -> &[AssignedBond<B>] {
        &self.bonds
    }
}

/// A finding of bond order assignment that the caller should know of.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum BondOrderIssue<A = AtomIndex> {
    /// No bond orders, charge and hydrogen count give the atom a valence its
    /// element allows, as for a carbon with five neighbors or, when
    /// hydrogens are complete, a carbon with three single bonds. It keeps a
    /// formal charge of zero and the orders that fit its neighbors.
    AtomUnresolved {
        /// The atom.
        atom: A,
        /// Its element.
        element: Element,
    },
    /// No assignment has the total charge the options ask for, so the
    /// result is the unconstrained one.
    TotalChargeUnreachable {
        /// The total charge asked for.
        requested: i32,
        /// The total charge of the result.
        assigned: i32,
    },
    /// Under [`HydrogenCompleteness::Auto`], the hydrogen atoms do not
    /// account for the geometry, or a hydroxyl group lacks its hydrogen
    /// and [`BondOrderOptions::with_hydroxyl_hydrogens_added`] is set, so
    /// atoms took implicit hydrogens
    /// ([`HydrogenCompleteness::Incomplete`]). State
    /// [`HydrogenCompleteness::Complete`] when every hydrogen is an atom.
    HydrogensIncomplete,
}

/// Writes the issue as one or two sentences, such as `Atom 7 (C) has no
/// valence its element allows. Check its bonds and hydrogens.`
impl<A: fmt::Display> fmt::Display for BondOrderIssue<A> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AtomUnresolved { atom, element } => write!(
                formatter,
                "Atom {atom} ({element}) has no valence its element allows. Check its bonds and \
                 hydrogens."
            ),
            Self::TotalChargeUnreachable {
                requested,
                assigned,
            } => write!(
                formatter,
                "No assignment has a total charge of {requested}. The result has {assigned}."
            ),
            Self::HydrogensIncomplete => formatter.write_str(
                "The hydrogen atoms do not account for the geometry. Atoms took implicit hydrogens.",
            ),
        }
    }
}

/// Bond orders, formal charges and hydrogen counts assigned from
/// coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct BondOrderAssignment<A = AtomIndex, B = BondIndex> {
    atoms: Vec<AssignedAtom<A>>,
    bonds: Vec<AssignedBond<B>>,
    coordination_bonds: Vec<B>,
    alternatives: Vec<BondOrderAlternative<A, B>>,
    issues: Vec<BondOrderIssue<A>>,
    hydrogens: HydrogenCompleteness,
    penalty: f64,
}

impl<A: Copy, B: Copy> BondOrderAssignment<A, B> {
    /// The atoms that were assigned a charge and a hydrogen count, in atom
    /// order: the non-metal atoms in scope that form covalent bonds.
    /// Hydrogens, metals and noble gases are not among them and keep their
    /// state.
    pub fn atoms(&self) -> &[AssignedAtom<A>] {
        &self.atoms
    }

    /// The bonds that were assigned an order, in bond order: the single,
    /// double and triple bonds between two non-metal atoms in scope.
    pub fn bonds(&self) -> &[AssignedBond<B>] {
        &self.bonds
    }

    /// The bonds between a metal and an atom in scope, in bond order. They
    /// keep their order: coordination is never made covalent, and a donor
    /// atom whose bonds to metals are dative or of order zero is assigned
    /// the charge of its anion where its valence asks for one.
    pub fn coordination_bonds(&self) -> &[B] {
        &self.coordination_bonds
    }

    /// Other assignments within [`BondOrderOptions::ambiguity_margin`],
    /// most plausible first. Resonance forms of the chosen assignment are
    /// not among them: each differs in some atom's hydrogens or in the total
    /// charge.
    pub fn alternatives(&self) -> &[BondOrderAlternative<A, B>] {
        &self.alternatives
    }

    /// What the caller should know of: atoms without a valence, a total
    /// charge that was not reached, and hydrogens found incomplete.
    pub fn issues(&self) -> &[BondOrderIssue<A>] {
        &self.issues
    }

    /// The atoms no assignment gives a valence, in atom order; see
    /// [`BondOrderIssue::AtomUnresolved`].
    pub fn unresolved_atoms(&self) -> impl Iterator<Item = A> + '_ {
        self.issues.iter().filter_map(|issue| match issue {
            BondOrderIssue::AtomUnresolved { atom, .. } => Some(*atom),
            _ => None,
        })
    }

    /// How the hydrogens were read; never [`HydrogenCompleteness::Auto`].
    pub const fn hydrogens(&self) -> HydrogenCompleteness {
        self.hydrogens
    }

    /// The penalty of the assignment: zero when every bond length, angle and
    /// plane fits the orders and no atom is charged.
    pub const fn penalty(&self) -> f64 {
        self.penalty
    }

    /// The sum of the assigned formal charges.
    pub fn assigned_charge(&self) -> i32 {
        self.atoms
            .iter()
            .map(|atom| i32::from(atom.formal_charge))
            .sum()
    }
}

/// Failure to assign bond orders from coordinates.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BondOrderError {
    /// `positions` does not hold one position per atom.
    PositionCountMismatch(LengthMismatch),
    /// The atom at this place in the listed atoms is not an atom of the
    /// structure draft, or is listed twice.
    InvalidAtom {
        /// The place of the atom in the listed atoms.
        index: usize,
    },
    /// The search held more partial assignments than
    /// [`BondOrderOptions::max_search_states`]. Raise the limit, or assign
    /// the molecule in parts.
    SearchLimit(LimitExceeded),
    /// The topology editor rejected an assigned order, or the topology with
    /// the assignment cannot be finished; see the source.
    Topology(TopologyEditError),
}

impl fmt::Display for BondOrderError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PositionCountMismatch(error) => error.fmt(formatter),
            Self::InvalidAtom { index } => write!(
                formatter,
                "Listed atom {} is not in the topology, or is listed twice.",
                index + 1
            ),
            Self::SearchLimit(_) => formatter
                .write_str("Bond order assignment exceeds its search limit. Raise the limit."),
            Self::Topology(_) => {
                formatter.write_str("Cannot apply the assigned bond orders and charges.")
            }
        }
    }
}

impl std::error::Error for BondOrderError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::PositionCountMismatch(_) | Self::InvalidAtom { .. } => None,
            Self::SearchLimit(error) => Some(error),
            Self::Topology(error) => Some(error),
        }
    }
}

/// One atom handed to assignment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SiteAtom {
    pub(crate) element: Element,
    /// The position in ångström.
    pub(crate) position: [f64; 3],
    /// Whether the atom is in scope. An atom out of scope only anchors the
    /// bonds that atoms in scope have to it.
    pub(crate) in_scope: bool,
    /// The formal charge it has now.
    pub(crate) charge: i8,
    /// A charge the source states, which assignment keeps.
    pub(crate) stated_charge: Option<i8>,
}

/// One bond handed to assignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SiteBond {
    pub(crate) atoms: [usize; 2],
    pub(crate) order: BondOrder,
    /// Whether the order is one to keep, as an order its source states is.
    pub(crate) fixed: bool,
}

/// What assignment found, by the indices of the atoms and bonds handed in.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SiteAssignment {
    output: GeometryAssignment,
    /// Whether each bond's order was assigned.
    open: Vec<bool>,
    hydrogens: HydrogenCompleteness,
    assumed_incomplete: bool,
    requested_charge: Option<i32>,
    margin: f64,
}

impl SiteAssignment {
    /// Whether the atom was assigned a charge and a hydrogen count.
    pub(crate) fn is_assigned(&self, atom: usize) -> bool {
        self.output.assigned[atom]
    }

    /// The charge of the atom.
    pub(crate) fn charge(&self, atom: usize) -> i8 {
        self.output.charges[atom]
    }

    /// The implicit hydrogens of an assigned atom.
    pub(crate) fn implicit_hydrogens(&self, atom: usize) -> u8 {
        self.output.hydrogens[atom]
    }

    /// Whether no assignment gives the atom a valence.
    pub(crate) fn is_unresolved(&self, atom: usize) -> bool {
        self.output.unresolved.contains(&atom)
    }

    /// The number of other assignments within the margin.
    pub(crate) fn alternative_count(&self) -> usize {
        self.output
            .alternatives
            .iter()
            .filter(|alternative| alternative.penalty <= self.margin)
            .count()
    }

    /// The assigned order of the bond, or `None` when it keeps its own.
    pub(crate) fn order(&self, bond: usize) -> Option<BondOrder> {
        self.open[bond].then(|| order_of(self.output.orders[bond]))
    }

    /// The result with the caller's identifiers.
    pub(crate) fn report<A: Copy, B: Copy>(
        &self,
        atoms: &[SiteAtom],
        bonds: &[SiteBond],
        atom_id: impl Fn(usize) -> A,
        bond_id: impl Fn(usize) -> B,
    ) -> BondOrderAssignment<A, B> {
        let output = &self.output;
        let assigned_atom = |atom: usize, charge: i8, hydrogens: u8| AssignedAtom {
            atom: atom_id(atom),
            element: atoms[atom].element,
            formal_charge: charge,
            implicit_hydrogens: hydrogens,
            neighbors: output.shapes[atom].neighbours,
            pyramidality: output.shapes[atom].pyramidality,
            angle: output.shapes[atom].angle,
        };
        let assigned_bond = |bond: usize, order: u8| AssignedBond {
            bond: bond_id(bond),
            order: order_of(order),
            length: output.lengths[bond],
        };
        let assigned = (0..atoms.len())
            .filter(|&atom| output.assigned[atom])
            .map(|atom| assigned_atom(atom, output.charges[atom], output.hydrogens[atom]))
            .collect::<Vec<_>>();
        let mut issues = Vec::new();
        if self.assumed_incomplete {
            issues.push(BondOrderIssue::HydrogensIncomplete);
        }
        if let Some(requested) = self.requested_charge.filter(|_| !output.total_charge_met) {
            issues.push(BondOrderIssue::TotalChargeUnreachable {
                requested,
                assigned: (0..atoms.len())
                    .filter(|&atom| atoms[atom].in_scope)
                    .map(|atom| i32::from(output.charges[atom]))
                    .sum(),
            });
        }
        issues.extend(
            output
                .unresolved
                .iter()
                .map(|&atom| BondOrderIssue::AtomUnresolved {
                    atom: atom_id(atom),
                    element: atoms[atom].element,
                }),
        );
        BondOrderAssignment {
            atoms: assigned,
            bonds: (0..bonds.len())
                .filter(|&bond| self.open[bond])
                .map(|bond| assigned_bond(bond, output.orders[bond]))
                .collect(),
            coordination_bonds: bonds
                .iter()
                .enumerate()
                .filter(|(_, bond)| {
                    let [a, b] = bond.atoms.map(|atom| &atoms[atom]);
                    (a.element.is_metal() && b.in_scope) || (b.element.is_metal() && a.in_scope)
                })
                .map(|(bond, _)| bond_id(bond))
                .collect(),
            alternatives: output
                .alternatives
                .iter()
                .map(|alternative: &GeometryAlternative| BondOrderAlternative {
                    without_disputed_bonds: alternative.disputed,
                    penalty: alternative.penalty.max(0.0),
                    atoms: alternative
                        .atoms
                        .iter()
                        .map(|&(atom, charge, hydrogens)| assigned_atom(atom, charge, hydrogens))
                        .collect(),
                    bonds: alternative
                        .bonds
                        .iter()
                        .map(|&(bond, order)| assigned_bond(bond, order))
                        .collect(),
                })
                .collect(),
            issues,
            hydrogens: self.hydrogens,
            penalty: output.penalty,
        }
    }
}

const fn order_of(order: u8) -> BondOrder {
    match order {
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        _ => BondOrder::Single,
    }
}

/// The valence a bond of `order` adds to each of its atoms.
pub(crate) const fn kept_valence(order: BondOrder) -> u8 {
    match order {
        BondOrder::Zero | BondOrder::Dative => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}

/// How [`HydrogenCompleteness::Auto`] reads the hydrogens of the atoms.
fn detect_hydrogens(atoms: &[SiteAtom], bonds: &[SiteBond]) -> HydrogenCompleteness {
    let is_hydrogen = |atom: usize| atoms[atom].element == Element::H;
    if !(0..atoms.len()).any(|atom| atoms[atom].in_scope && is_hydrogen(atom)) {
        return HydrogenCompleteness::Missing;
    }
    let carbons = atoms
        .iter()
        .any(|atom| atom.in_scope && atom.element == Element::C);
    let on_carbon = bonds.iter().any(|bond| {
        let [a, b] = bond.atoms;
        (is_hydrogen(a) && atoms[b].element == Element::C)
            || (is_hydrogen(b) && atoms[a].element == Element::C)
    });
    if carbons && !on_carbon {
        HydrogenCompleteness::PolarOnly
    } else {
        HydrogenCompleteness::Complete
    }
}

fn hydrogen_penalty(hydrogens: HydrogenCompleteness, element: Element) -> f64 {
    match hydrogens {
        HydrogenCompleteness::Missing => 0.0,
        HydrogenCompleteness::PolarOnly if element == Element::C => 0.0,
        HydrogenCompleteness::Incomplete => INCOMPLETE_HYDROGEN_PENALTY,
        _ => f64::INFINITY,
    }
}

/// Assigns orders to the single, double and triple bonds between non-metal
/// atoms in scope, and charges and hydrogen counts to those atoms.
///
/// Positions are finite, as every owner of positions keeps them.
///
/// # Errors
///
/// [`BondOrderError::SearchLimit`].
pub(crate) fn assign_sites(
    atoms: &[SiteAtom],
    bonds: &[SiteBond],
    options: &BondOrderOptions,
) -> Result<SiteAssignment, BondOrderError> {
    debug_assert!(atoms
        .iter()
        .all(|atom| atom.position.iter().all(|value| value.is_finite())));
    let open = bonds
        .iter()
        .map(|bond| {
            let [a, b] = bond.atoms.map(|atom| &atoms[atom]);
            !bond.fixed
                && a.in_scope
                && b.in_scope
                && !a.element.is_metal()
                && !b.element.is_metal()
                && matches!(
                    bond.order,
                    BondOrder::Single | BondOrder::Double | BondOrder::Triple
                )
        })
        .collect::<Vec<_>>();
    let kernel_bonds = bonds
        .iter()
        .zip(&open)
        .map(|(bond, &open)| {
            let order = if open {
                GeometryBond::Open
            } else {
                GeometryBond::Fixed(kept_valence(bond.order))
            };
            (bond.atoms, order)
        })
        .collect::<Vec<_>>();
    let settings = GeometrySettings {
        total_charge: options.total_charge,
        margin: options.ambiguity_margin,
        max_states: options.max_search_states,
        ionize_oxoacids: options.strong_acids_ionized,
    };
    let run = |hydrogens: HydrogenCompleteness, geometry_decides: bool| {
        let kernel_atoms = atoms
            .iter()
            .map(|atom| {
                let hydrogen_penalty = hydrogen_penalty(hydrogens, atom.element);
                GeometryAtom {
                    z: atom.element.atomic_number(),
                    position: Point3::new(atom.position[0], atom.position[1], atom.position[2]),
                    assign: atom.in_scope,
                    // An atom out of scope is no part of the total charge.
                    charge: if atom.in_scope { atom.charge } else { 0 },
                    stated_charge: atom.stated_charge,
                    hydrogen_penalty,
                    geometry_weight: if hydrogen_penalty.is_infinite() && !geometry_decides {
                        COMPLETE_HYDROGEN_GEOMETRY_WEIGHT
                    } else {
                        1.0
                    },
                }
            })
            .collect::<Vec<_>>();
        assign_orders_from_geometry(&kernel_atoms, &kernel_bonds, &settings).map_err(|limit| {
            BondOrderError::SearchLimit(LimitExceeded::new(
                Resource::SearchStates,
                options.max_search_states,
                limit.states,
            ))
        })
    };
    let (mut hydrogens, automatic) = match options.hydrogens {
        HydrogenCompleteness::Auto => (detect_hydrogens(atoms, bonds), true),
        stated => (stated, false),
    };
    let mut output = run(hydrogens, false)?;
    let mut assumed_incomplete = false;
    // A complete reading without a charge or an unresolved atom stands: a
    // strained geometry alone adds no hydrogens.
    let strained = !output.unresolved.is_empty()
        || atoms.iter().enumerate().any(|(index, atom)| {
            output.assigned[index] && atom.stated_charge.is_none() && output.charges[index] != 0
        });
    if automatic && hydrogens == HydrogenCompleteness::Complete && strained {
        // The same geometry with and without hydrogens to add, both at the
        // weight that lets geometry decide. A search limit here leaves the
        // complete reading.
        let complete = run(HydrogenCompleteness::Complete, true);
        let incomplete = run(HydrogenCompleteness::Incomplete, true);
        if let (Ok(complete), Ok(incomplete)) = (complete, incomplete) {
            let added = incomplete.hydrogens.iter().any(|&count| count > 0);
            let fits = complete.penalty - incomplete.penalty > INCOMPLETE_HYDROGEN_GAIN;
            // A hydroxyl group that the complete reading charges and the
            // incomplete one gives its hydrogen, where the caller says that
            // models lack those. A carbonyl group on a carbon that a model
            // leaves pyramidal is not looked at: over the dictionary's model
            // coordinates it is a carbonyl group.
            let hydroxyl = options.hydroxyl_hydrogens_added
                && incomplete.bare_hydroxyls.iter().any(|&oxygen| {
                    complete.charges[oxygen] < 0
                        && incomplete.charges[oxygen] == 0
                        && incomplete.hydrogens[oxygen] > 0
                });
            if added && (fits || hydroxyl) {
                output = incomplete;
                hydrogens = HydrogenCompleteness::Incomplete;
                assumed_incomplete = true;
            }
        }
    }
    Ok(SiteAssignment {
        output,
        open,
        hydrogens,
        assumed_incomplete,
        requested_charge: options.total_charge,
        margin: options.ambiguity_margin,
    })
}

/// The declaration that gives `atom` exactly `hydrogens` implicit hydrogens
/// at `charge` and bond valence `valence`: the inferred one when the atom
/// infers its count and the valence model infers this one.
pub(crate) fn hydrogen_declaration(
    atom: &Atom,
    charge: i8,
    valence: usize,
    hydrogens: u8,
) -> ImplicitHydrogens {
    let assigned = atom.clone().with_formal_charge(charge);
    if atom.hydrogens().is_inferred()
        && rdkit_hydrogens_at_valence(&assigned, valence, valence > 0) == Some(hydrogens)
    {
        ImplicitHydrogens::Inferred
    } else {
        ImplicitHydrogens::Fixed(hydrogens)
    }
}

/// The atoms and bonds of a molecule graph as sites, with its atom and bond
/// IDs in site order.
struct GraphSites {
    atoms: Vec<SiteAtom>,
    bonds: Vec<SiteBond>,
    atom_ids: Vec<AtomIndex>,
    bond_ids: Vec<BondIndex>,
}

fn graph_sites(graph: &Graph, positions: &Positions) -> Result<GraphSites, BondOrderError> {
    if positions.len() != graph.atom_count() {
        return Err(BondOrderError::PositionCountMismatch(LengthMismatch::new(
            Countable::Position,
            graph.atom_count(),
            positions.len(),
        )));
    }
    let mut index = BTreeMap::new();
    let mut atoms = Vec::with_capacity(graph.atom_count());
    let mut atom_ids = Vec::with_capacity(graph.atom_count());
    for (dense, (id, atom)) in graph.atoms().enumerate() {
        let point = positions
            .get(dense)
            .map(|position| position.scaled(ANGSTROM_PER_NM))
            .expect("one position in a length unit per atom");
        let position = [point.x, point.y, point.z];
        index.insert(id, dense);
        atom_ids.push(id);
        atoms.push(SiteAtom {
            element: atom.element(),
            position,
            in_scope: true,
            charge: atom.formal_charge(),
            stated_charge: None,
        });
    }
    let mut bonds = Vec::with_capacity(graph.bond_count());
    let mut bond_ids = Vec::with_capacity(graph.bond_count());
    for (id, bond) in graph.bonds() {
        bond_ids.push(id);
        bonds.push(SiteBond {
            atoms: [index[&bond.a()], index[&bond.b()]],
            order: bond.order(),
            fixed: false,
        });
    }
    Ok(GraphSites {
        atoms,
        bonds,
        atom_ids,
        bond_ids,
    })
}

/// Infers bond orders, formal charges and hydrogen counts from coordinates
/// without changing the molecule.
///
/// The molecule supplies elements and connectivity. The order of every
/// single, double and triple bond between two non-metal atoms is assigned
/// anew, with the formal charge and implicit hydrogens of those atoms; the
/// orders, charges and hydrogen declarations they have do not count. Bonds
/// to metals, dative and zero-order bonds keep their order, and hydrogens,
/// metals and noble gases their state. No radical is assigned: an atom that
/// would need one is reported as
/// [unresolved](BondOrderIssue::AtomUnresolved).
///
/// `positions` must be dense and follow the molecule's atom iteration order.
/// See the [module documentation](crate::bond_orders) for the method and
/// its accuracy.
///
/// # Errors
///
/// - [`BondOrderError::PositionCountMismatch`] when `positions` does not
///   hold one position per atom.
/// - [`BondOrderError::SearchLimit`] when the search exceeds
///   [`BondOrderOptions::max_search_states`].
pub fn infer_bond_orders(
    molecule: &Topology,
    positions: &Positions,
    options: &BondOrderOptions,
) -> Result<BondOrderAssignment, BondOrderError> {
    let sites = graph_sites(molecule.graph(), positions)?;
    let assignment = assign_sites(&sites.atoms, &sites.bonds, options)?;
    Ok(assignment.report(
        &sites.atoms,
        &sites.bonds,
        |atom| sites.atom_ids[atom],
        |bond| sites.bond_ids[bond],
    ))
}

/// Assigns bond orders, formal charges and hydrogen counts from coordinates
/// to a molecule, as [`infer_bond_orders`] infers them: a new topology, its
/// [`EditMap`] from `molecule`, and the assignment.
///
/// An assigned atom keeps an inferred hydrogen declaration where the valence
/// model infers the assigned count, and otherwise has it fixed. Stereo that
/// a changed order invalidates is pruned, as for any edit of a bond order.
/// Atoms and bonds keep their indices, so the assignment names both
/// molecules' atoms and bonds.
///
/// `positions` must be dense and follow the molecule's atom iteration order.
///
/// # Errors
///
/// The errors of [`infer_bond_orders`], and [`BondOrderError::Topology`]
/// when the edit rejects an assigned order or cannot be finished.
pub fn assign_bond_orders(
    molecule: &Topology,
    positions: &Positions,
    options: &BondOrderOptions,
) -> Result<(Topology, EditMap, BondOrderAssignment), BondOrderError> {
    let sites = graph_sites(molecule.graph(), positions)?;
    let assignment = assign_sites(&sites.atoms, &sites.bonds, options)?;
    let mut staged = molecule.edit();
    let mut valence = vec![0_usize; sites.atoms.len()];
    for (index, bond) in sites.bonds.iter().enumerate() {
        let order = assignment.order(index).unwrap_or(bond.order);
        if assignment.order(index).is_some() {
            staged
                .set_bond_order(sites.bond_ids[index], order)
                .map_err(BondOrderError::Topology)?;
        }
        for atom in bond.atoms {
            valence[atom] += usize::from(kept_valence(order));
        }
    }
    for (index, &id) in sites.atom_ids.iter().enumerate() {
        if !assignment.is_assigned(index) {
            continue;
        }
        let charge = assignment.charge(index);
        let hydrogens = assignment.implicit_hydrogens(index);
        let mut atom = staged
            .atom_mut(id)
            .expect("the atoms of the molecule it was started from");
        let declaration = hydrogen_declaration(&atom, charge, valence[index], hydrogens);
        atom.set_formal_charge(charge);
        atom.set_hydrogens(declaration);
    }
    let (published, map) = staged.publish().map_err(BondOrderError::Topology)?;
    let report = assignment.report(
        &sites.atoms,
        &sites.bonds,
        |atom| sites.atom_ids[atom],
        |bond| sites.bond_ids[bond],
    );
    Ok((published, map, report))
}

/// Assigns bond orders, formal charges and hydrogen counts from coordinates
/// to the listed atoms of a topology, as [`infer_bond_orders`] infers them
/// for a molecule: a new topology, its [`EditMap`] from `topology`, and the
/// assignment, which names both topologies' atoms and bonds.
///
/// `atoms` is the scope: a residue without a template, a ligand, or every
/// atom of the topology. Bonds between two listed atoms are assigned; a bond
/// from a listed atom to another atom keeps its order and counts toward the
/// listed atom's valence, as the peptide bonds of a modified residue do.
/// [`BondOrderOptions::total_charge`] is the charge of the listed atoms.
///
/// `positions` must be dense and follow the topology's atom iteration order.
///
/// # Errors
///
/// - [`BondOrderError::PositionCountMismatch`] when `positions` does not
///   hold one position per atom.
/// - [`BondOrderError::InvalidAtom`] for a listed atom that is not in the
///   topology or is listed twice.
/// - [`BondOrderError::SearchLimit`], as for [`infer_bond_orders`].
/// - [`BondOrderError::Topology`] when the edit rejects an assigned order or
///   cannot be finished.
pub fn assign_listed_bond_orders(
    topology: &Topology,
    positions: &Positions,
    atoms: &[AtomIndex],
    options: &BondOrderOptions,
) -> Result<(Topology, EditMap, BondOrderAssignment<AtomIndex, BondIndex>), BondOrderError> {
    let graph = topology.graph();
    if positions.len() != graph.atom_count() {
        return Err(BondOrderError::PositionCountMismatch(LengthMismatch::new(
            Countable::Position,
            graph.atom_count(),
            positions.len(),
        )));
    }
    let dense: BTreeMap<_, _> = (graph.atom_ids().enumerate())
        .map(|(dense, id)| (id, dense))
        .collect();
    let mut index = BTreeMap::new();
    let mut atom_ids = Vec::with_capacity(atoms.len());
    let mut sites = Vec::with_capacity(atoms.len());
    let site = |id: AtomIndex, in_scope: bool| {
        let atom = graph.atom(id)?;
        let point = positions.get(*dense.get(&id)?)?.scaled(ANGSTROM_PER_NM);
        Some(SiteAtom {
            element: atom.element(),
            position: [point.x, point.y, point.z],
            in_scope,
            charge: atom.formal_charge(),
            stated_charge: None,
        })
    };
    for (listed, &id) in atoms.iter().enumerate() {
        let invalid = BondOrderError::InvalidAtom { index: listed };
        let atom = site(id, true).ok_or_else(|| invalid.clone())?;
        if index.insert(id, sites.len()).is_some() {
            return Err(invalid);
        }
        atom_ids.push(id);
        sites.push(atom);
    }
    let mut bond_ids = Vec::new();
    let mut bonds = Vec::new();
    for (id, bond) in graph.bonds() {
        let (a, b) = (bond.a(), bond.b());
        if !index.contains_key(&a) && !index.contains_key(&b) {
            continue;
        }
        for end in [a, b] {
            if let std::collections::btree_map::Entry::Vacant(entry) = index.entry(end) {
                let atom = site(end, false).expect("a bonded atom of the draft has a position");
                entry.insert(sites.len());
                atom_ids.push(end);
                sites.push(atom);
            }
        }
        bond_ids.push(id);
        bonds.push(SiteBond {
            atoms: [index[&a], index[&b]],
            order: bond.order(),
            fixed: false,
        });
    }
    let assignment = assign_sites(&sites, &bonds, options)?;
    let mut staged = topology.edit();
    let mut valence = vec![0_usize; sites.len()];
    for (bond, site) in bonds.iter().enumerate() {
        let order = assignment.order(bond).unwrap_or(site.order);
        if assignment.order(bond).is_some() {
            staged
                .set_bond_order(bond_ids[bond], order)
                .map_err(BondOrderError::Topology)?;
        }
        for atom in site.atoms {
            valence[atom] += usize::from(kept_valence(order));
        }
    }
    // Orders first: a changed order trades the fixed hydrogens of its atoms,
    // and the replaced atom then states the assigned count.
    for (atom, &id) in atom_ids.iter().enumerate() {
        if !assignment.is_assigned(atom) {
            continue;
        }
        let charge = assignment.charge(atom);
        let hydrogens = assignment.implicit_hydrogens(atom);
        // The declaration the atom had before its orders changed.
        let before = graph.atom(id).expect("a listed atom of the topology");
        let declaration = hydrogen_declaration(before, charge, valence[atom], hydrogens);
        let mut atom = staged
            .atom_mut(id)
            .expect("the atoms of the topology it was started from");
        atom.set_formal_charge(charge);
        atom.set_hydrogens(declaration);
    }
    let (published, map) = staged.publish().map_err(BondOrderError::Topology)?;
    let report = assignment.report(&sites, &bonds, |atom| atom_ids[atom], |bond| bond_ids[bond]);
    Ok((published, map, report))
}
