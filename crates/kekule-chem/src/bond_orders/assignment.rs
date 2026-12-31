//! Bond orders, formal charges and hydrogen counts assigned from coordinates:
//! options, the typed result, and the operations on a molecule and on a
//! structure draft.
use std::collections::BTreeMap;
use std::fmt;

use crate::bond_orders::{
    assign_orders_from_geometry, GeometryAlternative, GeometryAssignment, GeometryAtom,
    GeometryBond, GeometrySettings,
};
use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::{Countable, LengthMismatch, LimitExceeded, Resource};
use kekule_core::math::Point3;
use kekule_core::molecule::valence_model::rdkit_hydrogens_at_valence;
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::structure::Positions;
use kekule_core::topology::{AtomIndex, BondIndex, EditMap, Topology};
use kekule_core::units::{Angle, Length, ANGSTROM_PER_NM};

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
    /// [`BondOrderOptions::hydroxyl_hydrogens_added`] says otherwise.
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
    /// Which hydrogens are atoms; [`HydrogenCompleteness::Auto`] by default.
    pub hydrogens: HydrogenCompleteness,
    /// The sum of formal charges the atoms in scope must have, metals and
    /// other atoms that keep their charge included; `None`, the default,
    /// leaves it free. When no assignment reaches it, the unconstrained one
    /// is returned with [`BondOrderIssue::TotalChargeUnreachable`].
    pub total_charge: Option<i32>,
    /// The penalty above the chosen assignment's within which other
    /// assignments are reported as [`BondOrderAssignment::alternatives`];
    /// [`DEFAULT_BOND_ORDER_AMBIGUITY_MARGIN`] by default. A penalty of one
    /// is a bond length one standard error (0.04 Å) outside the range of its
    /// order. Zero, a negative number or NaN reports none. An alternative
    /// that [`BondOrderAlternative::without_disputed_bonds`] is reported
    /// whatever its penalty and whatever the margin.
    pub ambiguity_margin: f64,
    /// The most partial assignments the search may hold at once;
    /// [`DEFAULT_BOND_ORDER_MAX_SEARCH_STATES`] by default.
    pub max_search_states: usize,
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
    pub strong_acids_ionized: bool,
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
    /// ([`Self::hydrogens`]), where no carbon holds a hydrogen atom,
    /// or for an oxygen on a flat carbon, as in a phenolate or an enolate.
    pub hydroxyl_hydrogens_added: bool,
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

/// One atom's assigned state, with the geometry it was read from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AssignedAtom<A = AtomIndex> {
    /// The atom.
    pub atom: A,
    /// Its element.
    pub element: Element,
    /// The assigned formal charge.
    pub formal_charge: i8,
    /// The assigned implicit hydrogens: those the atom has beyond its
    /// hydrogen neighbors.
    pub implicit_hydrogens: u8,
    /// The number of its bonded neighbors, hydrogens and metals included.
    pub neighbors: usize,
    /// How far an atom with three neighbors is from their plane: zero when
    /// flat, one at tetrahedral angles. `None` for another number of
    /// neighbors, or when two of them coincide.
    pub pyramidality: Option<f64>,
    /// The angle between the bonds of an atom with two neighbors.
    pub angle: Option<Angle>,
}

/// One bond's assigned order, with its length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AssignedBond<B = BondIndex> {
    /// The bond.
    pub bond: B,
    /// The assigned order: single, double or triple.
    pub order: BondOrder,
    /// The distance between its atoms.
    pub length: Length,
}

/// Another assignment within [`BondOrderOptions::ambiguity_margin`] of the
/// chosen one: a tautomer, another protonation state, or another total
/// charge. One more is listed whatever its penalty: the assignment
/// [`Self::without_disputed_bonds`].
#[derive(Debug, Clone, PartialEq)]
pub struct BondOrderAlternative<A = AtomIndex, B = BondIndex> {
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
    pub without_disputed_bonds: bool,
    /// Its penalty less the chosen assignment's; never negative.
    pub penalty: f64,
    /// The atoms whose charge or implicit hydrogens differ from the chosen
    /// assignment's, with the state they have here.
    pub atoms: Vec<AssignedAtom<A>>,
    /// The bonds whose order differs from the chosen assignment's, with the
    /// order they have here.
    pub bonds: Vec<AssignedBond<B>>,
}

/// A finding of bond order assignment that the caller should know of.
#[derive(Debug, Clone, PartialEq, Eq)]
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
    /// and [`BondOrderOptions::hydroxyl_hydrogens_added`] is set, so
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
    /// The atoms that were assigned a charge and a hydrogen count, in atom
    /// order: the non-metal atoms in scope that form covalent bonds.
    /// Hydrogens, metals and noble gases are not among them and keep their
    /// state.
    pub atoms: Vec<AssignedAtom<A>>,
    /// The bonds that were assigned an order, in bond order: the single,
    /// double and triple bonds between two non-metal atoms in scope.
    pub bonds: Vec<AssignedBond<B>>,
    /// The bonds between a metal and an atom in scope, in bond order. They
    /// keep their order: coordination is never made covalent, and a donor
    /// atom whose bonds to metals are dative or of order zero is assigned
    /// the charge of its anion where its valence asks for one.
    pub coordination_bonds: Vec<B>,
    /// Other assignments within [`BondOrderOptions::ambiguity_margin`],
    /// most plausible first. Resonance forms of the chosen assignment are
    /// not among them: each differs in some atom's hydrogens or in the total
    /// charge.
    pub alternatives: Vec<BondOrderAlternative<A, B>>,
    /// What the caller should know of: atoms without a valence, a total
    /// charge that was not reached, and hydrogens found incomplete.
    pub issues: Vec<BondOrderIssue<A>>,
    /// How the hydrogens were read; never [`HydrogenCompleteness::Auto`].
    pub hydrogens: HydrogenCompleteness,
    /// The penalty of the assignment: zero when every bond length, angle and
    /// plane fits the orders and no atom is charged.
    pub penalty: f64,
}

impl<A: Copy, B: Copy> BondOrderAssignment<A, B> {
    /// The atoms no assignment gives a valence, in atom order; see
    /// [`BondOrderIssue::AtomUnresolved`].
    pub fn unresolved_atoms(&self) -> impl Iterator<Item = A> + '_ {
        self.issues.iter().filter_map(|issue| match issue {
            BondOrderIssue::AtomUnresolved { atom, .. } => Some(*atom),
            _ => None,
        })
    }

    /// The sum of the assigned formal charges.
    pub fn assigned_charge(&self) -> i32 {
        self.atoms
            .iter()
            .map(|atom| i32::from(atom.formal_charge))
            .sum()
    }
}

/// The search held more partial assignments than its limit; the limit is
/// the source.
fn search_limit(limit: LimitExceeded) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Limit(limit),
        "Bond order assignment exceeds its search limit. Raise the limit.",
    )
    .with_source(limit)
}

/// The atom at 0-based place `index` in the listed atoms is not in the
/// topology, or is listed twice.
fn invalid_listed_atom(index: usize) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::InvalidListedAtom(index),
        format!(
            "Listed atom {} is not in the topology, or is listed twice.",
            index + 1
        ),
    )
}

/// The topology editor rejected an assigned order, or the topology with the
/// assignment cannot be finished, with `error`.
fn apply_failed(error: impl std::error::Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Edit,
        "Cannot apply the assigned bond orders and charges.",
    )
    .with_source(error)
}

/// One atom handed to assignment.
#[derive(Debug, Clone, Copy, PartialEq)]
#[doc(hidden)]
pub struct SiteAtom {
    #[doc(hidden)]
    pub element: Element,
    /// The position in ångström.
    #[doc(hidden)]
    pub position: [f64; 3],
    /// Whether the atom is in scope. An atom out of scope only anchors the
    /// bonds that atoms in scope have to it.
    #[doc(hidden)]
    pub in_scope: bool,
    /// The formal charge it has now.
    #[doc(hidden)]
    pub charge: i8,
    /// A charge the source states, which assignment keeps.
    #[doc(hidden)]
    pub stated_charge: Option<i8>,
}

/// One bond handed to assignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[doc(hidden)]
pub struct SiteBond {
    #[doc(hidden)]
    pub atoms: [usize; 2],
    #[doc(hidden)]
    pub order: BondOrder,
    /// Whether the order is one to keep, as an order its source states is.
    #[doc(hidden)]
    pub fixed: bool,
}

/// What assignment found, by the indices of the atoms and bonds handed in.
#[derive(Debug, Clone, PartialEq)]
#[doc(hidden)]
pub struct SiteAssignment {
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
    #[doc(hidden)]
    pub fn is_assigned(&self, atom: usize) -> bool {
        self.output.assigned[atom]
    }

    /// The charge of the atom.
    #[doc(hidden)]
    pub fn charge(&self, atom: usize) -> i8 {
        self.output.charges[atom]
    }

    /// The implicit hydrogens of an assigned atom.
    #[doc(hidden)]
    pub fn implicit_hydrogens(&self, atom: usize) -> u8 {
        self.output.hydrogens[atom]
    }

    /// Whether no assignment gives the atom a valence.
    #[doc(hidden)]
    pub fn is_unresolved(&self, atom: usize) -> bool {
        self.output.unresolved.contains(&atom)
    }

    /// The number of other assignments within the margin.
    #[doc(hidden)]
    pub fn alternative_count(&self) -> usize {
        self.output
            .alternatives
            .iter()
            .filter(|alternative| alternative.penalty <= self.margin)
            .count()
    }

    /// The assigned order of the bond, or `None` when it keeps its own.
    #[doc(hidden)]
    pub fn order(&self, bond: usize) -> Option<BondOrder> {
        self.open[bond].then(|| order_of(self.output.orders[bond]))
    }

    /// The result with the caller's identifiers.
    #[doc(hidden)]
    pub fn report<A: Copy, B: Copy>(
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
            angle: output.shapes[atom].angle.map(Angle::from_degrees),
        };
        let assigned_bond = |bond: usize, order: u8| AssignedBond {
            bond: bond_id(bond),
            order: order_of(order),
            length: Length::from_angstrom(output.lengths[bond]),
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
#[doc(hidden)]
pub const fn kept_valence(order: BondOrder) -> u8 {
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
/// [`Limit`](ChemistryErrorKind::Limit).
#[doc(hidden)]
pub fn assign_sites(
    atoms: &[SiteAtom],
    bonds: &[SiteBond],
    options: &BondOrderOptions,
) -> Result<SiteAssignment, ChemistryError> {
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
            search_limit(LimitExceeded::new(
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
#[doc(hidden)]
pub fn hydrogen_declaration(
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

fn graph_sites(graph: &Topology, positions: &Positions) -> Result<GraphSites, ChemistryError> {
    if positions.len() != graph.atom_count() {
        return Err(ChemistryError::length_mismatch(LengthMismatch::new(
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
/// Uses the default options; [`infer_bond_orders_with()`] takes others.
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
/// - [`LengthMismatch`](ChemistryErrorKind::LengthMismatch) when `positions` does not
///   hold one position per atom.
/// - [`Limit`](ChemistryErrorKind::Limit) when the search exceeds
///   [`BondOrderOptions::max_search_states`].
pub fn infer_bond_orders(
    molecule: &Topology,
    positions: &Positions,
) -> Result<BondOrderAssignment, ChemistryError> {
    infer_bond_orders_with(molecule, positions, &Default::default())
}

/// [`infer_bond_orders()`] under `options`.
///
/// # Errors
///
/// As [`infer_bond_orders()`].
pub fn infer_bond_orders_with(
    molecule: &Topology,
    positions: &Positions,
    options: &BondOrderOptions,
) -> Result<BondOrderAssignment, ChemistryError> {
    let sites = graph_sites(molecule, positions)?;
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
/// Uses the default options; [`assign_bond_orders_with()`] takes others.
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
/// The errors of [`infer_bond_orders`], and [`Edit`](ChemistryErrorKind::Edit)
/// when the edit rejects an assigned order or cannot be finished.
pub fn assign_bond_orders(
    molecule: &Topology,
    positions: &Positions,
) -> Result<(Topology, EditMap, BondOrderAssignment), ChemistryError> {
    assign_bond_orders_with(molecule, positions, &Default::default())
}

/// [`assign_bond_orders()`] under `options`.
///
/// # Errors
///
/// As [`assign_bond_orders()`].
pub fn assign_bond_orders_with(
    molecule: &Topology,
    positions: &Positions,
    options: &BondOrderOptions,
) -> Result<(Topology, EditMap, BondOrderAssignment), ChemistryError> {
    let sites = graph_sites(molecule, positions)?;
    let assignment = assign_sites(&sites.atoms, &sites.bonds, options)?;
    let mut staged = molecule.edit();
    let mut valence = vec![0_usize; sites.atoms.len()];
    for (index, bond) in sites.bonds.iter().enumerate() {
        let order = assignment.order(index).unwrap_or(bond.order);
        if assignment.order(index).is_some() {
            staged
                .set_bond_order(sites.bond_ids[index], order)
                .map_err(apply_failed)?;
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
    let (published, map) = crate::normalization::finish_draft(staged).map_err(apply_failed)?;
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
/// Uses the default options; [`assign_listed_bond_orders_with()`] takes others.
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
/// - [`LengthMismatch`](ChemistryErrorKind::LengthMismatch) when `positions` does not
///   hold one position per atom.
/// - [`InvalidListedAtom`](ChemistryErrorKind::InvalidListedAtom) for a listed atom that is not in the
///   topology or is listed twice.
/// - [`Limit`](ChemistryErrorKind::Limit), as for [`infer_bond_orders`].
/// - [`Edit`](ChemistryErrorKind::Edit) when the edit rejects an assigned order or
///   cannot be finished.
pub fn assign_listed_bond_orders(
    topology: &Topology,
    positions: &Positions,
    atoms: &[AtomIndex],
) -> Result<(Topology, EditMap, BondOrderAssignment<AtomIndex, BondIndex>), ChemistryError> {
    assign_listed_bond_orders_with(topology, positions, atoms, &Default::default())
}

/// [`assign_listed_bond_orders()`] under `options`.
///
/// # Errors
///
/// As [`assign_listed_bond_orders()`].
pub fn assign_listed_bond_orders_with(
    topology: &Topology,
    positions: &Positions,
    atoms: &[AtomIndex],
    options: &BondOrderOptions,
) -> Result<(Topology, EditMap, BondOrderAssignment<AtomIndex, BondIndex>), ChemistryError> {
    let graph = topology;
    if positions.len() != graph.atom_count() {
        return Err(ChemistryError::length_mismatch(LengthMismatch::new(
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
        let invalid = invalid_listed_atom(listed);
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
                .map_err(apply_failed)?;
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
    let (published, map) = crate::normalization::finish_draft(staged).map_err(apply_failed)?;
    let report = assignment.report(&sites, &bonds, |atom| atom_ids[atom], |bond| bond_ids[bond]);
    Ok((published, map, report))
}
