//! The valence model of represented chemistry: the valences an element and
//! charge allow, and the hydrogens [`ImplicitHydrogens::Inferred`] stands for
//! at an atom of a graph. Valence perception installs what it infers.
use crate::topology::graph::Graph;
use crate::topology::{AtomIndex, Topology};
use std::fmt;

use super::*;

/// One atom's invalid valence state.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ValenceViolation {
    /// In strict mode, an unbonded hydrogen with inferred hydrogens has a
    /// formal charge other than -1, 0 or +1.
    InvalidFormalCharge {
        /// The hydrogen atom.
        atom: AtomIndex,
        /// Its formal charge.
        formal_charge: i8,
    },
    /// In strict mode, the represented valence exceeds the element's maximum.
    ValenceExceeded {
        /// The offending atom.
        atom: AtomIndex,
        /// Bond orders plus explicit hydrogens.
        explicit_valence: usize,
        /// The largest allowed explicit valence.
        max_allowed: usize,
    },
    /// Represented valence plus radical electrons and/or the hypervalent-anion
    /// charge offset exceeds the unsubtracted target valence.
    ValenceOccupancyExceeded {
        /// The offending atom.
        atom: AtomIndex,
        /// Bond orders plus explicit hydrogens.
        explicit_valence: usize,
        /// Radical electrons counted against the target valence.
        radical_electrons: usize,
        /// The hypervalent-anion charge offset, or zero.
        charge_offset: usize,
        /// The applicable maximum valence.
        max_allowed: usize,
    },
}

impl ValenceViolation {
    /// The offending atom.
    pub const fn atom(&self) -> AtomIndex {
        match self {
            Self::InvalidFormalCharge { atom, .. }
            | Self::ValenceExceeded { atom, .. }
            | Self::ValenceOccupancyExceeded { atom, .. } => *atom,
        }
    }

    /// The same violation of `atom`, as when publication renumbers atoms.
    #[doc(hidden)]
    pub fn with_atom(mut self, atom: AtomIndex) -> Self {
        match &mut self {
            Self::InvalidFormalCharge { atom: old, .. }
            | Self::ValenceExceeded { atom: old, .. }
            | Self::ValenceOccupancyExceeded { atom: old, .. } => *old = atom,
        }
        self
    }

    /// Writes the violation as a sentence about `subject`, a capitalized
    /// noun phrase for the atom, such as `The atom at line 5`.
    #[doc(hidden)]
    pub fn write_about(
        &self,
        formatter: &mut fmt::Formatter<'_>,
        subject: impl fmt::Display,
    ) -> fmt::Result {
        match self {
            Self::InvalidFormalCharge { formal_charge, .. } => write!(
                formatter,
                "{subject} is an unbonded hydrogen with formal charge {formal_charge:+}."
            ),
            Self::ValenceExceeded {
                explicit_valence,
                max_allowed,
                ..
            } => write!(
                formatter,
                "{subject} has valence {explicit_valence}, more than the allowed {max_allowed}."
            ),
            Self::ValenceOccupancyExceeded {
                explicit_valence,
                radical_electrons,
                charge_offset,
                max_allowed,
                ..
            } => write!(
                formatter,
                "{subject} has valence {explicit_valence} plus {} for its radical electrons and charge, more than the allowed {max_allowed}.",
                radical_electrons + charge_offset
            ),
        }
    }
}

impl fmt::Display for ValenceViolation {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.write_about(formatter, format_args!("Atom {}", self.atom().index()))
    }
}

/// Writes the first violation, then the number of atoms with violations when there
/// are several.
/// Derive an uninstalled assignment with the same permissive behavior as
/// non-strict valence perception. Aromaticity uses this only when the atom has
/// no installed hydrogen assignment, and hydrogen collapse uses it to decide
/// whether inference reproduces a collapsed count.
pub(crate) fn rdkit_inferred_hydrogen_count_in(mol: &Graph, atom_id: AtomIndex, atom: &Atom) -> u8 {
    rdkit_atom_inferred_hydrogen_count_in(mol, atom_id, atom, false).unwrap_or(0)
}

/// The hydrogens strict valence perception infers on `atom` from the graph,
/// or `None` when the atom breaks its rules.
pub(crate) fn rdkit_strict_inferred_hydrogen_count_in(
    mol: &Graph,
    atom_id: AtomIndex,
    atom: &Atom,
) -> Option<u8> {
    rdkit_atom_inferred_hydrogen_count_in(mol, atom_id, atom, true).ok()
}

/// The hydrogens the model infers on an atom like `atom`, with its
/// hydrogens inferred, at represented valence `valence` (bond orders, not
/// counting radical electrons); `bonded` says whether it has bonds of any
/// order. `None` when that valence breaks the model's strict rules.
pub fn rdkit_hydrogens_at_valence(atom: &Atom, valence: usize, bonded: bool) -> Option<u8> {
    let inferred = atom.clone().with_hydrogens(ImplicitHydrogens::Inferred);
    hydrogens_at_valence(
        AtomIndex::new(0),
        &inferred,
        valence,
        bonded,
        true,
        Hydrides::Model,
    )
    .ok()
}

/// The violation strict valence perception would report for one atom, if any.
pub(crate) fn rdkit_valence_violation_in(
    mol: &Graph,
    atom_id: AtomIndex,
    atom: &Atom,
) -> Option<ValenceViolation> {
    rdkit_atom_inferred_hydrogen_count_in(mol, atom_id, atom, true).err()
}

/// The outer electrons of an atom's element in RDKit 2026.03.3's periodic
/// table (`atomic_data.cpp`). They belong to the RDKit-like models; they are
/// not electronic ground states. Every element is listed: a neighbor can
/// withdraw electrons from a ring that it could not itself join.
pub fn rdkit_outer_electrons(atom: &Atom) -> u8 {
    // By atomic number.
    const OUTER_ELECTRONS: [u8; 119] = [
        0, 1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11,
        2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 3,
        4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3, 4, 5, 6, 7, 8, 1,
        2, 3, 4, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
        2, 2, 2,
    ];
    OUTER_ELECTRONS[usize::from(atom.element.atomic_number())]
}

/// Radical-electron count implied by a fixed-H SMILES bracket atom after
/// localization. Mirrors RDKit's octet/duet and allowed-valence conventions,
/// without assigning a spin multiplicity or changing a published graph.
/// `hydrogens` is the count that the bracket actually encodes, not a storage policy.
pub fn rdkit_bracket_radical_electrons(
    atom: &Atom,
    bond_valence: usize,
    degree: usize,
    hydrogens: u8,
) -> u8 {
    let number = atom.element.atomic_number();
    let rule = rdkit_neutral_valence_rule(number)
        .expect("supported elements have RDKit-like valence rules");
    let outer = i64::from(rdkit_outer_electrons(atom));
    let charge = i64::from(atom.formal_charge);
    if rule.is_only_unrestricted() {
        // With no preferred valence, bonded metal centers do not acquire
        // invented radicals. Isolated atoms use only electron-count parity.
        return if degree == 0 {
            ((outer - charge).max(0) % 2) as u8
        } else {
            0
        };
    }
    let Ok(occupied) = i32::try_from(bond_valence.saturating_add(usize::from(hydrogens))) else {
        // Arbitrarily large represented valence cannot leave an octet deficit.
        return 0;
    };
    let occupied = i64::from(occupied);
    let shell = if number <= 2 { 2 } else { 8 };
    let mut electrons = shell - outer - occupied + charge;
    if electrons < 0 {
        electrons = 0;
        if rule.fixed.len() > 1 {
            electrons = rule
                .fixed
                .iter()
                .map(|valence| i64::from(*valence) - occupied + charge)
                .find(|deficit| *deficit >= 0)
                .unwrap_or(0);
        }
    }
    let available = outer - occupied - charge;
    if available >= 0 {
        electrons = electrons.min(available);
    }
    u8::try_from(electrons).expect("octet deficits with i8 charges fit in u8")
}

pub(crate) fn rdkit_atom_inferred_hydrogen_count_in(
    mol: &Graph,
    atom_id: AtomIndex,
    atom: &Atom,
    strict: bool,
) -> Result<u8, ValenceViolation> {
    let explicit =
        explicit_valence_in(mol, atom_id) + usize::from(atom.hydrogens.represented_count());
    let bonded = mol
        .incident_bonds(atom_id)
        .is_some_and(|mut bonds| bonds.next().is_some());
    hydrogens_at_valence(atom_id, atom, explicit, bonded, strict, Hydrides::Model)
}

/// Where hydrogens are inferred: this model's rule or RDKit's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Hydrides {
    /// No hydrides on main-group metals and no hydrogen on a bonded hydrogen
    /// atom.
    Model,
    /// RDKit's rule, which a Molfile reader also applies.
    Rdkit,
}

/// The hydrogens of `atom` at represented valence `explicit`. `bonded` says
/// whether it has bonds of any order.
fn hydrogens_at_valence(
    atom_id: AtomIndex,
    atom: &Atom,
    explicit: usize,
    bonded: bool,
    strict: bool,
    hydrides: Hydrides,
) -> Result<u8, ValenceViolation> {
    let radical_electrons = atom
        .radical
        .map_or(0, |radical| usize::from(radical.electron_count()));

    let original_rule = rdkit_neutral_valence_rule(atom.element.atomic_number())
        .expect("RDKit valence rules cover atomic numbers 0 to 118");

    // RDKit leaves atoms whose periodic-table entry is only `-1` on that
    // unrestricted rule. All other charged atoms use the isoelectronic
    // neutral element's valence list.
    let effective_atomic_number = if original_rule.is_only_unrestricted() {
        atom.element.atomic_number()
    } else {
        rdkit_effective_atomic_number(atom)
    };
    let effective_rule = rdkit_neutral_valence_rule(effective_atomic_number)
        .expect("RDKit valence rules cover atomic numbers 0 to 118");

    let hypervalent_anion = can_be_rdkit_hypervalent_anion(atom, effective_atomic_number);
    let charge_offset = if hypervalent_anion {
        usize::from(atom.formal_charge.unsigned_abs())
    } else {
        0
    };

    // Explicit-valence checking is separate from implicit-H inference. It
    // counts represented H and bonds, but not radical electrons. An unrestricted
    // sentinel on either valence list disables this check, except that
    // hypervalent anions use the original element's charge-adjusted limit.
    let two_coordinate_hydride = atom.element.atomic_number() == 1 && atom.formal_charge == -1;
    let explicit_limit = if original_rule.unrestricted_above {
        None
    } else if two_coordinate_hydride {
        // RDKit retains historical acceptance of two-coordinate hydride.
        Some(2)
    } else if hypervalent_anion {
        original_rule.max_fixed()
    } else if effective_rule.unrestricted_above {
        None
    } else {
        effective_rule.max_fixed()
    };
    if let Some(maximum) =
        explicit_limit.filter(|maximum| strict && explicit + charge_offset > *maximum)
    {
        if charge_offset != 0 {
            return Err(ValenceViolation::ValenceOccupancyExceeded {
                atom: atom_id,
                explicit_valence: explicit,
                radical_electrons: 0,
                charge_offset,
                max_allowed: maximum,
            });
        }
        return Err(ValenceViolation::ValenceExceeded {
            atom: atom_id,
            explicit_valence: explicit,
            max_allowed: maximum,
        });
    }

    // RDKit skips the implicit-valence calculation completely when H inference
    // is disabled, including its radical occupancy check.
    if !atom.hydrogens.is_inferred() {
        return Ok(0);
    }
    // Unlike RDKit, no hydride is inferred on these metals. An unbonded or
    // under-bonded one more likely lacks its charge or its bonds than carries
    // hydrogens; its valence list stays a limit.
    if hydrides == Hydrides::Model && is_main_group_metal(atom.element.atomic_number()) {
        return Ok(0);
    }
    if atom.element.atomic_number() == 1 && explicit == 0 && radical_electrons == 0 {
        return match atom.formal_charge {
            // A hydrogen atom joined only by zero-order or dative bonds, as
            // a hydride on a metal, takes no hydrogen of its own.
            0 if bonded && hydrides == Hydrides::Model => Ok(0),
            0 => Ok(1),
            -1 | 1 => Ok(0),
            _ if strict => Err(ValenceViolation::InvalidFormalCharge {
                atom: atom_id,
                formal_charge: atom.formal_charge,
            }),
            _ => Ok(0),
        };
    }
    // This exit precedes the hypervalent-anion adjustment in RDKit. A charge
    // mapping to an unrestricted element never implies hydrogen.
    if effective_rule.is_only_unrestricted() {
        return Ok(0);
    }
    let target_rule = if hypervalent_anion {
        original_rule
    } else {
        effective_rule
    };
    let occupied_for_target = explicit + radical_electrons + charge_offset;
    if let Some(target) = target_rule
        .fixed
        .iter()
        .copied()
        .map(usize::from)
        .find(|allowed| *allowed >= occupied_for_target)
    {
        return Ok(
            u8::try_from(target - occupied_for_target).expect("RDKit implicit valences fit in u8")
        );
    }
    // The implicit occupancy check has a different original-element guard
    // than explicit valence: an original zero-only valence list or unrestricted
    // sentinel does not reject excess radical occupancy.
    if strict
        && !target_rule.unrestricted_above
        && !original_rule.unrestricted_above
        && original_rule.max_fixed().is_some_and(|maximum| maximum > 0)
    {
        return Err(ValenceViolation::ValenceOccupancyExceeded {
            atom: atom_id,
            explicit_valence: explicit,
            radical_electrons,
            charge_offset,
            max_allowed: target_rule.max_fixed().expect("fixed target rule"),
        });
    }
    Ok(0)
}

/// Whether atoms of this element are alkali or alkaline-earth metals.
pub const fn is_s_block_metal(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        3 | 4 | 11 | 12 | 19 | 20 | 37 | 38 | 55 | 56 | 87 | 88
    )
}

/// Whether atoms of this element are alkali, alkaline-earth, or p-block
/// metals, on which
/// [`ValenceModel::RdkitLike`](kekule_chem::perception::valence::ValenceModel::RdkitLike)
/// infers no hydrogens.
pub const fn is_main_group_metal(atomic_number: u8) -> bool {
    is_s_block_metal(atomic_number) || matches!(atomic_number, 13 | 31 | 49 | 50 | 81..=84)
}

/// The hydrogens RDKit's rule, which Molfile readers share, infers on an
/// atom with inferred hydrogens. It differs from this model on main-group
/// metals and on hydrogen atoms joined only by zero-order or dative bonds.
pub(crate) fn rdkit_reader_hydrogens_in(mol: &Graph, atom_id: AtomIndex, atom: &Atom) -> u8 {
    let explicit =
        explicit_valence_in(mol, atom_id) + usize::from(atom.hydrogens.represented_count());
    hydrogens_at_valence(atom_id, atom, explicit, true, false, Hydrides::Rdkit).unwrap_or(0)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct AllowedValenceRule {
    fixed: &'static [u8],
    unrestricted_above: bool,
}

impl AllowedValenceRule {
    const fn fixed(fixed: &'static [u8]) -> Self {
        Self {
            fixed,
            unrestricted_above: false,
        }
    }

    const fn with_unrestricted(fixed: &'static [u8]) -> Self {
        Self {
            fixed,
            unrestricted_above: true,
        }
    }

    fn is_only_unrestricted(self) -> bool {
        self.fixed.is_empty() && self.unrestricted_above
    }

    fn max_fixed(self) -> Option<usize> {
        self.fixed.last().copied().map(usize::from)
    }
}

fn rdkit_effective_atomic_number(atom: &Atom) -> u8 {
    effective_atomic_number(atom.element.atomic_number(), atom.formal_charge)
}

fn effective_atomic_number(atomic_number: u8, charge: i8) -> u8 {
    let effective = i16::from(atomic_number) - i16::from(charge);
    // Atom::UpdatePropertyCache clamps charge adjustment even in strict mode.
    u8::try_from(effective.clamp(0, 118)).expect("clamped to periodic-table range")
}

fn can_be_rdkit_hypervalent_anion(atom: &Atom, effective_atomic_number: u8) -> bool {
    match atom.element.atomic_number() {
        15 | 16 => effective_atomic_number > 16,
        33 | 34 => effective_atomic_number > 34,
        _ => false,
    }
}

pub(crate) fn explicit_valence_in(mol: &Graph, atom: AtomIndex) -> usize {
    mol.incident_bonds(atom)
        .into_iter()
        .flatten()
        .map(|(_, bond)| bond_order_valence(bond.order))
        .sum()
}

/// The valence a bond of `order` adds to each end: zero for zero-order and
/// dative bonds.
pub fn bond_order_valence(order: BondOrder) -> usize {
    match order {
        BondOrder::Zero | BondOrder::Dative => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}

/// The fixed valences the model allows `atom` at its element and formal
/// charge, or `None` for an element without a rule.
pub fn allowed_valences(atom: &Atom) -> Option<&'static [u8]> {
    allowed_valences_with_charge(atom.element.atomic_number(), atom.formal_charge)
}

/// [`allowed_valences`] of an atom of `atomic_number` carrying `charge`.
pub fn allowed_valences_with_charge(atomic_number: u8, charge: i8) -> Option<&'static [u8]> {
    let original = rdkit_neutral_valence_rule(atomic_number)?;
    let rule = if original.is_only_unrestricted() {
        original
    } else {
        rdkit_neutral_valence_rule(effective_atomic_number(atomic_number, charge))?
    };
    Some(rule.fixed)
}

/// The default valence the model gives a neutral atom of `atom`'s element,
/// the first of its fixed valences, or `None` for an element without one.
pub fn rdkit_default_valence(atom: &Atom) -> Option<u8> {
    rdkit_default_valence_for_atomic_number(atom.element.atomic_number())
}

/// [`rdkit_default_valence`] of the isoelectronic neutral element: the
/// element `atom`'s formal charge shifts it to.
pub fn rdkit_charge_adjusted_default_valence(atom: &Atom) -> Option<u8> {
    let adjusted = i16::from(atom.element.atomic_number()) - i16::from(atom.formal_charge);
    rdkit_default_valence_for_atomic_number(u8::try_from(adjusted).ok()?)
}

fn rdkit_default_valence_for_atomic_number(atomic_number: u8) -> Option<u8> {
    rdkit_neutral_valence_rule(atomic_number)?
        .fixed
        .first()
        .copied()
}

fn rdkit_neutral_valence_rule(atomic_number: u8) -> Option<AllowedValenceRule> {
    match atomic_number {
        0 => Some(AllowedValenceRule::with_unrestricted(&[])),
        1 => Some(AllowedValenceRule::fixed(&[1])),
        2 | 10 | 18 | 36 | 86 => Some(AllowedValenceRule::fixed(&[0])),
        3 | 11 | 19 | 37 => Some(AllowedValenceRule::with_unrestricted(&[1])),
        4 => Some(AllowedValenceRule::fixed(&[2])),
        12 | 20 | 38 | 56 | 88 => Some(AllowedValenceRule::with_unrestricted(&[2])),
        5 | 7 | 13 | 31 | 49 => Some(AllowedValenceRule::fixed(&[3])),
        6 | 14 | 32 => Some(AllowedValenceRule::fixed(&[4])),
        8 => Some(AllowedValenceRule::fixed(&[2])),
        9 | 17 | 35 => Some(AllowedValenceRule::fixed(&[1])),
        15 | 33 | 51 | 83 => Some(AllowedValenceRule::fixed(&[3, 5])),
        16 | 34 | 52 | 84 => Some(AllowedValenceRule::fixed(&[2, 4, 6])),
        50 | 82 => Some(AllowedValenceRule::fixed(&[2, 4])),
        53 | 85 => Some(AllowedValenceRule::fixed(&[1, 3, 5])),
        54 => Some(AllowedValenceRule::fixed(&[0, 2, 4, 6])),
        55 | 87 => Some(AllowedValenceRule::fixed(&[1])),
        // Every other current RDKit periodic-table entry has only `-1`.
        21..=30 | 39..=48 | 57..=81 | 89..=118 => Some(AllowedValenceRule::with_unrestricted(&[])),
        _ => None,
    }
}

/// Whether an element's charge changes its valence the other way than that of
/// carbon's right neighbors: a cation of it bonds less, an anion more (RDKit
/// `isEarlyAtom`).
pub const fn is_rdkit_early_element(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        3..=5
            | 11..=13
            | 19..=22
            | 30..=32
            | 37..=41
            | 48..=51
            | 55..=61
            | 72..=73
            | 80..=83
            | 87..=93
            | 104..=118
    )
}

/// The hydrogens non-strict valence perception infers on `atom` standing at
/// `atom_id` of `topology`: zero where the model has no valence for it.
/// `atom` may differ from the stored atom, to ask what an edit would infer.
pub fn rdkit_inferred_hydrogen_count(topology: &Topology, atom_id: AtomIndex, atom: &Atom) -> u8 {
    rdkit_inferred_hydrogen_count_in(topology.graph(), atom_id, atom)
}

/// The hydrogens strict valence perception infers on `atom` standing at
/// `atom_id` of `topology`, or `None` when the atom breaks its rules.
pub fn rdkit_strict_inferred_hydrogen_count(
    topology: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
) -> Option<u8> {
    rdkit_strict_inferred_hydrogen_count_in(topology.graph(), atom_id, atom)
}

/// The violation strict valence perception would report for `atom` standing
/// at `atom_id` of `topology`, if any.
pub fn rdkit_valence_violation(
    topology: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
) -> Option<ValenceViolation> {
    rdkit_valence_violation_in(topology.graph(), atom_id, atom)
}

/// The hydrogens valence perception infers on `atom` standing at `atom_id`
/// of `topology`, strictly or permissively.
///
/// # Errors
///
/// The [`ValenceViolation`] of an atom that breaks the rules: always under
/// `strict`, and otherwise only where no valence is left to infer from.
pub fn rdkit_atom_inferred_hydrogen_count(
    topology: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
    strict: bool,
) -> Result<u8, ValenceViolation> {
    rdkit_atom_inferred_hydrogen_count_in(topology.graph(), atom_id, atom, strict)
}

/// The hydrogens RDKit's rule, which Molfile readers share, infers on `atom`
/// standing at `atom_id` of `topology`. It differs from this model on
/// main-group metals and on hydrogen atoms joined only by zero-order or
/// dative bonds.
pub fn rdkit_reader_hydrogens(topology: &Topology, atom_id: AtomIndex, atom: &Atom) -> u8 {
    rdkit_reader_hydrogens_in(topology.graph(), atom_id, atom)
}

/// The sum of the bond-order valences of the bonds of `atom` in `topology`,
/// zero for a missing atom.
pub fn explicit_valence(topology: &Topology, atom: AtomIndex) -> usize {
    explicit_valence_in(topology.graph(), atom)
}

/// [`explicit_valence`] of `atom` in the draft `editor`.
pub fn explicit_valence_of(editor: &crate::topology::TopologyEditor, atom: AtomIndex) -> usize {
    explicit_valence_in(editor.stored_graph(), atom)
}
