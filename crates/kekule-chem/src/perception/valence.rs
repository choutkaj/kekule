//! Expert valence perception for canonical represented chemistry.
//!
//! The RDKit-like model derives the inferred contribution to implicit H
//! from ordinary localized bond orders and represented atom state. It does
//! not require installed ring or aromaticity perception. Source aromatic
//! bonds are localized during format interpretation before this layer is
//! reached.
mod open_valence;
use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use crate::perception::PerceptionStep;
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::molecule::valence_model::*;
use kekule_core::molecule::Atom;
use kekule_core::molecule::BondOrder;
use kekule_core::molecule::Element;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;
pub use open_valence::{open_valences, OpenValence};
use std::collections::BTreeMap;

/// Options of [`perceive_valence`]: the valence model and how invalid
/// valence states are treated.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ValenceOptions {
    /// The valence model.
    pub model: ValenceModel,
    /// How invalid valence states are treated; strict by default.
    pub validation: ValenceValidation,
}

impl ValenceOptions {
    const fn strict(&self) -> bool {
        match self.validation {
            ValenceValidation::Strict => true,
            ValenceValidation::Permissive => false,
        }
    }
}

/// Installs inferred-hydrogen assignments from localized bonds and represented
/// atom state using the valence rules of [`ValenceOptions::model`].
///
/// The default options apply strict validation. With
/// [`ValenceValidation::Permissive`], RDKit's permissive property-cache rules
/// assign zero additional hydrogens to excess occupancy. Success replaces
/// installed valence and clears dependent aromaticity and CIP assignments
/// while retaining ring perception. Failure preserves all previously installed
/// perception. Neither outcome changes represented graph chemistry.
///
/// # Errors
///
/// A [`ChemistryError`] of kind
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology layout. Otherwise
/// only strict validation fails: a [`ChemistryError`] of kind
/// [`InvalidValence`](crate::diagnostics::ChemistryErrorKind::InvalidValence),
/// which holds one [`ValenceViolation`] per atom whose valence or hydrogen
/// state is invalid.
pub fn perceive_valence(
    mol: &Topology,
    perception: &mut Perception,
    options: &ValenceOptions,
) -> Result<(), ChemistryError> {
    let options = *options;
    perception.check_fits(mol, PerceptionStep::Valence)?;
    let assignments = match options.model {
        ValenceModel::RdkitLike => rdkit_valence_assignments(mol, options)?,
    };
    perception.install_valence(assignments);
    Ok(())
}

pub(crate) fn rdkit_valence_assignments(
    mol: &Topology,
    options: ValenceOptions,
) -> Result<BTreeMap<AtomIndex, u8>, ChemistryError> {
    let mut assignments = BTreeMap::new();
    let mut issues = Vec::new();
    for (atom_id, atom) in mol.atoms() {
        let implicit =
            match rdkit_atom_inferred_hydrogen_count(mol, atom_id, atom, options.strict()) {
                Ok(implicit) => implicit,
                Err(issue) => {
                    if options.strict() {
                        issues.push(issue);
                    }
                    0
                }
            };
        assignments.insert(atom_id, implicit);
    }
    if !issues.is_empty() {
        return Err(crate::perception::error::invalid_valence(issues));
    }
    Ok(assignments)
}

/// Whether atoms of this element are metals; see [`Element::is_metal`].
#[doc(hidden)]
pub const fn is_metal(element: Element) -> bool {
    element.is_metal()
}

/// The hydrogens the model infers on a neutral onium centre: an atom with
/// more bonded neighbors than its default valence, which takes hydrogens only
/// at a higher allowed valence, as the sulfur of `CS(C)C` takes one at
/// valence four. `None` for every other atom.
///
/// OpenSMILES specifies these hydrogens for its organic subset. Formats that
/// state charges, such as Molfile and mmCIF component tables, more likely
/// omit charges than draw such a hydride ([`implied_charges`]).
#[doc(hidden)]
pub fn onium_hydrogens(mol: &Topology, atom_id: AtomIndex, atom: &Atom) -> Option<u8> {
    if atom.formal_charge() != 0 || atom.radical().is_some() || !atom.hydrogens().is_inferred() {
        return None;
    }
    let default = usize::from(rdkit_default_valence(atom)?);
    let neighbors = mol
        .incident_bonds(atom_id)?
        .filter(|(_, bond)| bond_order_valence(bond.order()) > 0)
        .count();
    if neighbors <= default {
        return None;
    }
    rdkit_atom_inferred_hydrogen_count(mol, atom_id, atom, true)
        .ok()
        .filter(|hydrogens| *hydrogens > 0)
}

/// The charges a neutral atom's bonds imply when its source states charges
/// but none for it ([`implied_charges`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[doc(hidden)]
pub enum ImpliedCharges {
    /// An onium centre ([`onium_hydrogens`]) takes +1, as the sulfur of
    /// trimethylsulfonium.
    Onium,
    /// An atom with more bonds than any neutral valence allows takes the
    /// first of +1 and -1 that makes its valence valid, as a quaternary
    /// nitrogen takes +1 and a tetrahedral boron -1.
    OverBonded(i8),
    /// The atom takes +1 and its singly bonded neighbor -1. The neighbor is
    /// a chalcogen with no other non-metal neighbor, as the oxygen of DMSO
    /// or trimethylamine N-oxide drawn with a single bond, or a boron or
    /// aluminium acceptor, as the boron of a phosphine-borane.
    Separated(AtomIndex),
}

/// The charges a neutral atom with inferred hydrogens takes when its source
/// states charges but none for it: an onium centre ([`onium_hydrogens`]) or
/// an atom with more bonds than any neutral valence allows. `None` for every
/// other atom, and for a metal donor ([`is_metal_donor`]). `may_charge` says
/// which neighbors may take -1.
#[doc(hidden)]
pub fn implied_charges(
    mol: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
    may_charge: impl Fn(AtomIndex) -> bool,
) -> Option<ImpliedCharges> {
    if atom.formal_charge() != 0
        || atom.radical().is_some()
        || !atom.hydrogens().is_inferred()
        || is_metal_donor(mol, atom_id, atom)
    {
        return None;
    }
    let over_bonded = matches!(
        rdkit_valence_violation(mol, atom_id, atom),
        Some(ValenceViolation::ValenceExceeded { .. })
    );
    if !over_bonded && onium_hydrogens(mol, atom_id, atom).is_none() {
        return None;
    }
    if valid_charge(mol, atom_id, atom, 1).is_some() {
        if let Some(partner) = charge_partner(mol, atom_id, may_charge) {
            return Some(ImpliedCharges::Separated(partner));
        }
    }
    if over_bonded {
        return [1, -1]
            .into_iter()
            .find_map(|charge| valid_charge(mol, atom_id, atom, charge))
            .map(ImpliedCharges::OverBonded);
    }
    valid_charge(mol, atom_id, atom, 1).map(|_| ImpliedCharges::Onium)
}

/// The singly bonded neighbor of `atom_id` that takes -1 with its +1
/// ([`ImpliedCharges::Separated`]): a neutral chalcogen whose only non-metal
/// neighbor is `atom_id`, or else a neutral boron or aluminium atom. Its bonds
/// to metals may be donor bonds ([`is_metal_donor`]).
fn charge_partner(
    mol: &Topology,
    atom_id: AtomIndex,
    may_charge: impl Fn(AtomIndex) -> bool,
) -> Option<AtomIndex> {
    let (mut chalcogen, mut acceptor) = (None, None);
    for (_, bond) in mol.incident_bonds(atom_id)? {
        let neighbor_id = bond.other_atom(atom_id).expect("the bond joins the atom");
        let neighbor = mol.atom(neighbor_id)?;
        if bond.order() != BondOrder::Single
            || neighbor.formal_charge() != 0
            || neighbor.radical().is_some()
            || !neighbor.hydrogens().is_inferred()
            || !may_charge(neighbor_id)
        {
            continue;
        }
        let mut anion = neighbor.clone();
        anion = anion.with_formal_charge(-1);
        if rdkit_valence_violation(mol, neighbor_id, &anion).is_some()
            && !is_metal_donor(mol, neighbor_id, &anion)
        {
            continue;
        }
        match neighbor.element().atomic_number() {
            8 | 16 | 34 | 52 if non_metal_neighbors(mol, neighbor_id)? == 1 => {
                chalcogen = chalcogen.or(Some(neighbor_id));
            }
            5 | 13 => acceptor = acceptor.or(Some(neighbor_id)),
            _ => {}
        }
    }
    chalcogen.or(acceptor)
}

fn non_metal_neighbors(mol: &Topology, atom_id: AtomIndex) -> Option<usize> {
    let mut count = 0;
    for neighbor in mol.neighbors(atom_id)? {
        if !is_metal(mol.atom(neighbor)?.element()) {
            count += 1;
        }
    }
    Some(count)
}

/// Whether a non-metal atom with inferred hydrogens donates to metals: its
/// bond valence is not one its element and charge allow, but some allowed
/// valence lies between it less its bond valence to metals and it, as for
/// the phosphorus of a phosphine on palladium, a sulfide bridging three iron
/// atoms, or the sulfur of a sulfoxide on ruthenium. Its bonds to metals are
/// then donor bonds drawn as covalent ones, and it takes no hydrogens.
#[doc(hidden)]
pub fn is_metal_donor(mol: &Topology, atom_id: AtomIndex, atom: &Atom) -> bool {
    if is_metal(atom.element()) || atom.radical().is_some() || !atom.hydrogens().is_inferred() {
        return false;
    }
    let Some(bonds) = mol.incident_bonds(atom_id) else {
        return false;
    };
    let mut metal_valence = 0;
    for (_, bond) in bonds {
        if mol
            .atom(bond.other_atom(atom_id).expect("the bond joins the atom"))
            .is_some_and(|neighbor| is_metal(neighbor.element()))
        {
            metal_valence += bond_order_valence(bond.order());
        }
    }
    let valence = explicit_valence(mol, atom_id);
    metal_valence > 0 && donates_to_metals(atom, valence - metal_valence, metal_valence)
}

/// Whether a non-metal donates to metals when its other bonds give it the
/// valence `other` and its bonds to metals add `metal`: `other + metal` is
/// not a valence its element and charge allow, but some allowed valence lies
/// from `other` up to, and not including, `other + metal`. This one rule
/// decides metal donors ([`is_metal_donor`]) and untyped metal bonds
/// ([`metal_bond_reading`]).
pub(crate) fn donates_to_metals(atom: &Atom, other: usize, metal: usize) -> bool {
    let Some(allowed) = allowed_valences(atom) else {
        return false;
    };
    let allowed = || allowed.iter().map(|value| usize::from(*value));
    !allowed().any(|value| value == other + metal)
        && allowed().any(|value| (other..other + metal).contains(&value))
}

/// How a reader takes a single bond between a metal and a non-metal of one
/// residue whose source states no type, as PDB `CONECT` does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[doc(hidden)]
pub enum MetalBondReading {
    Covalent,
    Dative,
    /// The source cannot tell: the bond is read as covalent and reported.
    Unstated,
}

/// The reading of an untyped metal bond from its non-metal `donor`.
/// `other` is the donor's valence from its other bonds, those of
/// `undecided` untyped metal bonds of the residue left out, and `hydrogens`
/// whether the residue has explicit hydrogens.
///
/// The bond is dative when the donor donates to the metal
/// ([`donates_to_metals`]), as an ammine nitrogen or a phosphine does. It is
/// covalent when the bond leaves the donor at an allowed valence, as for a
/// chloride or a phosphonate phosphorus. A residue without hydrogens, a
/// donor of several untyped metal bonds, such as a bridging chloride, and a
/// donor that neither reading satisfies, such as a carbene carbon, are
/// unstated.
#[doc(hidden)]
pub fn metal_bond_reading(
    donor: &Atom,
    other: usize,
    undecided: usize,
    hydrogens: bool,
) -> MetalBondReading {
    if !hydrogens || undecided != 1 {
        return MetalBondReading::Unstated;
    }
    if donates_to_metals(donor, other, 1) {
        return MetalBondReading::Dative;
    }
    let covalent = allowed_valences(donor).is_some_and(|valences| {
        valences
            .iter()
            .any(|&allowed| usize::from(allowed) == other + 1)
    });
    if covalent {
        MetalBondReading::Covalent
    } else {
        MetalBondReading::Unstated
    }
}

fn valid_charge(mol: &Topology, atom_id: AtomIndex, atom: &Atom, charge: i8) -> Option<i8> {
    let mut charged = atom.clone();
    charged = charged.with_formal_charge(charge);
    rdkit_valence_violation(mol, atom_id, &charged)
        .is_none()
        .then_some(charge)
}

/// The valence of a metal of [`is_main_group_metal`] with inferred
/// hydrogens, when its element and charge allow no such valence, as of a tin
/// atom with three bonds or an unbonded neutral sodium atom. The model infers
/// no hydrides to complete it, so the source likely omits a charge, a bond,
/// or a hydrogen. Radical electrons count toward the valence. A valence above
/// the allowed ones is a [`ValenceViolation`] instead, unless the element
/// allows any higher valence.
#[doc(hidden)]
pub fn incomplete_metal_valence(mol: &Topology, atom_id: AtomIndex, atom: &Atom) -> Option<u8> {
    if !atom.hydrogens().is_inferred() || !is_main_group_metal(atom.element().atomic_number()) {
        return None;
    }
    let radical_electrons = atom
        .radical()
        .map_or(0, |radical| usize::from(radical.electron_count()));
    let valence = explicit_valence(mol, atom_id) + radical_electrons;
    let allowed = allowed_valences(atom)?;
    let below_maximum = allowed
        .last()
        .is_some_and(|max| valence < usize::from(*max));
    let listed = allowed.iter().any(|value| usize::from(*value) == valence);
    (below_maximum && !listed).then(|| u8::try_from(valence).expect("below an allowed valence"))
}

/// The valence model of
/// [`PerceptionOptions::valence`](crate::perception::PerceptionOptions::valence).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ValenceModel {
    /// RDKit-like allowed valences and hydrogen inference on localized chemistry.
    ///
    /// Zero-order and dative bonds contribute zero at both endpoints. Dative
    /// acceptor valence therefore differs from RDKit's directional bond model.
    /// Unlike RDKit, alkali, alkaline-earth, and p-block metals (Li, Be, Na,
    /// Mg, Al, K, Ca, Ga, Rb, Sr, In, Sn, Cs, Ba, Tl, Pb, Bi, Po, Fr, Ra)
    /// infer no hydrogens: a lone sodium is Na, not NaH. Nor does a hydrogen
    /// atom joined only by zero-order or dative bonds, as a hydride on iron.
    #[default]
    RdkitLike,
}

/// How valence perception treats states RDKit's strict property cache rejects.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ValenceValidation {
    /// Reject invalid valence and implicit-hydrogen states.
    #[default]
    Strict,
    /// Follow RDKit's permissive rules: excess valence implies zero
    /// additional hydrogens instead of an error.
    Permissive,
}

/// Installed valence: the inferred implicit-hydrogen counts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ValencePerception {
    pub(crate) inferred_hydrogens: BTreeMap<AtomIndex, u8>,
}

impl ValencePerception {
    /// The model's inferred count for one atom. It is the implicit count of
    /// an atom whose count is inferred and zero for a fixed count; chemical
    /// callers use
    /// [`Perception::implicit_hydrogens`](crate::perception::Perception::implicit_hydrogens), which resolves both.
    pub fn inferred_hydrogen_count(&self, atom: AtomIndex) -> Option<u8> {
        self.inferred_hydrogens.get(&atom).copied()
    }

    /// Iterates every installed inferred-hydrogen assignment.
    pub fn inferred_hydrogens(
        &self,
    ) -> impl ExactSizeIterator<Item = (AtomIndex, u8)> + DoubleEndedIterator + '_ {
        self.inferred_hydrogens
            .iter()
            .map(|(atom, count)| (*atom, *count))
    }
}

#[cfg(test)]
mod tests;
