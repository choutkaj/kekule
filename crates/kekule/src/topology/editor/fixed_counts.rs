//! Fixed implicit-hydrogen counts that follow the bond valence an edit takes
//! from or gives to an atom, so a graph edit keeps each atom's chemistry: a
//! lost bond becomes a hydrogen and a new bond takes the place of one, as
//! inferred counts do on perception.
//!
//! Every bond counts with its order's valence, so a single bond to a metal
//! trades a hydrogen as any single bond does, and a dative or zero-order
//! bond, which coordination is, trades none. A metal's own count never
//! changes. A loss fills the atom up to the smallest valence its element and
//! charge allow at or above what remains, counting its radical electrons and
//! the hydrogens it held before any loss filled it, so a sulfoxide that
//! loses its oxygen is a sulfide, and losing bonds one at a time or all at
//! once gives the same count. A gain takes a radical electron, then a
//! hydrogen, those a loss gave first, then fills open valence; past the
//! atom's largest allowed valence it is owed, later losses pay it back
//! first, and publication fails while it is owed.
use super::{AtomIndex, TopologyEditError, TopologyEditor};
use crate::algorithms::is_metal;
use crate::molecule::valence_model::allowed_valences;
use crate::molecule::{Atom, AtomRadical, BondOrder, ImplicitHydrogens};
use std::collections::BTreeMap;

/// The valence a bond of `order` gives each endpoint.
pub(crate) fn bond_valence(order: BondOrder) -> usize {
    usize::from(order.valence())
}

/// An atom's fixed count, radical, and owed hydrogens after an edit, and
/// how many of its hydrogens losses gave it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Settled {
    pub(crate) count: u8,
    pub(crate) radical: Option<AtomRadical>,
    pub(crate) owed: usize,
    pub(crate) credit: usize,
}

fn radical_electrons(atom: &Atom) -> usize {
    atom.radical
        .map_or(0, |radical| usize::from(radical.electron_count()))
}

fn allowed(atom: &Atom) -> impl Iterator<Item = usize> + '_ {
    allowed_valences(atom)
        .unwrap_or(&[])
        .iter()
        .map(|&value| usize::from(value))
}

/// What `atom` owes with valence `total` from bonds, hydrogens, and radical
/// electrons: what lies past its largest allowed valence, at most `owed`.
fn still_owed(atom: &Atom, owed: usize, total: usize) -> usize {
    allowed(atom)
        .max()
        .map_or(0, |largest| owed.min(total.saturating_sub(largest)))
}

/// The fixed count, radical, and owed hydrogens of `atom`, owing `owed`,
/// with `credit` of its hydrogens given by earlier losses, after its bond
/// valence goes from `before` to `after`; `None` when nothing changes: the
/// count is inferred, the atom is a metal, or the valence stays.
///
/// # Errors
///
/// The count, when it would pass 255.
pub(crate) fn settle(
    atom: &Atom,
    mut owed: usize,
    mut credit: usize,
    before: usize,
    after: usize,
) -> Result<Option<Settled>, usize> {
    let ImplicitHydrogens::Fixed(count) = atom.hydrogens else {
        return Ok(None);
    };
    if is_metal(atom.element) || before == after {
        return Ok(None);
    }
    let electrons = radical_electrons(atom);
    let mut count = usize::from(count);
    credit = credit.min(count);
    let mut remaining = electrons;
    if after < before {
        // Fill from the hydrogens held before any loss filled the atom, so
        // the count depends on the bonds that remain, not on the losses'
        // order or batching.
        let base = count - credit;
        let filled = after + base + electrons;
        if let Some(target) = allowed(atom).filter(|&value| value >= filled).min() {
            credit = target - filled;
            count = base + credit;
        }
    } else {
        let mut gain = after - before;
        let taken = gain.min(remaining);
        remaining -= taken;
        gain -= taken;
        let taken = gain.min(count);
        count -= taken;
        credit = credit.saturating_sub(taken);
        gain -= taken;
        owed += gain;
    }
    finish(atom, count, remaining, owed, credit, after)
}

fn finish(
    atom: &Atom,
    count: usize,
    electrons: usize,
    owed: usize,
    credit: usize,
    valence: usize,
) -> Result<Option<Settled>, usize> {
    let owed = still_owed(atom, owed, valence + count + electrons);
    let radical = if electrons == radical_electrons(atom) {
        atom.radical
    } else {
        AtomRadical::new(
            u8::try_from(electrons).expect("no more electrons than declared"),
            None,
        )
    };
    Ok(Some(Settled {
        count: u8::try_from(count).map_err(|_| count)?,
        radical,
        owed,
        credit,
    }))
}

/// What `atom`, owing `owed` with bond valence `valence`, still owes once it
/// replaces the atom it was: only valence past the largest its new state
/// allows.
pub(crate) fn owed_after_replace(atom: &Atom, owed: usize, valence: usize) -> usize {
    let ImplicitHydrogens::Fixed(count) = atom.hydrogens else {
        return 0;
    };
    still_owed(
        atom,
        owed,
        valence + usize::from(count) + radical_electrons(atom),
    )
}

/// The bond valence one edit gives to or takes from atoms.
#[derive(Debug, Default)]
pub(super) struct ValenceChanges(BTreeMap<AtomIndex, isize>);

impl ValenceChanges {
    /// The bond between `a` and `b` changes from `from` to `to`, `None` for
    /// no bond.
    pub(super) fn bond(
        &mut self,
        [a, b]: [AtomIndex; 2],
        from: Option<BondOrder>,
        to: Option<BondOrder>,
    ) {
        self.change(a, from, to);
        self.change(b, from, to);
    }

    /// One bond of `atom` changes from `from` to `to`.
    pub(super) fn change(
        &mut self,
        atom: AtomIndex,
        from: Option<BondOrder>,
        to: Option<BondOrder>,
    ) {
        let units = |order: Option<BondOrder>| isize::from(order.map_or(0, BondOrder::valence));
        *self.0.entry(atom).or_default() += units(to) - units(from);
    }
}

/// An atom's fixed count, radical, and owed hydrogens after an edit.
#[derive(Debug, Clone, Copy)]
pub(super) struct FixedCount {
    atom: AtomIndex,
    settled: Settled,
}

impl TopologyEditor {
    /// The bond valence of `atom` in the draft.
    pub(super) fn bond_valence(&self, atom: AtomIndex) -> Result<usize, TopologyEditError> {
        Ok(self
            .graph
            .require_incident_bonds(atom)?
            .map(|(_, bond)| bond_valence(bond.order))
            .sum())
    }

    /// The fixed counts `changes` give, checked before the edit is applied;
    /// see [`settle`]. Only source atoms trade hydrogens: atoms the edit adds
    /// keep their declared counts. Inferred counts are left to perception,
    /// and a draft that does not settle counts changes none.
    ///
    /// # Errors
    ///
    /// [`TopologyEditError::HydrogenCountOverflow`] when a count would pass
    /// 255.
    pub(super) fn fixed_counts_after(
        &self,
        changes: &ValenceChanges,
    ) -> Result<Vec<FixedCount>, TopologyEditError> {
        self.fixed_counts_settling(changes, &[])
    }

    /// [`Self::fixed_counts_after`], settling the added atoms of `added` as
    /// well, as an edit that takes their hydrogens by name does.
    pub(super) fn fixed_counts_settling(
        &self,
        changes: &ValenceChanges,
        added: &[AtomIndex],
    ) -> Result<Vec<FixedCount>, TopologyEditError> {
        let mut counts = Vec::new();
        if !self.settles {
            return Ok(counts);
        }
        let source_atoms = self.source.map_or(0, |source| source.atoms);
        for (&atom, &change) in &changes.0 {
            let value = self.graph.require_atom(atom)?;
            if atom.index() >= source_atoms && !added.contains(&atom) {
                // Atoms the edit adds keep the counts they were declared with.
                continue;
            }
            let before = self.bond_valence(atom)?;
            let after = before.saturating_add_signed(change);
            let owed = self.hydrogen_deficits.get(&atom).copied().unwrap_or(0);
            let credit = self.hydrogen_credits.get(&atom).copied().unwrap_or(0);
            let settled = settle(value, owed, credit, before, after)
                .map_err(|count| TopologyEditError::HydrogenCountOverflow { atom, count })?;
            if let Some(settled) = settled {
                counts.push(FixedCount { atom, settled });
            }
        }
        Ok(counts)
    }

    /// Writes counts from [`Self::fixed_counts_after`] once the edit that
    /// changed the bonds is applied.
    pub(super) fn set_fixed_counts(
        &mut self,
        counts: Vec<FixedCount>,
    ) -> Result<(), TopologyEditError> {
        if counts.is_empty() {
            return Ok(());
        }
        for FixedCount { atom, settled } in counts {
            let value = self
                .graph
                .atom_mut(atom)
                .ok_or(TopologyEditError::InvalidAtom(atom))?;
            value.hydrogens = ImplicitHydrogens::Fixed(settled.count);
            if settled.credit == 0 {
                self.hydrogen_credits.remove(&atom);
            } else {
                self.hydrogen_credits.insert(atom, settled.credit);
            }
            value.radical = settled.radical;
            if settled.owed == 0 {
                self.hydrogen_deficits.remove(&atom);
            } else {
                self.hydrogen_deficits.insert(atom, settled.owed);
            }
        }
        self.chemistry_changed();
        // A center whose count the edit changed holds its new implicit
        // hydrogen, or a lone pair, where the other stood.
        self.trade_stereo_carriers();
        Ok(())
    }

    /// Settles again the hydrogens that lowered bond valence gave `atom`,
    /// once a change of its charge, element, or radical may need fewer or
    /// more: without them, its count fills up to the smallest valence its
    /// new state allows at or above what remains, as settling would have
    /// filled it had the atom been in that state when its bonds changed. So
    /// the order of a draft's edits does not decide the count.
    pub(super) fn resettle_credited_hydrogens(&mut self, atom: AtomIndex) {
        let Some(credit) = self.hydrogen_credits.remove(&atom) else {
            return;
        };
        let Ok(valence) = self.bond_valence(atom) else {
            return;
        };
        let Some(value) = self.graph.atom(atom) else {
            return;
        };
        let ImplicitHydrogens::Fixed(count) = value.hydrogens else {
            return;
        };
        let base = usize::from(count).saturating_sub(credit);
        let filled = valence + base + radical_electrons(value);
        let added = allowed(value)
            .filter(|&target| target >= filled)
            .min()
            .map_or(0, |target| target - filled);
        let Ok(settled) = u8::try_from(base + added) else {
            self.hydrogen_credits.insert(atom, credit);
            return;
        };
        if added > 0 {
            self.hydrogen_credits.insert(atom, added);
        }
        if settled != count {
            self.graph.atom_mut(atom).expect("a live atom").hydrogens =
                ImplicitHydrogens::Fixed(settled);
            self.trade_stereo_carriers();
        }
    }

    /// Keeps of what `atom` owes only what its replaced state still owes;
    /// see [`owed_after_replace`].
    pub(super) fn settle_replaced_deficit(&mut self, atom: AtomIndex) {
        let Some(&owed) = self.hydrogen_deficits.get(&atom) else {
            return;
        };
        let (Some(value), Ok(valence)) = (self.graph.atom(atom), self.bond_valence(atom)) else {
            self.hydrogen_deficits.remove(&atom);
            return;
        };
        let owed = owed_after_replace(value, owed, valence);
        if owed == 0 {
            self.hydrogen_deficits.remove(&atom);
        } else {
            self.hydrogen_deficits.insert(atom, owed);
        }
    }

    /// Fails for the first atom that still owes hydrogens.
    pub(super) fn check_hydrogen_deficits(&self) -> Result<(), TopologyEditError> {
        match self.hydrogen_deficits.iter().next() {
            Some((&atom, &missing)) => Err(TopologyEditError::HydrogenDeficit { atom, missing }),
            None => Ok(()),
        }
    }
}
