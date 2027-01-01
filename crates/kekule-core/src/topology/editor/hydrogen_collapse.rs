//! Draft edits that move hydrogens between the graph and implicit counts
//! while the stereo they carry follows.
use std::collections::{BTreeMap, BTreeSet};

use super::TopologyEditor;
use crate::diagnostics::EditError;
use crate::hydrogens::collapse::{
    stereo_hydrogen_bindings, AddedHydrogenOrigin, HydrogenCountAdjustment,
};
use crate::molecule::valence_model::rdkit_inferred_hydrogen_count_in;
use crate::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use crate::stereo::{
    AlleneStereo, DoubleBondStereo, StereoCarrier, StereoElementId, StereoElementKind,
};
use crate::topology::AtomIndex;

impl TopologyEditor {
    /// Names each parent's first hydrogen of `added_by_parent` in place of
    /// the implicit-hydrogen carriers of the parent's stereo.
    pub(crate) fn materialize_hydrogen_carriers(
        &mut self,
        added_by_parent: &BTreeMap<AtomIndex, Vec<AtomIndex>>,
    ) -> Result<(), EditError> {
        let replacements = self
            .stereo_elements()
            .filter_map(|(id, element)| {
                let mut replacement = element.clone();
                let mut changed = false;
                match &mut replacement.kind {
                    StereoElementKind::Tetrahedral(stereo) => {
                        if let Some(hydrogen) = added_by_parent
                            .get(&stereo.center)
                            .and_then(|hydrogens| hydrogens.first())
                        {
                            for carrier in &mut stereo.carriers {
                                if matches!(carrier, StereoCarrier::ImplicitHydrogen) {
                                    *carrier = StereoCarrier::Atom(*hydrogen);
                                    changed = true;
                                }
                            }
                        }
                    }
                    StereoElementKind::DoubleBond(DoubleBondStereo {
                        left,
                        right,
                        left_carrier,
                        right_carrier,
                        ..
                    })
                    | StereoElementKind::Allene(AlleneStereo {
                        left,
                        right,
                        left_carrier,
                        right_carrier,
                        ..
                    }) => {
                        for (end, carrier) in [(*left, left_carrier), (*right, right_carrier)] {
                            if matches!(carrier, StereoCarrier::ImplicitHydrogen) {
                                if let Some(hydrogen) = added_by_parent
                                    .get(&end)
                                    .and_then(|hydrogens| hydrogens.first())
                                {
                                    *carrier = StereoCarrier::Atom(*hydrogen);
                                    changed = true;
                                }
                            }
                        }
                    }
                    StereoElementKind::Axis(_) => {}
                }
                changed.then_some((id, replacement))
            })
            .collect::<Vec<_>>();
        for (id, replacement) in replacements {
            self.replace_stereo_element(id, replacement)?;
        }
        Ok(())
    }

    pub(crate) fn collapse_stereo_hydrogen_carrier(
        &mut self,
        hydrogen: AtomIndex,
        elements: &[StereoElementId],
    ) -> Result<(), EditError> {
        for &id in elements {
            let mut replacement = self.require_stereo_element(id)?.clone();
            let collapse = |carrier: &mut StereoCarrier| {
                if *carrier == StereoCarrier::Atom(hydrogen) {
                    *carrier = StereoCarrier::ImplicitHydrogen;
                }
            };
            match &mut replacement.kind {
                StereoElementKind::Tetrahedral(stereo) => {
                    stereo.carriers.iter_mut().for_each(collapse)
                }
                StereoElementKind::DoubleBond(DoubleBondStereo {
                    left_carrier,
                    right_carrier,
                    ..
                })
                | StereoElementKind::Allene(AlleneStereo {
                    left_carrier,
                    right_carrier,
                    ..
                }) => {
                    collapse(left_carrier);
                    collapse(right_carrier);
                }
                StereoElementKind::Axis(_) => {}
            }
            // Keep the implicit reference until its graph hydrogen is deleted.
            // Canonicalizing now can select that same hydrogen as the endpoint's
            // only explicit reference, causing deletion to prune the assertion.
            // The caller deletes this H immediately, restoring complete carrier
            // coverage before any other graph edit can prune incomplete stereo.
            // Publication then performs normal canonicalization and validation.
            self.set_stereo_element_unchecked(id, replacement);
        }
        Ok(())
    }

    /// Chooses each parent's declaration after its graph hydrogens are deleted.
    ///
    /// A parent keeps inference only when inference on the collapsed graph
    /// reproduces its complete implicit count. Every other parent, including fixed
    /// declarations and parents whose count must not move with later edits, receives
    /// that count as a fixed declaration. Either way the total is preserved exactly.
    pub(crate) fn assign_collapsed_hydrogen_counts(
        &mut self,
        expected_totals: &BTreeMap<AtomIndex, usize>,
        fixed_count_parents: &BTreeSet<AtomIndex>,
    ) -> Result<Vec<HydrogenCountAdjustment>, EditError> {
        let mut adjustments = Vec::with_capacity(expected_totals.len());
        for (parent, expected) in expected_totals {
            let atom = self.require_atom(*parent)?;
            let keeps_inference = atom.hydrogens.is_inferred()
                && !fixed_count_parents.contains(parent)
                && usize::from(rdkit_inferred_hydrogen_count_in(
                    self.stored_graph(),
                    *parent,
                    atom,
                )) == *expected;
            let hydrogens = if keeps_inference {
                ImplicitHydrogens::Inferred
            } else {
                let count = u8::try_from(*expected)
                    .map_err(|_| EditError::hydrogen_count_overflow(*parent, *expected))?;
                ImplicitHydrogens::Fixed(count)
            };
            let explicit_hydrogens = self
                .explicit_hydrogens(*parent)
                .ok_or_else(|| EditError::missing_atom(*parent))?;
            self.declare_transformed_hydrogens(*parent, hydrogens)?;
            adjustments.push(HydrogenCountAdjustment {
                parent: *parent,
                explicit_hydrogens,
                implicit_hydrogens: *expected,
                hydrogens,
            });
        }
        Ok(adjustments)
    }

    /// Collapses each explicit hydrogen of `hydrogens`, given with its
    /// parent, into its parent's implicit count: each stereo carrier that is
    /// the hydrogen becomes an implicit hydrogen and the hydrogen is deleted.
    /// Then each parent of `totals` is declared with its complete implicit
    /// count, inferred when inference on the collapsed graph reproduces it and
    /// the parent is not in `fixed_parents`, and fixed otherwise. The graph
    /// edits settle no fixed counts meanwhile. Returns the declarations in
    /// parent order.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow)
    /// when a total that cannot stay inferred exceeds what a fixed count
    /// holds, and the errors of [`Self::remove_atom`]. The draft is unchanged
    /// when a hydrogen or parent is missing, and partly edited after another
    /// failure.
    pub fn collapse_hydrogens_into_counts(
        &mut self,
        hydrogens: &[(AtomIndex, AtomIndex)],
        totals: &BTreeMap<AtomIndex, usize>,
        fixed_parents: &BTreeSet<AtomIndex>,
    ) -> Result<Vec<HydrogenCountAdjustment>, EditError> {
        for &(hydrogen, parent) in hydrogens {
            self.require_atom(hydrogen)?;
            self.require_atom(parent)?;
        }
        for &parent in totals.keys() {
            self.require_atom(parent)?;
        }
        let removable = hydrogens.iter().map(|&(hydrogen, _)| hydrogen).collect();
        let bindings = stereo_hydrogen_bindings(self.stored_graph(), &removable);
        let kept = (
            self.settles,
            self.hydrogen_deficits.clone(),
            self.hydrogen_credits.clone(),
        );
        self.set_settles(false);
        let collapsed = (|| {
            for &(hydrogen, _) in hydrogens {
                self.collapse_stereo_hydrogen_carrier(
                    hydrogen,
                    bindings.get(&hydrogen).map(Vec::as_slice).unwrap_or(&[]),
                )?;
                self.remove_atom(hydrogen)?;
            }
            self.assign_collapsed_hydrogen_counts(totals, fixed_parents)
        })();
        (self.settles, self.hydrogen_deficits, self.hydrogen_credits) = kept;
        collapsed
    }

    /// Adds, for each `(parent, count, origin)` of `plan`, `count` explicit
    /// hydrogens bonded to `parent` and in its residue, and zeroes the
    /// parent's count when `origin` is [`AddedHydrogenOrigin::Fixed`]; then
    /// names each parent's first hydrogen in place of its implicit-hydrogen
    /// stereo carriers. The graph
    /// edits settle no fixed counts meanwhile. Returns each added hydrogen
    /// with its parent, parent by parent in plan order.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::add_atom`], [`Self::add_bond`],
    /// [`Self::set_atom_residue`], and [`Self::replace_stereo_element`];
    /// a failure leaves the draft partly edited.
    pub fn add_hydrogens_from_counts(
        &mut self,
        plan: &[(AtomIndex, usize, AddedHydrogenOrigin)],
    ) -> Result<Vec<(AtomIndex, AtomIndex)>, EditError> {
        let kept = (
            self.settles,
            self.hydrogen_deficits.clone(),
            self.hydrogen_credits.clone(),
        );
        self.set_settles(false);
        let added = (|| {
            let hydrogen =
                Element::from_atomic_number(1).expect("hydrogen is a periodic-table element");
            let mut added = Vec::new();
            let mut added_by_parent = BTreeMap::<AtomIndex, Vec<AtomIndex>>::new();
            for &(parent, count, origin) in plan {
                for _ in 0..count {
                    let hydrogen_id = self.add_atom(Atom::new(hydrogen))?;
                    // The parent's stereo still lists an implicit hydrogen
                    // until materialize_hydrogen_carriers names this atom
                    // instead, so insert without pruning.
                    self.add_bond_unpruned(parent, hydrogen_id, BondOrder::Single)?;
                    if let Some(residue) = self.atom_residue(parent) {
                        self.set_atom_residue(hydrogen_id, Some(residue))?;
                    }
                    added_by_parent.entry(parent).or_default().push(hydrogen_id);
                    added.push((hydrogen_id, parent));
                }
                if origin == AddedHydrogenOrigin::Fixed && count > 0 {
                    self.declare_transformed_hydrogens(parent, ImplicitHydrogens::Fixed(0))?;
                }
            }
            self.materialize_hydrogen_carriers(&added_by_parent)?;
            Ok(added)
        })();
        (self.settles, self.hydrogen_deficits, self.hydrogen_credits) = kept;
        added
    }
}
