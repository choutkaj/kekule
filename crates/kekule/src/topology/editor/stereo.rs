//! Represented stereo through graph edits: carriers that follow a deleted
//! hydrogen or a bond that takes an implicit hydrogen's place, and the
//! elements edits remove, reported by handle.
use super::{EditAtomId, EditBondId, TopologyEditError, TopologyEditor};
use crate::molecule::{
    DoubleBondOrientation, StereoCarrier, StereoElement, StereoElementKind, TetrahedralOrientation,
};

/// A represented stereo element an edit removed because it no longer
/// describes valid stereo, named by the handles of what it was about.
/// Handles of atoms and bonds the edit deleted name nothing live.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PrunedStereo {
    /// The stereo of a tetrahedral center.
    Tetrahedral {
        /// The center.
        center: EditAtomId,
    },
    /// The stereo of a double bond or an odd cumulene.
    DoubleBond {
        /// The bond's endpoints, or the cumulene's ends.
        atoms: [EditAtomId; 2],
    },
    /// The stereo of an allene or another even cumulene.
    Allene {
        /// The middle atom of the cumulated chain.
        center: EditAtomId,
        /// The chain's ends.
        ends: [EditAtomId; 2],
    },
    /// The stereo of an axis.
    Axis {
        /// The axis bond.
        bond: EditBondId,
    },
}

/// A tetrahedral stereo carrier named by handle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CenterCarrier {
    Atom(EditAtomId),
    ImplicitHydrogen,
    ImplicitLonePair,
}

/// The specified tetrahedral stereo stored at a center, by handle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct StoredCenter {
    pub(crate) carriers: [CenterCarrier; 4],
    pub(crate) orientation: TetrahedralOrientation,
}

impl TopologyEditor {
    /// The stereo elements edits removed since the draft started or
    /// [`Self::take_pruned_stereo`] last cleared the record, in removal
    /// order: those that adding, deleting, or rewiring bonds, changing an
    /// order, or deleting atoms left invalid. A carrier that can follow an
    /// edit does, and its element is not listed: a deleted substituent hands
    /// its place to the implicit hydrogen its single bond leaves, a single
    /// bond that takes an atom's only implicit hydrogen takes its place too,
    /// and a bond to an atom whose stereo has a lone pair takes the lone
    /// pair's place.
    ///
    /// The stereo that chemistry edits made non-stereogenic, or left at a
    /// focus in no valence state its element and charge allow, is checked
    /// once the edits are complete, by [`Self::take_pruned_stereo`] and at
    /// publication
    /// ([`MoleculeEditor::prune_ineligible_stereo`](crate::molecule::MoleculeEditor::prune_ineligible_stereo)),
    /// so steps between two checks through such a state, such as an S=O
    /// bond made single before the charges of a sulfonium, keep it.
    pub fn pruned_stereo(&self) -> &[PrunedStereo] {
        &self.pruned_stereo
    }

    /// Checks the stereo that chemistry edits made non-stereogenic
    /// ([`MoleculeEditor::prune_ineligible_stereo`](crate::molecule::MoleculeEditor::prune_ineligible_stereo)),
    /// then returns [`Self::pruned_stereo`] and clears the record, so a
    /// caller can report one edit at a time.
    pub fn take_pruned_stereo(&mut self) -> Vec<PrunedStereo> {
        self.settle_stereo();
        std::mem::take(&mut self.pruned_stereo)
    }

    /// Whether the represented configuration of the double bond `bond` puts
    /// the bonds that take a hydrogen's place at its two atoms on opposite
    /// sides; `None` when the bond has no specified configuration.
    pub(crate) fn hydrogen_places_opposite(
        &self,
        bond: EditBondId,
    ) -> Result<Option<bool>, TopologyEditError> {
        let loc = self.bond_location(bond)?;
        let molecule = self.molecule(loc.group);
        let is_hydrogen = |carrier: StereoCarrier| match carrier {
            StereoCarrier::ImplicitHydrogen => true,
            StereoCarrier::Atom(atom) => molecule
                .atom(atom)
                .is_some_and(|atom| atom.element.atomic_number() == 1),
            _ => false,
        };
        for (_, element) in molecule.stereo_elements() {
            let StereoElementKind::DoubleBond(stereo) = &element.kind else {
                continue;
            };
            if stereo.bond != loc.local {
                continue;
            }
            let Some(orientation) = stereo.orientation else {
                return Ok(None);
            };
            // A carrier other than a hydrogen stands opposite the hydrogen's
            // place at its atom.
            let flipped = is_hydrogen(stereo.left_carrier) != is_hydrogen(stereo.right_carrier);
            let opposite = orientation == DoubleBondOrientation::Opposite;
            return Ok(Some(opposite != flipped));
        }
        Ok(None)
    }

    /// Inverts the stereo stored at `focus` in its molecule's draft, keeping
    /// its group: the tetrahedral element of an atom, or the double-bond
    /// element of a bond. Returns whether there was one; an explicitly
    /// unknown configuration stays unknown.
    pub(crate) fn invert_stored_stereo(
        &mut self,
        focus: Result<EditAtomId, EditBondId>,
    ) -> Result<bool, TopologyEditError> {
        let (group, found) = match focus {
            Ok(atom) => {
                let loc = self.atom_location(atom)?;
                let found = self
                    .molecule(loc.group)
                    .stereo_elements()
                    .find_map(|(id, element)| match &element.kind {
                        StereoElementKind::Tetrahedral(stereo) if stereo.center == loc.local => {
                            Some((id, element.inverted()))
                        }
                        _ => None,
                    });
                (loc.group, found)
            }
            Err(bond) => {
                let loc = self.bond_location(bond)?;
                let found = self
                    .molecule(loc.group)
                    .stereo_elements()
                    .find_map(|(id, element)| match &element.kind {
                        StereoElementKind::DoubleBond(stereo) if stereo.bond == loc.local => {
                            Some((id, element.inverted()))
                        }
                        _ => None,
                    });
                (loc.group, found)
            }
        };
        let Some((id, inverted)) = found else {
            return Ok(false);
        };
        self.draft_mut(group).replace_stereo_element(id, inverted)?;
        self.changed();
        Ok(true)
    }

    /// The specified tetrahedral stereo stored at `atom`, its carriers named
    /// by handle; `None` when it has none or its configuration is unknown.
    pub(crate) fn stored_center(
        &self,
        atom: EditAtomId,
    ) -> Result<Option<StoredCenter>, TopologyEditError> {
        let loc = self.atom_location(atom)?;
        for (_, element) in self.molecule(loc.group).stereo_elements() {
            let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                continue;
            };
            if stereo.center != loc.local {
                continue;
            }
            let Some(orientation) = stereo.orientation else {
                return Ok(None);
            };
            return Ok(Some(StoredCenter {
                carriers: stereo.carriers.map(|carrier| match carrier {
                    StereoCarrier::Atom(local) => {
                        CenterCarrier::Atom(self.group_atom(loc.group, local))
                    }
                    StereoCarrier::ImplicitHydrogen => CenterCarrier::ImplicitHydrogen,
                    StereoCarrier::ImplicitLonePair => CenterCarrier::ImplicitLonePair,
                }),
                orientation,
            }));
        }
        Ok(None)
    }

    /// Prunes the stereo that chemistry edits made non-stereogenic in every
    /// draft ([`MoleculeEditor::prune_ineligible_stereo`]) and records it.
    ///
    /// [`MoleculeEditor::prune_ineligible_stereo`]: crate::molecule::MoleculeEditor::prune_ineligible_stereo
    pub(crate) fn settle_stereo(&mut self) {
        for group in 0..self.groups.len() {
            let super::GroupSlot::Live(stored) = &mut self.groups[group] else {
                continue;
            };
            let super::GroupChemistry::Draft(draft) = &mut stored.chemistry else {
                continue;
            };
            if draft.has_pending_stereo_recheck() {
                draft.prune_ineligible_stereo();
                self.record_pruned(group);
            }
        }
    }

    /// Trades the implicit hydrogen and lone pair carriers of the centers
    /// whose implicit hydrogens edits changed, in every draft
    /// ([`MoleculeEditor::trade_stereo_carriers`]), so placement finds them
    /// where the stereo puts them.
    ///
    /// [`MoleculeEditor::trade_stereo_carriers`]: crate::molecule::MoleculeEditor::trade_stereo_carriers
    pub(crate) fn trade_stereo_carriers(&mut self) {
        for group in &mut self.groups {
            let super::GroupSlot::Live(stored) = group else {
                continue;
            };
            if let super::GroupChemistry::Draft(draft) = &mut stored.chemistry {
                draft.trade_stereo_carriers();
            }
        }
    }

    /// Records the elements the draft of `group` pruned, while the group still
    /// maps every local ID the edit touched to its handle.
    pub(super) fn record_pruned(&mut self, group: usize) {
        let super::GroupSlot::Live(stored) = &mut self.groups[group] else {
            return;
        };
        let super::GroupChemistry::Draft(draft) = &mut stored.chemistry else {
            return;
        };
        let pruned = draft.take_pruned_stereo();
        for element in pruned {
            let entry = self.pruned_entry(group, &element);
            self.pruned_stereo.push(entry);
        }
    }

    pub(super) fn pruned_entry(&self, group: usize, element: &StereoElement) -> PrunedStereo {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => PrunedStereo::Tetrahedral {
                center: self.group_atom(group, stereo.center),
            },
            StereoElementKind::DoubleBond(stereo) => PrunedStereo::DoubleBond {
                atoms: [stereo.left, stereo.right].map(|atom| self.group_atom(group, atom)),
            },
            StereoElementKind::Axis(stereo) => PrunedStereo::Axis {
                bond: self.group_bond(group, stereo.axis),
            },
            StereoElementKind::Allene(stereo) => PrunedStereo::Allene {
                center: self.group_atom(group, stereo.center),
                ends: [stereo.left, stereo.right].map(|atom| self.group_atom(group, atom)),
            },
        }
    }

    /// Before `hydrogen`, bonded to `atom`, is deleted with no hydrogen in its
    /// place: a lone pair takes its place among the carriers of `atom`'s
    /// stereo, as it does when an implicit hydrogen goes. The stereo check
    /// judges whether that lone pair makes a center.
    pub(super) fn hand_carrier_to_lone_pair(
        &mut self,
        atom: EditAtomId,
        hydrogen: EditAtomId,
    ) -> Result<(), TopologyEditError> {
        let center = self.atom_location(atom)?;
        let loc = self.atom_location(hydrogen)?;
        if center.group != loc.group {
            return Ok(());
        }
        let draft = self.draft_mut(loc.group);
        let elements = draft
            .stereo_elements()
            .filter_map(|(id, element)| match &element.kind {
                StereoElementKind::Tetrahedral(stereo)
                    if stereo.center == center.local
                        && stereo.carriers.contains(&StereoCarrier::Atom(loc.local))
                        && !stereo.carriers.contains(&StereoCarrier::ImplicitLonePair) =>
                {
                    let mut element = element.clone();
                    if let StereoElementKind::Tetrahedral(stereo) = &mut element.kind {
                        for carrier in &mut stereo.carriers {
                            if *carrier == StereoCarrier::Atom(loc.local) {
                                *carrier = StereoCarrier::ImplicitLonePair;
                            }
                        }
                    }
                    Some((id, element))
                }
                _ => None,
            })
            .collect::<Vec<_>>();
        // The hydrogen goes next, so the element is complete again before
        // any other edit can prune it.
        for (id, element) in elements {
            draft.set_stereo_element_unchecked(id, element);
        }
        Ok(())
    }
}
