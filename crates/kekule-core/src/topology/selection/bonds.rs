use crate::diagnostics::{EditError, TopologyMismatch};
use crate::fixed_u32_id::FixedId;
use std::sync::Arc;

use crate::molecule::Bond;
use crate::topology::{BondIndex, Topology};

use super::{combine_indices, insert_index, remove_index, toggle_index, AtomSelection};

/// Endpoint rule for converting an atom selection into a bond selection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondSelectionMode {
    /// Both endpoints are selected (the induced bond set).
    Internal,
    /// At least one endpoint is selected, including internal bonds.
    Incident,
    /// Exactly one endpoint is selected (the cut boundary).
    Boundary,
}

/// A topology-bound, sorted, unique bond selection.
///
/// Bonds can be selected independently of atoms. [`Self::to_atoms`] explicitly
/// selects their endpoints; [`AtomSelection::to_bonds`] explicitly selects bonds
/// by an endpoint rule. Neither operation edits chemistry.
///
/// Like [`AtomSelection`], equality and set operations require one shared
/// topology layout, including for empty sets.
///
/// # Editing selected bonds
///
/// An edit returns a new topology with a new layout; the selection keeps
/// referring to its own topology.
///
/// ```
/// use kekule::{smiles, topology::{BondIndex, BondSelection}};
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let topology = smiles::read("CCC")?;
/// let selected = BondSelection::from_bonds(topology.clone(), [BondIndex::new(0)])?;
/// let mut editor = topology.edit();
/// editor.remove_bonds(selected.indices().iter().copied())?;
/// let (edited, _) = editor.finish()?;
/// assert_eq!(edited.molecule_count(), 2);
/// assert_eq!(edited.bond_count(), 1);
/// assert_eq!(topology.bond_count(), 2);
/// assert!(selected.ensure_compatible(&edited).is_err());
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone)]
pub struct BondSelection {
    topology: Arc<Topology>,
    indices: Vec<BondIndex>,
}

impl PartialEq for BondSelection {
    fn eq(&self, other: &Self) -> bool {
        self.topology.shares_layout(&other.topology) && self.indices == other.indices
    }
}

impl Eq for BondSelection {}

impl BondSelection {
    /// An empty selection bound to this topology.
    pub fn empty(topology: impl Into<Arc<Topology>>) -> Self {
        let topology = &topology.into();
        Self {
            topology: Arc::clone(topology),
            indices: Vec::new(),
        }
    }

    /// Selects every bond in authoritative dense order. A topology containing
    /// only isolated atoms has an empty bond selection.
    pub fn all(topology: impl Into<Arc<Topology>>) -> Self {
        let topology = &topology.into();
        Self {
            topology: Arc::clone(topology),
            indices: (0..topology.bond_count())
                .map(BondIndex::from_index)
                .collect(),
        }
    }

    /// Selects the given bonds; order and duplicates are ignored.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingBond`](crate::diagnostics::EditErrorKind::MissingBond)
    /// when a bond is not in `topology`.
    pub fn from_bonds(
        topology: impl Into<Arc<Topology>>,
        bonds: impl IntoIterator<Item = BondIndex>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let count = topology.bond_count();
        let mut indices = bonds
            .into_iter()
            .map(|bond| {
                if bond.index() < count {
                    Ok(bond)
                } else {
                    Err(EditError::bond_not_in_topology(bond))
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        indices.sort_unstable();
        indices.dedup();
        Ok(Self { topology, indices })
    }

    /// Selects every bond of the given molecules.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingMolecule`](crate::diagnostics::EditErrorKind::MissingMolecule)
    /// when a molecule is not in `topology`.
    pub fn for_molecules(
        topology: impl Into<Arc<Topology>>,
        molecules: impl IntoIterator<Item = usize>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let mut selected = vec![false; topology.molecule_count()];
        for molecule in molecules {
            *selected
                .get_mut(molecule)
                .ok_or_else(|| EditError::molecule_not_in_topology(molecule))? = true;
        }
        Ok(topology
            .select_molecules(|molecule| selected[molecule.index()])
            .to_bonds(BondSelectionMode::Internal))
    }

    /// Selects bonds satisfying a predicate, in order. The predicate sees the
    /// topology, so it can read endpoints and properties; a closure that needs
    /// rings or aromaticity borrows a perception.
    pub fn from_predicate(
        topology: impl Into<Arc<Topology>>,
        mut predicate: impl FnMut(&Topology, BondIndex, &Bond) -> bool,
    ) -> Self {
        let topology = topology.into();
        let indices = topology
            .bonds()
            .filter(|&(index, bond)| predicate(&topology, index, bond))
            .map(|(index, _)| index)
            .collect();
        Self { topology, indices }
    }

    /// Keeps selected bonds satisfying a predicate, preserving order.
    pub fn filter(&self, mut predicate: impl FnMut(&Topology, BondIndex, &Bond) -> bool) -> Self {
        let indices = self
            .indices
            .iter()
            .copied()
            .filter(|&index| {
                let bond = self
                    .topology
                    .bond(index)
                    .expect("selected bonds are in the topology");
                predicate(&self.topology, index, bond)
            })
            .collect();
        Self {
            topology: Arc::clone(&self.topology),
            indices,
        }
    }

    /// The number of selected bonds.
    pub fn len(&self) -> usize {
        self.indices.len()
    }

    /// Whether no bond is selected.
    pub fn is_empty(&self) -> bool {
        self.indices.is_empty()
    }

    /// Tests membership. Bonds outside the topology are not members.
    pub fn contains(&self, bond: BondIndex) -> bool {
        self.indices.binary_search(&bond).is_ok()
    }

    fn check(&self, bond: BondIndex) -> Result<BondIndex, EditError> {
        if bond.index() < self.topology.bond_count() {
            Ok(bond)
        } else {
            Err(EditError::bond_not_in_topology(bond))
        }
    }

    /// Selects a bond; returns whether membership changed.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingBond`](crate::diagnostics::EditErrorKind::MissingBond)
    /// for a bond outside the topology; the selection is then unchanged.
    pub fn insert(&mut self, bond: BondIndex) -> Result<bool, EditError> {
        let bond = self.check(bond)?;
        Ok(insert_index(&mut self.indices, bond))
    }

    /// Deselects a bond; returns whether membership changed.
    ///
    /// # Errors
    ///
    /// As [`Self::insert`].
    pub fn remove(&mut self, bond: BondIndex) -> Result<bool, EditError> {
        let bond = self.check(bond)?;
        Ok(remove_index(&mut self.indices, bond))
    }

    /// Toggles a bond and returns whether it is now selected.
    ///
    /// # Errors
    ///
    /// As [`Self::insert`].
    pub fn toggle(&mut self, bond: BondIndex) -> Result<bool, EditError> {
        let bond = self.check(bond)?;
        Ok(toggle_index(&mut self.indices, bond))
    }

    /// Removes all members while retaining the topology binding.
    pub fn clear(&mut self) {
        self.indices.clear();
    }

    /// The bonds in either selection.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch)
    /// when the selections belong to different topology layouts, even when one
    /// is empty.
    pub fn union(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, true, true)
    }

    /// The bonds in both selections.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn intersection(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, false, true, false)
    }

    /// The bonds in this selection that are not in `other`.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn difference(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, false, false)
    }

    /// The bonds in exactly one of the two selections, as for toggling a picked
    /// group.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn symmetric_difference(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, false, true)
    }

    /// Whether every selected bond is also selected in `other`.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn is_subset(&self, other: &Self) -> Result<bool, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(self.indices.iter().all(|index| other.contains(*index)))
    }

    /// Whether the selections share no bonds.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn is_disjoint(&self, other: &Self) -> Result<bool, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(self.indices.iter().all(|index| !other.contains(*index)))
    }

    /// Inverts membership within this exact topology.
    pub fn complement(&self) -> Self {
        Self::all(Arc::clone(&self.topology))
            .difference(self)
            .expect("same snapshot")
    }

    fn combine(
        &self,
        other: &Self,
        left_only: bool,
        both: bool,
        right_only: bool,
    ) -> Result<Self, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(Self {
            topology: Arc::clone(&self.topology),
            indices: combine_indices(&self.indices, &other.indices, left_only, both, right_only),
        })
    }

    /// Selects both endpoints of every selected bond, deduplicated in atom
    /// order. Converting back with `Internal` can add other bonds between
    /// those atoms, so this is not generally a lossless round trip.
    pub fn to_atoms(&self) -> AtomSelection {
        AtomSelection::from_atoms(
            Arc::clone(&self.topology),
            self.indices.iter().flat_map(|&index| {
                let bond = self
                    .topology
                    .bond(index)
                    .expect("selected bonds are in the topology");
                [bond.a(), bond.b()]
            }),
        )
        .expect("bond endpoints are topology atoms")
    }

    /// The selected bonds, sorted and unique.
    pub fn indices(&self) -> &[BondIndex] {
        &self.indices
    }

    /// The topology this selection is bound to.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The same topology as a shared handle, without copying it.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// Checks that `topology` shares this selection's layout
    /// ([`Topology::shares_layout`]).
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch)
    /// when the layouts differ.
    pub fn ensure_compatible(&self, topology: &Topology) -> Result<(), EditError> {
        if !self.topology.shares_layout(topology) {
            return Err(EditError::topology_mismatch(TopologyMismatch::Selection));
        }
        Ok(())
    }
}
