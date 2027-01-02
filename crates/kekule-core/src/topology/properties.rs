//! Annotations of a topology.
use crate::diagnostics::EditError;
use crate::properties::{property_rows, OwnerProperties, PropertyTable, PropertyTableMut};

use super::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};

property_rows!(AtomIndex, BondIndex, ChainIndex, ResidueIndex);

/// Annotations of one topology: scalars plus one row per atom, bond, chain,
/// and residue.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TopologyProperties {
    owner: OwnerProperties,
    atoms: PropertyTable<AtomIndex>,
    bonds: PropertyTable<BondIndex>,
    chains: PropertyTable<ChainIndex>,
    residues: PropertyTable<ResidueIndex>,
}

impl TopologyProperties {
    test_support_fn! {
        /// Empty annotations with the given numbers of atom, bond, chain, and
        /// residue rows. Not part of the API.
        fn with_rows(atoms: usize, bonds: usize, chains: usize, residues: usize) -> Self {
            Self {
                owner: OwnerProperties::new(),
                atoms: PropertyTable::new(atoms),
                bonds: PropertyTable::new(bonds),
                chains: PropertyTable::new(chains),
                residues: PropertyTable::new(residues),
            }
        }
    }

    /// Scalars of the topology as a whole.
    pub fn owner(&self) -> &OwnerProperties {
        &self.owner
    }
    /// One row per atom.
    pub fn atoms(&self) -> &PropertyTable<AtomIndex> {
        &self.atoms
    }
    /// One row per bond.
    pub fn bonds(&self) -> &PropertyTable<BondIndex> {
        &self.bonds
    }
    /// One row per chain.
    pub fn chains(&self) -> &PropertyTable<ChainIndex> {
        &self.chains
    }
    /// One row per residue.
    pub fn residues(&self) -> &PropertyTable<ResidueIndex> {
        &self.residues
    }

    /// Whether no scalar and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty()
            && !self.atoms.has_data()
            && !self.bonds.has_data()
            && !self.chains.has_data()
            && !self.residues.has_data()
    }

    #[doc(hidden)]
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.owner
    }
    #[doc(hidden)]
    pub fn atoms_mut(&mut self) -> &mut PropertyTable<AtomIndex> {
        &mut self.atoms
    }
    #[doc(hidden)]
    pub fn bonds_mut(&mut self) -> &mut PropertyTable<BondIndex> {
        &mut self.bonds
    }
    #[doc(hidden)]
    pub fn chains_mut(&mut self) -> &mut PropertyTable<ChainIndex> {
        &mut self.chains
    }
    #[doc(hidden)]
    pub fn residues_mut(&mut self) -> &mut PropertyTable<ResidueIndex> {
        &mut self.residues
    }

    /// The rows `atoms`, `bonds`, `chains`, and `residues` select, in that
    /// order, with the scalars.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// when a row is outside its table.
    pub(crate) fn select(
        &self,
        atoms: &[usize],
        bonds: &[usize],
        chains: &[usize],
        residues: &[usize],
    ) -> Result<Self, EditError> {
        Ok(Self {
            owner: self.owner.clone(),
            atoms: self.atoms.select_indices(atoms)?,
            bonds: self.bonds.select_indices(bonds)?,
            chains: self.chains.select_indices(chains)?,
            residues: self.residues.select_indices(residues)?,
        })
    }
}

/// Writes to a topology's or a topology editor's [`TopologyProperties`] that
/// keep every row count.
///
/// In an editor, rows are draft indices; the rows of deleted atoms, bonds,
/// chains, and residues fail reads and accept only missing values.
#[derive(Debug)]
pub struct TopologyPropertiesMut<'a> {
    properties: &'a mut TopologyProperties,
}

impl std::ops::Deref for TopologyPropertiesMut<'_> {
    type Target = TopologyProperties;

    fn deref(&self) -> &Self::Target {
        self.properties
    }
}

impl<'a> TopologyPropertiesMut<'a> {
    pub(crate) fn new(properties: &'a mut TopologyProperties) -> Self {
        Self { properties }
    }

    /// Mutable scalars.
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.properties.owner
    }
    /// Mutable atom columns.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, AtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms)
    }
    /// Mutable bond columns.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, BondIndex> {
        PropertyTableMut::new(&mut self.properties.bonds)
    }
    /// Mutable chain columns.
    pub fn chains_mut(&mut self) -> PropertyTableMut<'_, ChainIndex> {
        PropertyTableMut::new(&mut self.properties.chains)
    }
    /// Mutable residue columns.
    pub fn residues_mut(&mut self) -> PropertyTableMut<'_, ResidueIndex> {
        PropertyTableMut::new(&mut self.properties.residues)
    }

    /// Removes every scalar and column, keeping row counts.
    pub fn clear(&mut self) {
        self.properties.owner.clear();
        self.properties.atoms.clear();
        self.properties.bonds.clear();
        self.properties.chains.clear();
        self.properties.residues.clear();
    }
}
