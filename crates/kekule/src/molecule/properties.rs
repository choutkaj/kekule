//! Annotations of a molecule definition.
use crate::properties::{
    property_rows, LiveRows, OwnerProperties, PropertyTable, PropertyTableMut, RawPropertyTable,
};

use super::{AtomIndex, BondIndex};

property_rows!(AtomIndex, BondIndex);

/// Annotations scoped to one molecule definition: owner values plus one row
/// per atom and bond slot, addressed by [`AtomIndex`] and [`BondIndex`].
///
/// Published molecules have dense IDs, so every row is live. In a
/// [`crate::molecule::MoleculeEditor`] draft, rows of removed atoms and bonds stay
/// allocated and missing.
#[derive(Debug, Clone, PartialEq)]
pub struct MoleculeProperties {
    owner: OwnerProperties,
    atoms: PropertyTable<AtomIndex>,
    bonds: PropertyTable<BondIndex>,
}

impl MoleculeProperties {
    pub(crate) fn new(atoms: usize, bonds: usize) -> Self {
        Self {
            owner: OwnerProperties::new(),
            atoms: PropertyTable::new(atoms),
            bonds: PropertyTable::new(bonds),
        }
    }

    /// Owner-level values.
    pub fn owner(&self) -> &OwnerProperties {
        &self.owner
    }

    /// One row per atom slot, addressed by [`AtomIndex`].
    pub fn atoms(&self) -> &PropertyTable<AtomIndex> {
        &self.atoms
    }

    /// One row per bond slot, addressed by [`BondIndex`].
    pub fn bonds(&self) -> &PropertyTable<BondIndex> {
        &self.bonds
    }

    /// Whether no owner value and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty() && !self.atoms.has_data() && !self.bonds.has_data()
    }

    pub(crate) fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.owner
    }

    pub(crate) fn atoms_mut(&mut self) -> &mut RawPropertyTable {
        self.atoms.raw_mut()
    }

    pub(crate) fn bonds_mut(&mut self) -> &mut RawPropertyTable {
        self.bonds.raw_mut()
    }
}

/// Length-preserving mutable access to [`MoleculeProperties`].
#[derive(Debug)]
pub struct MoleculePropertiesMut<'a> {
    properties: &'a mut MoleculeProperties,
    atoms_live: LiveRows<'a>,
    bonds_live: LiveRows<'a>,
}

impl std::ops::Deref for MoleculePropertiesMut<'_> {
    type Target = MoleculeProperties;

    fn deref(&self) -> &Self::Target {
        self.properties
    }
}

impl<'a> MoleculePropertiesMut<'a> {
    pub(crate) fn new(
        properties: &'a mut MoleculeProperties,
        atoms_live: LiveRows<'a>,
        bonds_live: LiveRows<'a>,
    ) -> Self {
        Self {
            properties,
            atoms_live,
            bonds_live,
        }
    }

    /// Mutable owner-level values.
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.properties.owner
    }

    /// Mutable atom columns; rows of removed draft atoms accept only missing
    /// values.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, AtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms, self.atoms_live, None)
    }

    /// Mutable bond columns; rows of removed draft bonds accept only missing
    /// values.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, BondIndex> {
        PropertyTableMut::new(&mut self.properties.bonds, self.bonds_live, None)
    }

    /// Removes every owner value and column, keeping row counts.
    pub fn clear(&mut self) {
        self.properties.owner.clear();
        self.properties.atoms.raw_mut().clear_columns();
        self.properties.bonds.raw_mut().clear_columns();
    }
}

#[cfg(test)]
mod tests;
