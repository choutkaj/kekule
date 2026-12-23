//! Annotations of a geometry.
use crate::diagnostics::{Countable, LengthMismatch};
use crate::properties::{
    property_rows, LiveRows, OwnerProperties, PropertyError, PropertyTable, PropertyTableMut,
    RawPropertyTable,
};
use crate::topology::{TopologyAtomIndex, TopologyBondIndex};

use super::GeometryIndex;

property_rows!(GeometryIndex);

/// Coordinate-dependent annotations of one structure: owner values plus one
/// row per topology atom and bond, in dense topology order.
///
/// A detached structure payload has atom rows only; bond rows are allocated
/// when the payload is bound to a topology.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeometryProperties {
    owner: OwnerProperties,
    atoms: PropertyTable<TopologyAtomIndex>,
    bonds: PropertyTable<TopologyBondIndex>,
}

impl GeometryProperties {
    pub(crate) fn new(atoms: usize) -> Self {
        Self {
            owner: OwnerProperties::new(),
            atoms: PropertyTable::new(atoms),
            bonds: PropertyTable::new(0),
        }
    }

    /// Owner-level values.
    pub fn owner(&self) -> &OwnerProperties {
        &self.owner
    }

    /// One row per topology atom, addressed by its dense [`TopologyAtomIndex`].
    pub fn atoms(&self) -> &PropertyTable<TopologyAtomIndex> {
        &self.atoms
    }

    /// One row per topology bond, addressed by its dense
    /// [`TopologyBondIndex`]; empty until a detached payload is bound to a
    /// topology.
    pub fn bonds(&self) -> &PropertyTable<TopologyBondIndex> {
        &self.bonds
    }

    /// Whether no owner value and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty() && !self.atoms.has_data() && !self.bonds.has_data()
    }

    pub(crate) fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.owner
    }

    /// Whether bond rows can be bound to a topology with `bond_count` bonds:
    /// either they already match or none were allocated yet.
    pub(crate) fn validate_bond_rows(&self, bond_count: usize) -> Result<(), PropertyError> {
        if self.bonds.len() == bond_count || self.bonds.is_empty() {
            return Ok(());
        }
        Err(PropertyError::LengthMismatch(LengthMismatch::new(
            Countable::Value,
            bond_count,
            self.bonds.len(),
        )))
    }

    /// Allocates bond rows after [`Self::validate_bond_rows`] succeeded.
    pub(crate) fn bind_bond_rows(&mut self, bond_count: usize) {
        debug_assert!(self.validate_bond_rows(bond_count).is_ok());
        self.bonds.raw_mut().resize_missing(bond_count);
    }

    pub(crate) fn atoms_raw_mut(&mut self) -> &mut RawPropertyTable {
        self.atoms.raw_mut()
    }

    pub(crate) fn bonds_raw_mut(&mut self) -> &mut RawPropertyTable {
        self.bonds.raw_mut()
    }

    /// Whether the atom and bond tables take the rows of `source`'s, which
    /// has a row for each of `atoms` and `bonds`; see
    /// [`RawPropertyTable::accepts_rows_of`].
    pub(crate) fn accepts_rows_of(&self, source: &Self, atoms: usize, bonds: usize) -> bool {
        source.atoms.len() == atoms
            && source.bonds.len() == bonds
            && self.atoms.raw().accepts_rows_of(source.atoms.raw())
            && self.bonds.raw().accepts_rows_of(source.bonds.raw())
    }

    // Typed tables, for the guards of an editing draft.
    pub(crate) fn atom_table_mut(&mut self) -> &mut PropertyTable<TopologyAtomIndex> {
        &mut self.atoms
    }
    pub(crate) fn bond_table_mut(&mut self) -> &mut PropertyTable<TopologyBondIndex> {
        &mut self.bonds
    }

    /// Grows staged rows with missing values.
    pub(crate) fn resize(&mut self, atoms: usize, bonds: usize) {
        self.atoms.raw_mut().resize_missing(atoms);
        self.bonds.raw_mut().resize_missing(bonds);
    }

    /// Reorders atom rows; `previous[new]` is the old row.
    pub(crate) fn reorder_atoms(&mut self, previous: &[usize]) -> Result<(), PropertyError> {
        self.atoms = PropertyTable::from_raw(self.atoms.raw().select_indices(previous)?);
        Ok(())
    }

    /// Projects atom and bond rows; owner values are dropped because the
    /// projected structure is a new owner.
    pub(crate) fn project(&self, atoms: &[usize], bonds: &[usize]) -> Result<Self, PropertyError> {
        let bonds = if self.bonds.is_empty() {
            RawPropertyTable::new(0)
        } else {
            self.bonds.raw().select_indices(bonds)?
        };
        Ok(Self {
            owner: OwnerProperties::new(),
            atoms: PropertyTable::from_raw(self.atoms.raw().select_indices(atoms)?),
            bonds: PropertyTable::from_raw(bonds),
        })
    }
}

/// Length-preserving mutable access to [`GeometryProperties`].
#[derive(Debug)]
pub struct GeometryPropertiesMut<'a> {
    properties: &'a mut GeometryProperties,
}

impl std::ops::Deref for GeometryPropertiesMut<'_> {
    type Target = GeometryProperties;

    fn deref(&self) -> &Self::Target {
        self.properties
    }
}

impl<'a> GeometryPropertiesMut<'a> {
    pub(crate) fn new(properties: &'a mut GeometryProperties) -> Self {
        Self { properties }
    }

    /// Mutable owner-level values.
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.properties.owner
    }

    /// Mutable topology-atom columns.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, TopologyAtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms, LiveRows::All, None)
    }

    /// Mutable topology-bond columns.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, TopologyBondIndex> {
        PropertyTableMut::new(&mut self.properties.bonds, LiveRows::All, None)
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
