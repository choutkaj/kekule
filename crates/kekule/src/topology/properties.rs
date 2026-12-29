//! Annotations of a topology.
use crate::properties::{
    property_rows, LiveRows, OwnerProperties, PropertyError, PropertyTable, PropertyTableMut,
    RawPropertyTable,
};

use super::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};

property_rows!(AtomIndex, BondIndex, ChainIndex, ResidueIndex,);

/// Annotations scoped to one topology: owner values plus one row per atom,
/// bond, chain, and residue.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TopologyProperties {
    owner: OwnerProperties,
    atoms: PropertyTable<AtomIndex>,
    bonds: PropertyTable<BondIndex>,
    chains: PropertyTable<ChainIndex>,
    residues: PropertyTable<ResidueIndex>,
}

impl TopologyProperties {
    /// Empty annotations with the given numbers of atom, bond, chain, and
    /// residue rows.
    pub(crate) fn with_rows(atoms: usize, bonds: usize, chains: usize, residues: usize) -> Self {
        let mut properties = Self::default();
        properties.atoms.raw_mut().resize_missing(atoms);
        properties.bonds.raw_mut().resize_missing(bonds);
        properties.chains.raw_mut().resize_missing(chains);
        properties.residues.raw_mut().resize_missing(residues);
        properties
    }

    /// Owner-level values.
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

    /// Whether no owner value and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty() && self.tables().iter().all(|table| !table.has_data())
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
    pub(crate) fn chains_mut(&mut self) -> &mut RawPropertyTable {
        self.chains.raw_mut()
    }
    pub(crate) fn residues_mut(&mut self) -> &mut RawPropertyTable {
        self.residues.raw_mut()
    }

    /// The rows `atoms`, `bonds`, `chains`, and `residues` select, in that
    /// order, with the owner values.
    ///
    /// # Errors
    ///
    /// [`PropertyError::InvalidIndex`] when a row is outside its table.
    pub(crate) fn select(
        &self,
        atoms: &[usize],
        bonds: &[usize],
        chains: &[usize],
        residues: &[usize],
    ) -> Result<Self, PropertyError> {
        Ok(Self {
            owner: self.owner.clone(),
            atoms: PropertyTable::from_raw(self.atoms.raw().select_indices(atoms)?),
            bonds: PropertyTable::from_raw(self.bonds.raw().select_indices(bonds)?),
            chains: PropertyTable::from_raw(self.chains.raw().select_indices(chains)?),
            residues: PropertyTable::from_raw(self.residues.raw().select_indices(residues)?),
        })
    }

    fn tables(&self) -> [&RawPropertyTable; 4] {
        [
            self.atoms.raw(),
            self.bonds.raw(),
            self.chains.raw(),
            self.residues.raw(),
        ]
    }

    fn tables_mut(&mut self) -> [&mut RawPropertyTable; 4] {
        [
            self.atoms.raw_mut(),
            self.bonds.raw_mut(),
            self.chains.raw_mut(),
            self.residues.raw_mut(),
        ]
    }
}

/// Length-preserving mutable access to a topology's or a draft's
/// [`TopologyProperties`].
///
/// In a draft, rows are draft indices; the rows of deleted atoms, bonds,
/// chains, and residues accept missing values alone.
#[derive(Debug)]
pub struct TopologyPropertiesMut<'a> {
    properties: &'a mut TopologyProperties,
    live: [LiveRows<'a>; 4],
}

impl std::ops::Deref for TopologyPropertiesMut<'_> {
    type Target = TopologyProperties;

    fn deref(&self) -> &Self::Target {
        self.properties
    }
}

impl<'a> TopologyPropertiesMut<'a> {
    /// Access to every row of a published topology.
    pub(crate) fn new(properties: &'a mut TopologyProperties) -> Self {
        Self::with_live(properties, [LiveRows::All; 4])
    }

    /// Access whose atom, bond, chain, and residue rows are live as `live`
    /// says.
    pub(crate) fn with_live(
        properties: &'a mut TopologyProperties,
        live: [LiveRows<'a>; 4],
    ) -> Self {
        Self { properties, live }
    }

    /// Mutable owner-level values.
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.properties.owner
    }
    /// Mutable atom columns.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, AtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms, self.live[0], None)
    }
    /// Mutable bond columns.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, BondIndex> {
        PropertyTableMut::new(&mut self.properties.bonds, self.live[1], None)
    }
    /// Mutable chain columns.
    pub fn chains_mut(&mut self) -> PropertyTableMut<'_, ChainIndex> {
        PropertyTableMut::new(&mut self.properties.chains, self.live[2], None)
    }
    /// Mutable residue columns.
    pub fn residues_mut(&mut self) -> PropertyTableMut<'_, ResidueIndex> {
        PropertyTableMut::new(&mut self.properties.residues, self.live[3], None)
    }

    /// Removes every owner value and column, keeping row counts.
    pub fn clear(&mut self) {
        self.properties.owner.clear();
        for table in self.properties.tables_mut() {
            table.clear_columns();
        }
    }
}
