//! Annotations of a topology.
use crate::failure::{Countable, LengthMismatch};
use crate::properties::{
    property_rows, LiveRows, OwnerProperties, PropertyError, PropertyTable, PropertyTableMut,
    RawPropertyTable,
};

use super::{
    AtomSiteId, ChainId, MoleculeInstanceId, ResidueId, TopologyAtomIndex, TopologyBondIndex,
};

property_rows!(
    MoleculeInstanceId,
    TopologyAtomIndex,
    TopologyBondIndex,
    ChainId,
    ResidueId,
    AtomSiteId,
);

/// Annotations scoped to one topology: owner values plus dense rows for
/// molecule instances, atoms, bonds, chains, residues, and atom sites.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TopologyProperties {
    owner: OwnerProperties,
    molecule_instances: PropertyTable<MoleculeInstanceId>,
    atoms: PropertyTable<TopologyAtomIndex>,
    bonds: PropertyTable<TopologyBondIndex>,
    chains: PropertyTable<ChainId>,
    residues: PropertyTable<ResidueId>,
    atom_sites: PropertyTable<AtomSiteId>,
}

impl TopologyProperties {
    /// Owner-level values.
    pub fn owner(&self) -> &OwnerProperties {
        &self.owner
    }
    /// One row per molecule instance, addressed by [`MoleculeInstanceId`].
    pub fn molecule_instances(&self) -> &PropertyTable<MoleculeInstanceId> {
        &self.molecule_instances
    }
    /// One row per topology atom, addressed by its dense [`TopologyAtomIndex`].
    pub fn atoms(&self) -> &PropertyTable<TopologyAtomIndex> {
        &self.atoms
    }
    /// One row per topology bond, addressed by its dense [`TopologyBondIndex`].
    pub fn bonds(&self) -> &PropertyTable<TopologyBondIndex> {
        &self.bonds
    }
    /// One row per hierarchy chain, addressed by [`ChainId`].
    pub fn chains(&self) -> &PropertyTable<ChainId> {
        &self.chains
    }
    /// One row per hierarchy residue, addressed by [`ResidueId`].
    pub fn residues(&self) -> &PropertyTable<ResidueId> {
        &self.residues
    }
    /// One row per hierarchy atom site, addressed by [`AtomSiteId`].
    pub fn atom_sites(&self) -> &PropertyTable<AtomSiteId> {
        &self.atom_sites
    }

    /// Whether no owner value and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty() && self.tables().iter().all(|table| !table.has_data())
    }

    pub(crate) fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.owner
    }
    pub(crate) fn molecule_instances_mut(&mut self) -> &mut RawPropertyTable {
        self.molecule_instances.raw_mut()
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
    pub(crate) fn atom_sites_mut(&mut self) -> &mut RawPropertyTable {
        self.atom_sites.raw_mut()
    }

    // Typed tables, for the guards of an editing draft.
    pub(crate) fn atom_table_mut(&mut self) -> &mut PropertyTable<TopologyAtomIndex> {
        &mut self.atoms
    }
    pub(crate) fn bond_table_mut(&mut self) -> &mut PropertyTable<TopologyBondIndex> {
        &mut self.bonds
    }
    pub(crate) fn chain_table_mut(&mut self) -> &mut PropertyTable<ChainId> {
        &mut self.chains
    }
    pub(crate) fn residue_table_mut(&mut self) -> &mut PropertyTable<ResidueId> {
        &mut self.residues
    }
    pub(crate) fn atom_site_table_mut(&mut self) -> &mut PropertyTable<AtomSiteId> {
        &mut self.atom_sites
    }

    pub(crate) fn resize_atoms(&mut self, len: usize) {
        self.atoms.raw_mut().resize_missing(len);
    }

    pub(crate) fn resize_bonds(&mut self, len: usize) {
        self.bonds.raw_mut().resize_missing(len);
    }

    /// Whether every table takes the rows of `source`'s; see
    /// [`RawPropertyTable::accepts_rows_of`].
    pub(crate) fn accepts_rows_of(&self, source: &Self) -> bool {
        self.tables()
            .into_iter()
            .zip(source.tables())
            .all(|(own, from)| own.accepts_rows_of(from))
    }

    pub(crate) fn resize_domains(&mut self, dimensions: [usize; 6]) {
        for (table, len) in self.tables_mut().into_iter().zip(dimensions) {
            // Extension appends missing values. A shorter hierarchy replacement
            // must not truncate populated annotations before publication checks.
            if !table.has_data() || len >= table.len() {
                table.resize_missing(len);
            }
        }
    }

    pub(crate) fn validate_dimensions(&self, dimensions: [usize; 6]) -> Result<(), PropertyError> {
        for (table, expected) in self.tables().into_iter().zip(dimensions) {
            if table.len() != expected {
                return Err(PropertyError::LengthMismatch(LengthMismatch::new(
                    Countable::Value,
                    expected,
                    table.len(),
                )));
            }
        }
        Ok(())
    }

    /// Projects entity rows through one operation's correspondence; owner
    /// values are dropped because the projected system is a new owner.
    pub(crate) fn project(
        &self,
        molecule_instances: &[Option<usize>],
        atoms: &[usize],
        bonds: &[usize],
        chains: &[usize],
        residues: &[usize],
        atom_sites: &[usize],
    ) -> Result<Self, PropertyError> {
        Ok(Self {
            owner: OwnerProperties::new(),
            molecule_instances: PropertyTable::from_raw(
                self.molecule_instances
                    .raw()
                    .select_optional_indices(molecule_instances)?,
            ),
            atoms: PropertyTable::from_raw(self.atoms.raw().select_indices(atoms)?),
            bonds: PropertyTable::from_raw(self.bonds.raw().select_indices(bonds)?),
            chains: PropertyTable::from_raw(self.chains.raw().select_indices(chains)?),
            residues: PropertyTable::from_raw(self.residues.raw().select_indices(residues)?),
            atom_sites: PropertyTable::from_raw(self.atom_sites.raw().select_indices(atom_sites)?),
        })
    }

    fn tables(&self) -> [&RawPropertyTable; 6] {
        [
            self.molecule_instances.raw(),
            self.atoms.raw(),
            self.bonds.raw(),
            self.chains.raw(),
            self.residues.raw(),
            self.atom_sites.raw(),
        ]
    }

    fn tables_mut(&mut self) -> [&mut RawPropertyTable; 6] {
        [
            self.molecule_instances.raw_mut(),
            self.atoms.raw_mut(),
            self.bonds.raw_mut(),
            self.chains.raw_mut(),
            self.residues.raw_mut(),
            self.atom_sites.raw_mut(),
        ]
    }
}

/// Length-preserving mutable access to staged or published [`TopologyProperties`].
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
    /// Mutable owner-level values.
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.properties.owner
    }
    /// Mutable molecule-instance columns.
    pub fn molecule_instances_mut(&mut self) -> PropertyTableMut<'_, MoleculeInstanceId> {
        PropertyTableMut::new(&mut self.properties.molecule_instances, LiveRows::All, None)
    }
    /// Mutable topology-atom columns.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, TopologyAtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms, LiveRows::All, None)
    }
    /// Mutable topology-bond columns.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, TopologyBondIndex> {
        PropertyTableMut::new(&mut self.properties.bonds, LiveRows::All, None)
    }
    /// Mutable chain columns.
    pub fn chains_mut(&mut self) -> PropertyTableMut<'_, ChainId> {
        PropertyTableMut::new(&mut self.properties.chains, LiveRows::All, None)
    }
    /// Mutable residue columns.
    pub fn residues_mut(&mut self) -> PropertyTableMut<'_, ResidueId> {
        PropertyTableMut::new(&mut self.properties.residues, LiveRows::All, None)
    }
    /// Mutable atom-site columns.
    pub fn atom_sites_mut(&mut self) -> PropertyTableMut<'_, AtomSiteId> {
        PropertyTableMut::new(&mut self.properties.atom_sites, LiveRows::All, None)
    }

    /// Removes every owner value and column, keeping row counts.
    pub fn clear(&mut self) {
        self.properties.owner.clear();
        for table in self.properties.tables_mut() {
            table.clear_columns();
        }
    }
}
