//! The dense indices of a topology's atoms, bonds, residues, and chains.

fixed_u32_id!(
    /// The position of one atom in a [`Topology`](super::Topology)'s atom
    /// column, and the row of its coordinates and properties.
    ///
    /// Meaningful for topologies sharing one layout
    /// ([`Topology::shares_layout`](super::Topology::shares_layout)). An edit
    /// renumbers atoms; its [`EditMap`](super::EditMap) maps the old indices
    /// to the new ones.
    AtomIndex,
    "atom"
);

fixed_u32_id!(
    /// The position of one bond in a [`Topology`](super::Topology)'s bond
    /// column; see [`AtomIndex`].
    BondIndex,
    "bond"
);

fixed_u32_id!(
    /// The position of one residue in a [`Topology`](super::Topology)'s
    /// hierarchy. Residues are numbered in chain order; see [`AtomIndex`].
    ResidueIndex,
    "residue"
);

fixed_u32_id!(
    /// The position of one chain in a [`Topology`](super::Topology)'s
    /// hierarchy; see [`AtomIndex`].
    ChainIndex,
    "chain"
);
