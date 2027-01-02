//! Reading and writing mmCIF structures.
//!
//! Each data block is interpreted on its own: one selected coordinate model
//! gives a [`kekule_core::structure::Structure`], and the compatible coordinate
//! models of one block a [`kekule_core::structure::StructureSet`]. [`write()`]
//! derives entities from the topology unless a source carries its provenance or
//! states them.
//!
//! Atoms keep the order of their `_atom_site` rows, both when reading and when
//! writing, so a round trip keeps atom indices.
//!
//! ```
//! use kekule::mmcif;
//!
//! let text = "\
//! data_water
//! loop_
//! _atom_site.group_PDB
//! _atom_site.id
//! _atom_site.type_symbol
//! _atom_site.label_atom_id
//! _atom_site.label_comp_id
//! _atom_site.label_asym_id
//! _atom_site.label_entity_id
//! _atom_site.label_seq_id
//! _atom_site.Cartn_x
//! _atom_site.Cartn_y
//! _atom_site.Cartn_z
//! _atom_site.auth_seq_id
//! _atom_site.auth_asym_id
//! _atom_site.pdbx_PDB_model_num
//! HETATM 1 O O   HOH A 1 . 0.000 0.000 0.000 1 A 1
//! HETATM 2 H H1  HOH A 1 . 0.960 0.000 0.000 1 A 1
//! HETATM 3 H H2  HOH A 1 . -0.240 0.930 0.000 1 A 1
//! ";
//! let document = mmcif::parse(text)?;
//! let interpretation = document.interpret()?;
//! assert_eq!(interpretation.structure().atom_count(), 3);
//!
//! let (written, report) = mmcif::write([interpretation.structure()])?;
//! assert!(report.omissions.is_empty());
//! let reread = mmcif::parse(&written)?.interpret()?;
//! assert_eq!(reread.structure().atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Written entities and chains
//!
//! Entity kinds follow canonical classification, not the hierarchy alone.
//! Only the monomers of a chain's sequence are polymer residues, and only
//! their rows state a place (`label_seq_id`): residues that state their
//! place, amino acids and nucleotides, and, in a chain where no residue
//! states a place, residues a monomer's backbone atom bonds. Residues that
//! state their places and bond each other are polymer residues in a
//! molecule of any class, as the D-amino acids of a D-peptide are. A ligand
//! a polymer holds by a bond is a non-polymer; saccharides bonded to each
//! other are a glycan, branched when it has several residues, with or
//! without a PDB reader's provenance.
//!
//! Every entity instance is an asym of its own: each polymer of a chain, each
//! glycan, each non-polymer residue, and a chain's waters together, split where
//! author numbers repeat. Residues whose atoms the provenance gives a
//! `label_asym_id` stay the asym the source names; a residue an edit added is
//! an instance by the same rules, joining that asym only as part of its
//! molecule, its sequence, or its water. A residue of a polymer residue class
//! that states its place and that a chain break leaves alone stays in its
//! chain's polymer asym. Asyms of one component are one non-polymer entity,
//! however much of it they model; for a placeholder component such as `LIG` or
//! `UNL`, only asyms of one chemistry (atoms, charges, hydrogens, and bonds)
//! are. All waters are one entity; each polymer and branched asym is an entity
//! of its own.
//!
//! Every hierarchy chain has asyms of its own, even when chains share a
//! label, as the copies
//! [`TopologyEditor::append`](kekule_core::topology::TopologyEditor::append)
//! appends do. The first chain with a label keeps it as its asym ID and each
//! later one takes it with a copy serial, `A-2`, `A-3`, and so on; a chain
//! without a label takes the first of `A`, `B`, and so on that no chain or
//! asym uses. A chain's first asym takes the chain's asym ID, and each later
//! one the ID with a serial, `A_2`, `A_3`, and so on, skipping IDs in use.
//! `auth_asym_id` keeps the author chain name; all asyms of a chain without
//! one take the chain's asym ID, with a serial, `A-2`, `A-3`, where another
//! chain states that ID, so chains never share a name they did not share.
//!
//! Reading the block back gives one chain per asym, labeled with its asym ID,
//! and the same atoms in the same order, with the same residues and bonds (some
//! may come back in another order, as said below); the chains under one author
//! name hold the residues of the source chains under that name. The source
//! hierarchy keeps its labels as appended; only the written asym IDs tell its
//! chains apart.
//!
//! # Written bonds
//!
//! As the PDB's own files do, a block states only the bonds its reader cannot
//! derive. A residue whose bundled component template, or the protonation
//! variant its hydrogens select, gives it exactly its bonds is left to the
//! template, and the peptide or phosphodiester link between residues adjacent
//! in sequence is left to polymer linkage when it lies within bonding distance
//! in the written coordinates. The bonds of a component without such a
//! template, such as a ligand or a structure read from XYZ, are
//! `_chem_comp_bond` rows, with aromatic and metal-coordination flags, when all
//! its residues bond alike. Every other bond is a `_struct_conn` row: links
//! between residues, dative bonds between residues or without a metal, and the
//! bonds of components whose residues differ. Reading the block back gives
//! every bond with its order, though bonds may come back in another order
//! within a molecule, and residues in the order of their first atoms, so a
//! residue whose atoms an edit appends reads back after its chain's other
//! residues;
//! [`Topology::in_hierarchy_order`](kekule_core::topology::Topology::in_hierarchy_order)
//! puts the atoms in chain order first. Each partner is selected by label and
//! author sequence numbers, so that waters of one asym are told apart.
//!
//! Metal coordination between residues is no bond of the structure: the
//! source's provenance keeps it
//! ([`StructureProvenance::coordination`](crate::provenance::StructureProvenance::coordination)).
//! A block written with its provenance states it as `metalc` rows; a block
//! written from a structure alone has none. A record whose partners the
//! structure no longer has as the provenance recorded them is left out and
//! counted as
//! [`WriteOmission::Coordination`](kekule_core::diagnostics::WriteOmission::Coordination).
// mmCIF: interpretation of parsed documents, which is shared with PDB in
// `io::macromolecular`, and writing.
pub(crate) mod cif;
pub(crate) mod entry_points;
mod interpret;
pub(super) mod write;

pub use write::MmcifEntities;
pub use write::{
    MmcifBlockSource, MmcifEntityClassifications, MmcifSharedCategory, MmcifWriteErrorKind,
    MmcifWriteInput, MmcifWriteOptions,
};

#[cfg(test)]
mod tests;

pub use cif::MmcifBlock;
pub use cif::MmcifDocument;
pub use cif::MmcifEntry;
pub use cif::MmcifItem;
pub use cif::MmcifLoopTable;
pub use cif::MmcifParseOptions;
pub use cif::MmcifValue;
pub use entry_points::{
    parse, parse_reader, parse_reader_with, parse_with, read, write, write_to, write_to_with,
    write_with,
};
