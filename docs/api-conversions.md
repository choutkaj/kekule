# Conversion APIs

As defined in `SPEC.md`, `into_*` transfers ownership, `to_*` retains the
source while producing a converted result, and `as_*` returns a cheap borrowed
view. Ordinary getters and operations use semantic names. Copyable views may take
`self` without consuming their underlying owner.

| Operation | Contract |
| --- | --- |
| `Topology::into_editor()`, `DraftError::into_draft()` | Transfer ownership into a mutable draft. |
| Interpretation `into_topology()`, `into_structure()`, `into_parts()` | Consume the interpretation and extract canonical results. |
| `smiles::read(&str)` and the other formats' `read` | Read borrowed input into a topology or a structure. |
| `smiles::read_record(&str)` and the other line-format `read_record`s | Read borrowed input into a result whose public fields move out (`read.topology`, `read.structure`). |
| `Molecule::to_topology()` | Copy one connected component out as a topology of its own, with the `EditMap` of the copy. |
| Collection item view `to_structure()`, `geometry().clone()` | Materialize an owned structure or geometry while retaining the collection. |
| `Topology::edit()` | Clone into a mutable draft. |
| `Structure::edited(topology, &map, added)` | Carry a structure's geometry over to an edited topology. |
| `StructureSet::into_geometries()` | Consume a set; its geometries move without copying. |
| `MultiTopologySet::from(set)` | Consume a structure set; its geometries move without copying. |
| `MultiTopologySet::filter_topology(k)`, `unify_topology(k)` | Make a structure set while retaining the source; the geometries share their storage. |
| `IndexedFileTrajectoryReader::into_indexed_trajectory()` | Consume a reader into random access by geometry index. |
| `as_structure_view()` (`AsStructureView`) | Return a borrowed projection. |

Enums that applications show or store, such as `BondOrder`, `MoleculeClass` and
`InteractionKind`, have `name()`, which `Display` writes and `str::parse` reads
back, and `ALL`. The names are stable.

Ownership does not imply cost: opening an indexed reader scans input, and copying
a molecule out of a topology copies its atoms. Likewise,
`document.interpret()?.into_structure()` retains the document and consumes only
the temporary interpretation.
`topology.edit()` creates a detached draft; `topology.into_editor()` moves the
topology into its draft. A structure is edited through its topology: finish the
draft, then `structure.edited(topology, &map, added)` remaps the geometry.

Public API regressions verify source retention, conversions of non-cloneable
values, storage transfer, view materialization, and editor recovery.
