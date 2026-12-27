# Conversion APIs

As defined in `SPEC.md`, `into_*` transfers ownership, `to_*` retains the
source while producing a converted result, and `as_*` returns a cheap borrowed
view. Ordinary getters and operations use semantic names. Copyable views may take
`self` without consuming their underlying owner.

| Operation | Contract |
| --- | --- |
| `Molecule::into_editor()`, `DraftError::into_draft()` | Transfer ownership into a mutable draft. |
| Interpretation `into_molecule()`, `into_molecules()`, `into_structure()`, `into_parts()` | Consume the interpretation and extract canonical results. |
| `smiles::to_molecules(&str)`, `smiles::to_topology(&str)` | Interpret borrowed input. |
| Collection item view `to_structure()`, `payload().clone()` | Materialize an owned structure or payload while retaining the collection. |
| `Structure::to_editor()`, `Topology::to_editor()` | Clone into a mutable draft. |
| `Structure::into_editor()`, `Topology::into_editor()` | Consume the owner into a mutable draft. |
| `Quantity::to_unit(unit)` | Convert a borrowed, cloneable payload. |
| `Quantity::into_unit(unit)`, `Quantity::into_value()` | Consume the quantity; the payload need not be cloneable. |
| `FrameBuffer::into_geometry()` | Consume a buffer; its geometry and place move without copying. |
| `MemoryTrajectoryWriter::into_structure_set()` | Transfer writer ownership. |
| `as_structure_view()` (`AsStructureView`), `Quantity::as_ref()`, `PropertyKey::as_str()` | Return borrowed projections. |

Enums that applications show or store, such as `BondOrder`, `MoleculeClass` and
`InteractionKind`, have `name()`, which `Display` writes and `str::parse` reads
back, and `ALL`. The names are stable.

Ownership does not imply cost: opening an indexed reader scans input, and extracting
molecules from shared topology may clone definitions. Likewise,
`document.interpret(options)?.into_structure()` retains the document and consumes only
the temporary interpretation.
`structure.to_editor()` creates a detached draft; `structure.into_editor()` moves the
structure into its draft.

Public API regressions verify source retention, conversions of non-cloneable
values, storage transfer, view materialization, and editor recovery.
