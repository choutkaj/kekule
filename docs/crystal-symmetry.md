# Crystal symmetry

A crystal structure states one asymmetric unit. The crystal is that unit
under every operation of the space group and every translation by whole
cells. `kekule::crystal` gives a model the atoms of those other copies that
lie near it, its symmetry mates, so that work on the model can see across a
crystal contact.

```rust
use kekule::crystal::{symmetry_mates, MateScope};
use kekule::macromolecular::StructureInterpretOptions;
use kekule::units::{Quantity, ANGSTROM};

let interpretation = kekule::pdb::parse_str(entry, Default::default())?
    .interpret(StructureInterpretOptions::default())?;
let structure = interpretation.structure();
let crystal = interpretation.provenance().crystal().expect("a crystal");

// Every atom of another copy within 6 Å of the model.
let mates = symmetry_mates(structure, crystal, Quantity::new(6.0, ANGSTROM))?;
for mate in mates.mates() {
    // The model atom it is a copy of, the copy such as 2_655, where it is.
    let (_source, _copy, _position) = (mate.atom(), mate.copy(), mate.position());
}

// The model and the residues of its mates as one structure.
let environment = mates.to_structure(structure, MateScope::Residues)?;
let (_model, _around) = (environment.model(), environment.environment());
```

## Conventions

- **Fractional coordinates** are a point's coordinates in units of the
  cell's vectors, from the cell's origin. A `Crystal` is a `PeriodicCell`
  with a `SpaceGroup`; the cell's vectors and origin are the
  fractionalization.
- A **symmetry operation** sends fractional `x` to `R·x + t`, with `R` of
  integers and `t` in 24ths of a cell. It is written as the International
  Tables write it, `-x+1/2,y,-z`, and read in that notation with either
  letter case, decimal or rational translations, and any order of terms.
- A **symmetry copy** is an operation followed by whole cells. It is written
  `n_klm`, as `_struct_conn.ptnr2_symmetry` writes it: operation `n` counted
  from one, then five plus the cells along a, b and c. `1_555` is the model
  and `2_655` is operation 2 moved one cell along a. The model is the copy
  of the identity (`SpaceGroup::identity_copy`), which every tabulated
  setting and every entry of the archive lists first. A number that does not
  fit a digit puts the three in parentheses: `2_(10,5,5)` is five cells
  along a. PDB `LINK` and `SSBOND` records write the same copy without the
  underscore, `2655`, which reads too.
- **Operations are numbered** in the order the wwPDB archive lists them in
  `REMARK 290`, for every setting the archive uses. Record fields that name
  a copy refer to that order. A list of operations a file states itself
  keeps the file's order.

## Space groups

`SpaceGroup::from_name` reads a setting from a bundled table: the 230 space
groups in 532 settings, 527 tabulated ones and five that only the archive
uses (`C 1 21 1`, `I 1 21 1`, `P 21 21 2 A`, `C 4 21 2`, `F 4 2 2`).
`tools/space-groups` generates the table with cctbx's `sgtbx`, used as a
program, and the archive's `REMARK 290` lists, and records both; the library
parses no Hall or Hermann-Mauguin symbol.

Names are compared without spaces, parentheses or underscores and without
regard to case. Beyond the full symbols the reader takes:

| Written | Read as |
| --- | --- |
| `P 21`, `C 2/c` | The setting with unique axis b, `P 1 21 1`, `C 1 2/c 1` |
| `R 3 :H`, `R 3 :R` | Hexagonal and rhombohedral axes |
| `H 3`, `H 3 2` | Hexagonal axes, as the archive writes them |
| `R 3`, `R 3 2` | Rhombohedral axes; on a hexagonal cell, hexagonal axes, reported |
| `I 41/a :1`, `I 41/a :2` | The origin choice |
| `I 41/a` | The first origin choice, as in the archive |
| `P m 3 m` | `P m -3 m` |
| `P 1-` | `P -1` |

`SpaceGroup::from_operations` takes a list instead: at most 192 operations
that hold the identity and are closed under composition, in the order
given. The group knows its number and name when the list is a tabulated
setting.

## The crystal of an entry

PDB and mmCIF interpretation puts the crystal into the provenance
(`StructureProvenance::crystal`). The structure itself has a periodic cell
only when the model is the whole cell, in P 1; under any other space
group, named or given by listed operations, the model is an asymmetric
unit, its structure has no cell, and `CellOmitted` says so.

| Source | Rule |
| --- | --- |
| `CRYST1`, `_cell` | The cell. The 1 Å placeholder cube of NMR and microscopy entries is no crystal |
| `REMARK 290`, `_space_group_symop.operation_xyz`, `_symmetry_equiv.pos_as_xyz` | The operations, in the stated order, when they are a group. They outrank the name. mmCIF identifiers that are whole numbers order them, and connection records name an operation by its identifier, also when the identifiers are not one to their count |
| `CRYST1` space group, `_symmetry.space_group_name_H-M`, `_space_group.name_H-M_alt` | The setting by name, when no operations are listed or the listed ones are no group |
| `SCALEn`, `_atom_sites.fract_transf_matrix`, `fract_transf_vector` | The cell's orientation and origin, when they differ from the standard ones and the matrix is of a cell with the stated lengths (within 0.1 %) and angles (within 0.1°). The stated lengths and angles stay the cell's |
| `MTRIXn` without the given flag, `_struct_ncs_oper.code` `generate` | Reported; nothing applies them |

What reading finds is a `StructureInterpretIssue::Crystal`:

| `CrystalIssue` | Meaning |
| --- | --- |
| `SpaceGroupUnknown` | The name is no setting and no operations are listed. No crystal |
| `OperationsInvalid` | The listed operations are not a group. The name is read |
| `OperationsDifferFromName` | The listed operations are another group than the named one. They are used |
| `HexagonalAxes` | An unqualified rhombohedral name on a cell with angles 90°, 90°, 120°. Read on hexagonal axes |
| `CellInvalid` | The cell's lengths and angles are no cell. No crystal |
| `CellContradictsSpaceGroup` | An operation does not keep the cell's lengths and angles, as a fourfold axis with a ≠ b. No crystal |
| `FractionalizationStated` | The stated matrix orients or places the cell otherwise than the standard one. It is used |
| `FractionalizationIgnored` | The stated matrix is of another cell. The standard one is used |
| `NcsCopiesAbsent` | Non-crystallographic operators whose copies the entry leaves out. The model is less than the asymmetric unit, and its mates are those of the atoms it holds |
| `SymmetryLink` | A link to a symmetry mate, placed; see below |

## Symmetry mates

`symmetry_mates(structure, crystal, distance)` returns every atom of another
copy within `distance` of an atom of the structure: a `SymmetryMates` with
the copies that have a mate and, for each mate, its source atom, its copy
and its position. `symmetry_mates_with` takes a `parallel::Run` for an
executor and cancellation.

The search takes the model's box in fractional coordinates, lists the copies
whose box can reach it, keeps those whose Cartesian box does, and looks each
atom of those copies up in a grid of cells of the distance over the model's
atoms. Mates come in the order of copies, by operation and then cells along
a, b and c, and within a copy in the order of the structure's atoms, on any
number of threads. A search that would visit more than a million copies is
refused (`CrystalError::CopyLimit`), as a distance of many cells is.

An atom on a special position is its own image under the operations of its
site: an image within 0.5 Å of its own source atom is that atom and never a
mate. `SymmetryMates::special_positions` lists these atoms with the copy
that maps them onto themselves. Such an atom's images under two copies can
coincide; one is kept. The 0.5 Å is the distance within which refinement
programs take a site to be on the special position. Distances are measured
from the atoms as the entry places them: an atom 0.2 Å from an axis is not
moved onto it.

Positions are not wrapped and the model is not moved: the mates are where
the operations put them around the model as it stands. The crystal of a
provenance is in the coordinate frame of the entry, so the model must still
be in it: adding hydrogens, moving side chains and refining keep the frame,
and a superposition onto another structure leaves it.

### The environment as a structure

`SymmetryMates::to_structure(structure, scope)` builds one structure: the
model's atoms first, in their order, then for each copy the residues
(`MateScope::Residues`, the default) or molecules (`MateScope::Molecules`)
that hold a mate, whole. `CrystalEnvironment` gives for every atom its
source atom and its copy, and the two sides as selections, `model()` and
`environment()`, which are the arguments of
`interactions::find_interactions_within`.

A copied atom keeps its chemistry, perception, residue, occupancy and B
factor. The chains of a copy carry its name, so chain `A` of copy `2_655` is
`A-2_655`. With `Residues`, a bond to a residue that is left out is cut and
its atom takes an implicit hydrogen, as in any subset; `Molecules` cuts
nothing and can copy a whole chain for one contact. The result has no cell.

A copy by an improper operation, one with a mirror or an inversion, is
refused (`CrystalError::ImproperCopy`): the represented stereo of its
molecules would be the mirror image's. The space groups of proteins and
nucleic acids have none; `SpaceGroup::is_sohncke` tells. The mates of such a
copy are still found, with their positions.

## Links to symmetry mates

A `_struct_conn` row whose partners have different `ptnr1_symmetry` and
`ptnr2_symmetry`, or a `LINK` or `SSBOND` record whose symmetry fields
differ, joins the model to another copy. Such a link is never a bond of the
structure. With a crystal that has the operation, both partners are placed,
the link is kept in the provenance (`StructureProvenance::symmetry_links`,
a `SymmetryLink` with both atoms and both copies) and reported as
`CrystalIssue::SymmetryLink` with the distance between the placed partners.
Without a crystal, or with an operation the group lacks, the connection is
unresolved (`ConnectionResolutionReason::UnsupportedSymmetry`).

More would be right, and is not done:

- **In a materialized environment the link is a bond.** `to_structure` could
  bond a disulfide or a glycosidic link between the model and the copy and
  record coordination across it. It does not, so the two sulfurs of a
  disulfide across a twofold axis keep their hydrogens as the residue
  templates give them, and callers that care must read `symmetry_links`.
- **Protonation follows links.** A cysteine whose only disulfide is to a
  symmetry mate is read as a thiol. The reader could take the link as it
  takes a link within the model.
- **Writers state neither** the crystal's operations nor these links, so a
  structure written to PDB or mmCIF and read again has lost them. The native
  format keeps both.

## Validation

`bench.py crystal` (see the [benchmark](../benchmarks/README.md#crystal-symmetry))
ran over a set of 326 wwPDB entries chosen for another purpose, structure
preparation: X-ray, neutron, NMR and microscopy entries, as mmCIF and, for
the 323 that have one, as PDB-format files. Mates were searched to 4 Å.

| | mmCIF | PDB format |
| --- | ---: | ---: |
| Entries | 326 | 323 |
| Read | 325 | 322 |
| With a crystal | 284 | 282 |
| Without: no space group stated, or the placeholder cell | 41 | 40 |
| Stated space group not read | 0 | 0 |
| Links to symmetry mates, all placed | 82 | 82 |
| Largest difference from the stated distance, Å | 0.0005 | 0.0055 |
| Crystals whose mates differ between 1, 2 and 12 threads | 0 | 0 |
| Crystals that agree with cctbx | 284 of 284 | 282 of 282 |
| Pairs within 4 Å of a model atom and a mate | 318,068 | 309,533 |
| Atoms on special positions | 94 in 31 entries | 91 in 30 entries |

The entry that is not read, 5PTI, has an atom of element `X`, which
interpretation refuses unless it is told to leave such atoms out. The
crystals are in 27 settings, from `P 1 21 1`
(80 entries) and `P 21 21 21` (75) to `R 3 :H`, `R 3 2 :H` and `I 2 3`. PDB
`LINK` records state a distance to two decimals, hence the larger
difference. Two entries, 1I7K and 3EBX, state a matrix that is not of their
cell, which is refused and reported. Five others state one written from
slightly other lengths than their cell's, in the standard orientation; the
cell's lengths are used, as cctbx uses them.

**Against cctbx.** Agreement means the same space-group number, the same
operations as a set, the same number of pairs over all atoms and over heavy
atoms, and the same shortest heavy-atom distance to 10⁻⁶ Å. cctbx 2026.11
read each entry's cell and space group itself, and counted pairs over the
atoms Kekule read, with two of its settings chosen to count what Kekule
counts. With cctbx's defaults instead, measured on 273 of the mmCIF
crystals, 5 differ by one or two pairs: cctbx then takes a pair up to a
millionth beyond the distance (two entries), and moves an atom within 0.5 Å
of a special position onto it before it measures (three entries). An
independent direct search over all copies gives Kekule's counts for these
five.

**Close contacts.** 742 pairs of heavy atoms of different copies are nearer
than 2.2 Å, counted from both atoms, in 85 of the mmCIF entries. 460 have
an atom of partial occupancy, 30 are stated links, 18 are an atom beside its
own image at a symmetry element, and 234, which are 117 contacts in 43
entries, have no such reason. They are the entries' own: the shortest,
0.794 Å between two serine hydroxyl oxygens in 1FEZ, is also the shortest
distance cctbx finds there. Most are waters, 85 of the 117, and most of the
rest are in entries from before validation was routine (1KVS has 22, 1PPF
13). `bench.py crystal` lists them.

**Time.** The search takes 5 ms for 3U7Q (18,698 atoms, `P 1 21 1`, 636
mate atoms within 4 Å in 10 copies), 6 ms for 1KX5 (16,755 atoms,
`P 21 21 21`, 1,151 mate atoms in 12 copies) and 12 to 30 ms for 3WU2
(53,592 atoms), on a six-core desktop that was doing other work; reading
3U7Q takes most of a second. The times are the same with an executor of 1,
2 or 12 threads: a search this short gains nothing from threads, so they
are used only when each has half a million atoms to place.

## Known gaps

- Copies that an entry leaves to non-crystallographic operators are not
  generated; the mates of such an entry are those of the atoms it holds.
- A copy by an improper operation is not materialized as a structure.
- An unqualified name of a group with two origin choices reads as the first.
  The archive's entries use it so, but a file from elsewhere may mean the
  second; its listed operations, when present, decide.
- Settings the archive does not use take cctbx's order of operations, so a
  copy number in a file of such a setting is only as good as that
  assumption, unless the file lists its operations.
- The PDB and mmCIF writers do not write the crystal back.
- The crystal of a provenance does not follow a rigid motion of its
  structure.
- `MateScope::Residues` cuts bonds between a copied residue and its
  neighbours in the chain.
- Links to symmetry mates are recorded, not applied; see above.
