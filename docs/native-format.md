# Native serialization format

Kekule's native format is the exact persistence of one canonical owner: a
`Molecule`, `Topology`, `Structure`, `StructureSet`, `Weights`, or
`Clustering`. A structure or structure set may carry its structure
interpretation reports, which makes it a `StructureInterpretation` or a
`StructureSetInterpretation`. A structure set may store only the number of
its geometries, kept elsewhere, which makes it a `StructureSetDescription`.
Weights and clusterings are stored beside their set, each in a file of its
own. Scientific formats (SMILES, Molfile, mmCIF, PDB, trajectory codecs) are
interchange formats, not native persistence; see
[Identity and reconstruction](../SPEC.md#identity-and-reconstruction). The
API lives in [`kekule::native`](../crates/kekule/src/lib.rs); the codec is in
[`io/native`](../crates/kekule/src/io/native/mod.rs).

A file in the native format has the extension `.kekule`
(`NATIVE_FILE_EXTENSION`). Readers identify the format by its magic bytes,
not by the file name.

## Design

- **Exact.** A round trip preserves everything that defines molecular and
  topology layout equality: represented chemistry, definitions and instances,
  semantic IDs, dense atom order, hierarchy (label and author identifiers,
  insertion codes, component IDs, atom-site metadata, and child order), and
  classifications with whether each was assigned explicitly. It also
  preserves properties at every scope with their units, molecular adjacency
  order, every geometry of a structure or structure set with its positions,
  cell, occupancies, B factors, velocities, and forces, a set's order, columns,
  column periods, sampling record, and owner properties, the log weights and source of
  weights, and the clusters and representatives of a clustering.
  Interpretation reports round-trip field by field and compare equal.
  Floating-point values are stored as their IEEE-754 bits, so coordinates come
  back bitwise identical (`-0.0` stays `-0.0`).
- **Additive.** A file is a header and a sequence of tagged chunks. New data
  is a new chunk, a new trailing field of a chunk or entry, a new property
  type, or a new issue kind. A reader skips unknown ancillary chunks, unknown
  trailing bytes, and property values and columns of unknown types, and keeps
  unknown issues as they are. The version changes only for a real break.
- **Restored, not republished.** Decoding rebuilds owners through a
  restore path that checks structure only: references, counts, codes, and
  what the in-memory types need. It applies no chemistry policy. The set of
  files a reader accepts never shrinks. See [Restoring](#restoring).
- **Perception is ancillary.** Each perception section is its own ancillary
  chunk with its model, policy, and revision. The reader installs stored
  perception after checking it against the decoded graph. A section that
  fails the check is discarded, never rejecting the file.
- **Bounded.** Declared counts are checked against `NativeReadOptions`
  limits (reported as `LimitExceeded`) before anything is allocated, and
  storage grows only as input bytes arrive, so a short input cannot allocate
  much memory. Dense property columns are the one exception; see
  [Limits](#limits).
- **Streaming.** The writer and reader work on `std::io::Write` and
  `std::io::Read`. The writer encodes through a staging buffer of at most
  128 KiB, plus the entry it is writing for a stereo element, issue,
  alternate-location decision, polymer entity, or assembly, whose length
  precedes its fields. It never holds the whole file. The reader reads exactly the bytes of one
  object, so several objects can follow each other in one stream. Neither
  buffers the caller's I/O: wrap an unbuffered file in `BufReader` or
  `BufWriter`.
- **Canonical.** Equal values encode to equal bytes. The writer emits chunks
  in one fixed order, cuts blocks at fixed sizes, and writes owner properties
  and property columns in key order. The reader rejects keys that are not
  strictly ascending.

## Versioning and compatibility

The header carries one format version, `NATIVE_FORMAT_VERSION`, which is
**1**. The reader reads every version from `NATIVE_FORMAT_OLDEST`, which is
**1**, to the newest. A version above the newest is rejected with
`FormatErrorDetail::NativeVersion` of kind `DiagnosticKind::Unsupported`:
"The input is in native format version 2, written by a newer Kekule. Update
Kekule to read it." Version 0 is not a version and is rejected as invalid.

A file that starts with the magic of the pre-release format (first byte
`0x89`) is rejected with `FormatErrorDetail::NativePreRelease` of kind
`Unsupported`: "The input is in an early pre-release Kekule format that is no
longer read."

### Additions

These change the format without changing the version:

- a new chunk tag, ancillary for derived data a reader may drop and
  recompute, critical for data a reader must not drop;
- a new trailing field of a chunk or of a length-prefixed entry, with a
  stated default for files that lack it;
- a new column of a columnar record, as a trailing field;
- a new property value type, or a new trailing field of `unit`;
- a new issue kind;
- a new object kind;
- a new code of an enumerated field.

An older reader skips an unknown ancillary chunk, ignores trailing bytes it
does not know, drops property values and columns of a type it does not know,
and decodes an unknown issue kind as
`StructureInterpretIssue::Unrecognized`. It reports none of these. It rejects an unknown critical chunk
("written by a newer Kekule") and an unknown object kind. An unknown code of
an enumerated field is rejected as an invalid value, so a new code makes the
files that use it unreadable by older readers. Inside an issue payload, an
unknown code instead makes the issue `Unrecognized`. A newer reader reads every
older file, and gives each absent trailing field its stated default.

An older reader assumes the default of every trailing field it does not know.
A trailing field may therefore hold only data whose default an older reader
may safely assume, such as an annotation it may drop. Data that changes the
meaning of fields an older reader does know needs a new critical chunk.

Fields of a chunk or entry are append-only. A field is never removed,
reordered, or reinterpreted, and a tag or code is never reused. Shared field
encodings (`residue`, `strings`, `packed`, …) are frozen; a change is a new
encoding used by new fields. `unit` is an entry, so it grows by trailing
fields like any entry, and its existing fields are frozen.

### Breaks

A change that an addition cannot express is a real break. It gets a new chunk
tag. The reader keeps a decoder for the old tag beside the new one, so files
with the old tag stay readable. The main decoder never branches on the
version. The version changes only if the container itself changes, which
should never be needed.

### Freezing

The fixture files are kept in generations: `v1/`, then `v1-2/`, `v1-3/`, and
so on. A Kekule release freezes the newest generation: a `RELEASED` file in
its folder marks the freeze (RELEASING.md). Once any generation has been
released:

- `NATIVE_FORMAT_OLDEST` never rises;
- the files of a frozen generation are never regenerated, and the record
  test refuses to write into a folder that holds `RELEASED`;
- a change that alters the bytes of any fixture goes into the newest
  generation without `RELEASED`, or starts the next one when the newest is
  frozen.

The newest generation without `RELEASED` changes in place. Its files and fuzz
seeds are regenerated whenever the layout or a fixture changes:

```sh
cargo test -p kekule --test formats native_versions::record -- --ignored
cargo test -p kekule --lib record_every_issue -- --ignored
```

The fixtures are `.kekule` files in `crates/kekule/tests/fixtures/native/`.
The newest generation holds files of every object kind, every chunk, every
issue kind, every enumerated code, every optional branch and mode, every
packed width, and a chunk of several blocks. Hand-built files add an
unknown ancillary chunk (skipped), an unknown critical chunk (refused), an
unknown issue kind (kept as `Unrecognized` and written back unchanged),
trailing bytes in a known chunk (ignored), and a file with the pre-release
magic (refused with its own error). Tests decode every file of every
generation. A file of the newest generation re-encodes to its own bytes. A
file of a frozen generation decodes to a value equal to its file in the newest
generation. The same files seed the `native` fuzz target.

## Layout

All integers are little-endian and fixed width. `f64` is the little-endian
IEEE-754 bit pattern. There is no padding or alignment.

| Notation | Encoding |
| --- | --- |
| `u8`, `u16`, `u32`, `u64`, `i8`, `i32`, `i64` | Fixed-width little-endian integer |
| `f64` | 8 bytes, `f64::to_bits` little-endian |
| `bool` | `u8`, `0` or `1`; any other value is rejected |
| `count` | `u32` element count |
| `usize` | `u64` |
| `str` | `count` byte length, then that many UTF-8 bytes |
| `opt str` | `u32` length, `0xFFFF_FFFF` meaning absent, then UTF-8 bytes |
| `opt T` | `u8` tag `0` (absent) or `1` (present), then `T` |
| `bits(n)` | `ceil(n / 8)` bytes; bit `i` is bit `i % 8` of byte `i / 8`; unused high bits are zero |
| `[T; n]`, `T[n]` | `n` consecutive `T` without a count |
| `list(T)` | `count`, then that many `T` |
| `strings(n)` | `n` lengths (`u32`, `0xFFFF_FFFF` for absent), then the present strings' UTF-8 bytes, concatenated in order |
| `lists(n)` | `n` lengths (`u32`), then every list's `u32` IDs, concatenated in order |
| `packed(n)` | `width:u8` (1, 2, 4, or 8), then `n` unsigned values of that width, the narrowest that holds the largest |
| `dict(n)` | `value_count:count strings(value_count) index:packed(n)`: a string column through a table of its distinct values, in order of first appearance; `value_count <= n`, and every index names a table value |
| `lines` | `count`, then `packed(count)` source line numbers |

A `required` string column or dictionary has no absent entries.

### Container

```text
file    := header chunk* end
header  := magic[8] version:u32 kind:u8
magic   := 0x8B 'K' 'E' 'K' 0x0D 0x0A 0x1A 0x0A
kind    := 1 molecule | 2 topology | 3 structure | 4 structure set
         | 5 weights | 6 clustering
chunk   := tag[4] block* 0:u32
block   := length:u32 bytes[length]           1 <= length <= 2^31
end     := 'K' 'E' 'N' 'D' crc:u32
```

The magic's non-ASCII first byte and its CR LF, EOF, and LF bytes detect
text-mode transfer damage, as in PNG. Kind `0` is invalid; a kind above `6`
is rejected as written by a newer Kekule.

A tag is four ASCII letters. An uppercase first letter marks a critical
chunk, a lowercase one an ancillary chunk. Kekule's tags are all uppercase or
all lowercase for legibility, but only the first letter carries meaning.
`KEND` is reserved for the end marker. A tag with a byte that is not an ASCII
letter is rejected as damage.

A chunk's payload is the concatenation of its blocks. A zero length ends the
chunk. Every block but a chunk's last holds exactly 65,536 bytes, so block
boundaries follow from the payload alone. Readers accept any block length
from 1 to 2³¹ and give boundaries no meaning. A reader skips a chunk by
walking its block lengths.

`crc` is the CRC-32 (IEEE 802.3, reflected polynomial `0xEDB88320`, as used
by zlib and PNG) of every preceding byte, header and framing included. The
decoded object is returned only after the checksum matches
(`FormatErrorDetail::NativeChecksum` otherwise).

### Chunks

| Tag | Class | Holds |
| --- | --- | --- |
| `MOLE` | critical | One molecule's represented chemistry and properties |
| `pval` | ancillary | The molecule's valence perception |
| `prng` | ancillary | The molecule's ring perception |
| `paro` | ancillary | The molecule's aromaticity perception |
| `pcnj` | ancillary | The molecule's conjugation perception |
| `pres` | ancillary | The molecule's resonance perception |
| `pcip` | ancillary | The molecule's CIP descriptors |
| `TOPO` | critical | A topology's definition classes, instances, atom order, hierarchy, and properties |
| `GEOM` | critical | One geometry |
| `SSET` | critical | A structure set's properties, geometry count, order, columns, and sampling record |
| `GEXT` | critical | Marks a structure set whose geometries are stored elsewhere; empty payload |
| `REPT` | critical | One structure interpretation report |
| `WGHT` | critical | Weights |
| `CLST` | critical | A clustering |

No tag is retired.

Each object kind has one chunk grammar:

```text
molecule kind       := molecule
topology kind       := topology
structure kind      := topology GEOM REPT?
structure set kind  := topology SSET (GEXT | GEOM{n} REPT{n}?)
weights kind        := WGHT
clustering kind     := CLST

molecule            := MOLE pval? prng? paro? pcnj? pres? pcip?
topology            := molecule{d} TOPO
```

`n` is the geometry count `SSET` states, and `d` the definition count `TOPO`
states, at least one. A structure set stores either no reports or one per
geometry, in geometry order, as its `reports` flag states, so a set of no
geometries keeps whether it is interpreted. A structure with a report decodes as a
`StructureInterpretation`, a structure set with reports as a
`StructureSetInterpretation`, and a structure set with `GEXT` as a
`StructureSetDescription`. `GEXT` excludes reports.

The writer emits chunks in this order and nothing else. The reader requires
every known chunk, critical or ancillary, at its place in this order, and
rejects a known chunk out of place. An unknown ancillary chunk may stand at
any chunk boundary, from just after the header to just before the end, and
is skipped: the reader cannot know where a newer writer placed it, and
skipping it is safe wherever it stands. An unknown critical chunk is rejected with `FormatErrorDetail::NativeChunk` of
kind `Unsupported`: "The input holds a "XXXX" chunk written by a newer
Kekule. Update Kekule to read it."

After decoding a known chunk's fields, the reader skips the rest of the
chunk. The fields of every chunk listed below are required.

### Records in chunks

A record repeated within a chunk is stored in one of two ways:

- **Columns.** A record whose fields each have one encoding (fixed-width
  values, strings, optional values, or lists of IDs) is stored field by
  field: every value of one field for all records, then the next field. A new
  per-record field is a new column at the end of the chunk or entry.
- **Entries.** A record whose layout depends on a code, or that nests other
  records, is stored as entries. An entry is `length:u32 payload[length]`,
  and a variant entry is `code length:u32 payload[length]`. An entry's fields
  are append-only like a chunk's, and the reader skips trailing bytes it does
  not know. An entry may hold entries; each lies within its parent's length.

Stereo elements, property values and columns, units, issues,
alternate-location decisions, polymer entities, and assemblies are entries. Atoms, bonds, stereo groups, hierarchy nodes, atom
sites, report atoms and bonds, coordination records, weights, and cluster
assignments are columns. A component that repeats at object level and can be
large is a chunk of its own: each molecule definition, each geometry, and
each report.

### Molecule

Published molecule IDs are dense, so every list is in ID order and each ID is
its position.

```text
MOLE        := atom_count:count
               element:u8[atom_count] isotope:u16[atom_count] charge:i8[atom_count]
               radical_electrons:u8[atom_count] radical_spin:u8[atom_count]
               hydrogens:u8[atom_count] hydrogen_count:u8[atom_count]
               atom_map:u32[atom_count]
               bond_count:count a:u32[bond_count] b:u32[bond_count] order:u8[bond_count]
               adjacency
               element_count:count stereo_element[element_count]
               group_count:count kind:u8[group_count] members:lists(group_count)
               molecule_properties
adjacency   := 0                                 ascending bond-ID order
             | 1 [bond:u32; degree(atom)] for each atom in ID order
```

- `element` is the atomic number (1–118). `isotope` and `atom_map` use `0`
  for none. `radical_electrons` `0` means no radical, and `radical_spin` `0`
  means no explicit spin multiplicity. `hydrogens` is `0` (inferred, count
  `0`) or `1` (fixed `hydrogen_count`).
- Bond `order`: `0` zero, `1` single, `2` double, `3` triple, `4` quadruple,
  `5` dative.
- `adjacency` restores each atom's incident-bond traversal order. Mode `1`
  lists a permutation of each atom's incident bonds.

```text
stereo_element := kind:u8 length:u32 payload
payload        := center:u32 carrier[4] orientation:u8              kind 0, tetrahedral
                | bond:u32 left:u32 right:u32 carrier carrier
                  orientation:u8                                    kind 1, double bond
                | axis:u32 carrier[2] orientation:u8                kind 2, axis
                | center:u32 left:u32 right:u32 carrier carrier
                  orientation:u8                                    kind 3, allene
carrier        := 0 atom:u32 | 1 (implicit hydrogen) | 2 (implicit lone pair)
```

A double-bond element of an odd cumulene names the chain's middle bond and
the chain's ends. An allene element names the middle atom of a cumulated
chain with an even number of double bonds, its two ends, and one carrier on
each end. Orientations are `0` unspecified, then `1`/`2` for
clockwise/counterclockwise (tetrahedral, axis, allene) or together/opposite
(double bond). Stereo group kinds:
`0` absolute, `1` relative, `2` racemic, `3` and, `4` or. An element's group
is implied by group membership.

### Properties and units

```text
owner      := entry_count:count (key:str type:u8 length:u32 value)[entry_count]
value      := bool | i64 | f64 unit | str            type 0, 1, 2, 3
table      := row_count:count column_count:count
              (key:str type:u8 length:u32 column)[column_count]
column     := present:bits(row_count) cell[populated]           type 0, 1, 3
            | unit present:bits(row_count) f64[populated]       type 2
unit       := length:u32 exponent:i32[7] scale:f64 symbol:opt str
```

Keys are valid `PropertyKey`s, strictly ascending in byte order within each
owner or table, skipped entries included. `type` is `0` bool (cells `bool`),
`1` int (`i64`), `2` real (`f64` in the `unit`), or `3` string (`str`). Each
value and column is an entry of `length` bytes, and a reader skips one of a
type it does not know. A stored column has at least one present cell. Unit
exponents are in the order length, mass, time, temperature, amount, charge,
angle; `scale` converts to SI. A unit is an entry too, so a new field of it
is a trailing addition. The writer stores the symbol of the first of
Kekule's unit constants equal to the unit, whatever symbol the unit carries,
and the reader restores it. Equal units therefore encode to equal bytes, and
a unit constant keeps its symbol.

```text
molecule_properties  := owner table(atoms) table(bonds)
topology_properties  := owner table(instances) table(atoms) table(bonds)
                        table(chains) table(residues) table(atom_sites)
geometry_properties  := owner table(atoms) table(bonds)
```

### Perception

```text
pval  := model:u8 revision:u16 validation:u8
         count atom:u32[count] hydrogens:u8[count]
prng  := atom_flags:bits(atom_count) bond_flags:bits(bond_count)
         basis:opt (model:u8 revision:u16 depth_first_fallback:bool
                    ring_count:count atoms:lists(ring_count) bonds:lists(ring_count))
paro  := model:u8 revision:u16 atoms:list(u32) bonds:list(u32)
pcnj  := model:u8 revision:u16 atoms:list(u32) bonds:list(u32)
pres  := model:u8 revision:u16
         group_count:count atoms:lists(group_count) bonds:lists(group_count)
pcip  := revision:u16 count element:u32[count] descriptor:u8[count]
```

`atom_count` and `bond_count` are the molecule's. Models: valence `0`
RDKit-like; validation `0` strict, `1` permissive; ring basis `0` Figueras
SSSR-like; aromaticity `0` RDKit-like, `1` MDL; conjugation `0` RDKit-like;
resonance `0` charge moves. CIP has no model; its revision is that of
Kekule's CIP rules. CIP descriptors: `0` R, `1` S, `2` r, `3` s, `4` seqTrans,
`5` seqCis, `6` E, `7` Z, `8` M, `9` P, `10` m, `11` p. Ring membership is
exact and carries no model.

A **revision** numbers one model's outputs. It starts at 1 and rises whenever
the model's output changes for any input. Stored perception with an older or
newer revision is still installed with the revision it records, so the
installed provenance says which revision produced it. Consumers that
perceive what is missing reuse an installed section only when its model,
policy, and revision are what they would perceive themselves. Stepwise
perception and consumers that require installed perception read stored
sections as they are; perceive again to bring them to this Kekule's
revisions.

The writer stores every installed section by default. With
`NativeWriteOptions::with_perception(false)` it stores only the valence
section, whenever valence is installed, so the inferred hydrogen counts a
user saw survive a later change of the valence model. With
`NativeReadOptions::with_perception(false)` the reader skips every
perception chunk without decoding it.

### Topology

The hierarchy is stored column by column: every value of one field for all
nodes of a kind, then the next field.

```text
TOPO       := definition_count:count class:u8[definition_count]
              explicit:bits(definition_count)
              instance_count:count definition:u32[instance_count]
              atom_order
              chains residues sites
              topology_properties
atom_order := 0                                  instance order, then local atom ID
            | 1 (instance:u32 atom:u32)[atom_count]
chains     := n:count
              label:strings(n)                   required
              author:strings(n)
              residues:lists(n)                  each chain's residues in chain order
residues   := n:count
              name:strings(n)                    required
              label_comp:strings(n)
              author_comp:strings(n)
              has_label_seq:bits(n) label_seq:i32[present]
              author_seq:strings(n)
              insertion_code:strings(n)
              class:u8[n]
              explicit:bits(n)
              sites:lists(n)                     each residue's sites in residue order
sites      := n:count
              (instance:u32 atom:u32)[n]
              type_symbol:strings(n) label_asym:strings(n) auth_asym:strings(n)
              label_atom:strings(n) auth_atom:strings(n)
```

`definition_count` equals the number of molecules before `TOPO`, in
definition ID order. `label_seq` holds one `i32` for each set bit of
`has_label_seq`, in residue order. Molecule classes: `0` protein, `1` DNA,
`2` RNA, `3` carbohydrate, `4` water, `5` ion, `6` small molecule, `7` other.
Residue classes: `0` amino acid, `1` DNA nucleotide, `2` RNA nucleotide, `3`
carbohydrate, `4` water, `5` ion, `6` other. Each residue is listed by
exactly one chain and each site by exactly one residue; a residue's chain and
a site's residue follow from those lists. Stored classes are restored as
stored, explicit or inferred, without classifying again.

### Geometries and structure sets

```text
GEOM         := positions cell:opt cell occupancies b_factors geometry_properties
                velocities:opt vectors forces:opt vectors [origin]
positions    := (x:f64 y:f64 z:f64)[atom_count]
vectors      := (x:f64 y:f64 z:f64)[atom_count]
cell         := (x:f64 y:f64 z:f64)[3] periodic_axes:u8
origin       := x:f64 y:f64 z:f64
occupancies  := scalars
b_factors    := scalars
scalars      := 0 (absent) | 1 present:bits(atom_count) f64[populated]

SSET         := owner geometry_count:count order columns:table(geometry_count)
                sampling:opt sampling reports:bool [periods]
order        := 0                                  (none)
              | 1 times:opt [f64; geometry_count] steps:opt [u64; geometry_count]
                                                   (time)
              | 2 [u64; geometry_count]            (steps)
              | 3 unit [f64; geometry_count]       (a coordinate in that unit)
sampling     := state from_step:u64 potential_energy:opt str method:opt str
                bias:list(str)
state        := temperature:f64 pressure:opt f64
periods      := count (key:str unit min:f64 max:f64)[count]
GEXT         := (empty)
```

Values are in Kekule's canonical units: positions and cell vectors in nm,
B factors in nm², velocities in nm/ps, forces in kJ/(mol·nm), energies in
kJ/mol, temperatures in K, pressures in bar, and time in ps. Cell vectors are
the columns a, b, c; `periodic_axes` bits 0–2 mark a, b, c. `origin` is a
trailing field: the corner the cell vectors start from. It stands only when
the geometry has a cell, and the writer leaves it out when every component
is +0.0, before any later trailing field. Without it the cell starts at the
coordinate origin. An older reader that drops it keeps the cell's lattice and
the atoms' positions, and places the cell at the coordinate origin. Positions and
vectors have exactly the topology's atom count, and geometry property tables
have one row per topology atom and bond.

A structure set stores its geometries in set order, each as a structure's
`GEOM`. A time order stores times, steps, or both, each for every geometry; a
step order a step per geometry; a coordinate order a coordinate per geometry
in its unit. A set's columns are a property table with one row per geometry,
in geometry order. They hold the geometries' scalars, so a set's `GEOM` has
an empty owner map.

A sampling record stores the sampled state's temperature in K and, in the
isothermal-isobaric ensemble, its pressure in bar; the first sampled step;
the keys of the potential-energy column and the bias columns, each named
once; and the method's label.

`periods` is a trailing field: the period of each periodic column, such as a
dihedral's from −180° to 180°, in strictly ascending key order, with its
bounds in its unit. The writer leaves it out when no column has a period.
Without it no column is periodic. An older reader that drops it keeps every
value of the columns and reads them as not periodic.

With `GEXT`, the record is a `StructureSetDescription`: its
`geometry_count` bounds its order and columns as stored geometries would.
`StructureSetDescription::of` describes a set in memory or read from a
trajectory file, so a host stores a file's order, columns, and sampling
record beside the file.

### Weights and clusterings

```text
WGHT    := geometry_count:count source
           has_log_weight:bits(geometry_count) log_weight:f64[present]
source  := 0                                  (equal)
         | 1 temperature:opt f64              (given)
         | 2 temperature:f64 energy:str       (Boltzmann factors of a column)
         | 3 state                            (the bias of a biased run)
CLST    := geometry_count:count cluster_count:count
           assigned:bits(geometry_count) cluster:u32[present]
           representative:u32[cluster_count]
```

Weights store one optional log weight per geometry of their set, the natural
logarithm of its weight; a geometry without one is not a sample. The source
states a temperature in K, and Boltzmann weights also the key of their energy
column. Bias weights store the sampled state. A clustering stores an optional
cluster per geometry and a representative geometry per cluster. A host stores
weights and a clustering beside their set's file and checks their geometry
count against the set's geometries when it reads them.

### Interpretation reports

A report is stored as it is: its IDs name atoms, chains, residues, and
molecule instances of the structure it was interpreted with, and the reader
does not resolve them.

```text
REPT        := block_name:str selected_model:opt str
               entity_definitions:usize coordinate_models:usize
               macromolecules:usize small_molecules:usize
               solvent_molecules:usize applied_connections:usize
               connectivity_candidates:usize
               ignored_coordinate_models:list(str)
               instances
               coordination
               alternate_locations:list(entry(decision))
               issues:list(issue)
               polymer_entities:list(entry(entity))
               assemblies:list(entry(assembly))
               [author_names]
author_names := list(entry(residue chain:str number:str))
entry(T)    := length:u32 T
instances   := n:count
               molecule:packed(n)
               coordinate_model:dict(n)          required
               asym_count:packed(n) asym_id:dict(Σ)            required
               entity_count:packed(n) entity_id:dict(Σ)        required
               kind_count:packed(n) entity_kind:kinds(Σ)
               atom_count:packed(n) bond_count:packed(n)
               atoms(Σ atom_count) bonds(Σ bond_count)
kinds(m)    := code:packed(m) other:dict(code 4 rows)       required
atoms(m)    := atom:refs(m)
               source_line:packed(m) source_order:packed(m)
               atom_site_id:strings(m)
               type_symbol:dict(m)               required
               label_atom_name:dict(m) atom_name:dict(m) auth_atom_name:dict(m)
               label_component_id:dict(m) component_id:dict(m)
               auth_component_id:dict(m)
               label_asym_id:dict(m) asym_id:dict(m) auth_asym_id:dict(m)
               entity_id:dict(m)
               residue_key:dict(m)               required
               author_sequence_id:dict(m) insertion_code:dict(m)
               selected_alternate_location:dict(m)
               entity_kind:kinds(m)
               has_label_sequence:bits(m) label_sequence:i32[present]
               has_occurrence:bits(m) occurrence:packed(present)
bonds(m)    := atoms:refs(2m) evidence:packed(m)
               template_component:dict(evidence 1 rows)      required
               template_variant:dict(evidence 1 rows)
               connection_id:dict(evidence 4 rows)
               connection_type:dict(evidence 4 rows)         required
refs(m)     := 0 local:packed(m)                 atom IDs of each row's instance
             | 1 id:packed(m)                    InstanceAtomId::to_bits
coordination := n:count a:u64[n] b:u64[n]
               connection_id:strings(n) connection_type:strings(n)   required
               has_line:bits(n) source_line:packed(present)
```

`atom_name`, `component_id`, and `asym_id` are required. The atoms and bonds
of every instance are stored in instance order, each instance's in its own
order. `refs` mode `0` holds local atom IDs when every reference is to the
molecule instance of its provenance; mode `1` holds full IDs. Coordination
atoms are `InstanceAtomId::to_bits`. Entity kinds: `0` polymer, `1` branched,
`2` non-polymer, `3` water, `4` another value, stored in `other`. Bond
evidence: `0` component table, `1` template, `2` polymer link, `3` branch
link, `4` connection, `5` distance, `6` hydrogen distance, `7` disulfide, `8`
hydrogen name.

```text
decision     := residue available:list(str) selected:list(str) reason
                selected_lines:lines omitted_lines:lines
reason       := 0 highest occupancy | 1 exact selection | 2 preferred label
              | 3 preferred label unavailable | 4 id:str (source conformation)
residue      := model_id:str asym_id:str position insertion_code:opt str
position     := 0 label:i32 | 1 author:str | 2 author:str repeat:usize
              | 3 component_id:str index:usize
entity       := id:str polymer_type:opt (code:u8 other:str when 9)
                monomers_source:u8 sequence:str sequence_source:u8
                list(monomer) list(entity_instance)
monomer      := number:i32 component_id:str alternatives:list(str)
                code:str origin:u8 parents:list(str)
entity_instance := asym_id:str author_chain_id:opt str chain:opt u32
                   list(sequence_position)
sequence_position := residue:opt u32 author_seq_id:opt str insertion_code:opt str
assembly     := id:str details:opt str oligomeric_details:opt str
                oligomeric_count:opt usize list(generator)
generator    := chains:list(str) list(operation)
operation    := operators:list(str) rotation:f64[9] translation:f64[3]
```

An operation's rotation is its three columns, each `x y z`; its translation
is in the canonical length unit. Polymer types: `0` polypeptide(L), `1`
polypeptide(D), `2` polydeoxyribonucleotide, `3` polyribonucleotide, `4`
DNA/RNA hybrid, `5` peptide nucleic acid, `6` cyclic-pseudo-peptide, `7`
polysaccharide(D), `8` polysaccharide(L), `9` another value. Sequence
sources: `0` stated, `1` derived. Code origins: `0` component, `1` parent,
`2` sequence, `3` unknown.

`author_names` is a trailing field: the chain and number the authors give
each residue the report names in the label namespace, once per residue. The
reader gives each such residue its name; without the field, residues have
none and messages name them by their keys.

#### Issues

```text
issue        := kind:u16 length:u32 payload[length]
```

A known kind reads its fields in the order below and ignores the payload's
trailing bytes. An unknown kind, or a known kind whose payload does not
decode as that kind, decodes to
`StructureInterpretIssue::Unrecognized { kind, bytes }`. It holds the
payload, displays "An issue recorded by a newer Kekule.", and is written back
unchanged. The writer refuses an `Unrecognized` issue whose payload decodes
as its kind, since it would read back as that issue. A payload is bounded by
the input bytes only; the checksum guards it against damage. Kinds are dense
from 0.

These field encodings recur:

| Field | Encoding |
| --- | --- |
| residue | `residue` |
| entity kind | `u8` code as above; `str` follows `4` |
| charged atoms | `list(name:str charge:i8)` |
| neutral centres | `list(name:str hydrogens:u8)` |
| bond order | `u8`, the `order` of a bond |
| template order | `u8`, the `order` of a bond, or `255` for an aromatic template bond |
| number field | `u8`: `0` atom serial numbers, `1` residue numbers |
| connection reason | `u8`: `0` unsupported symmetry, `str` symmetry; `1` missing selector; `2` conflicting selector values, `u8` selector (`0` label alternate-location aliases, `1` label and author alternate locations); `3` conflicting label and author selectors; `4` alternate location omitted, `str` location; `5` no matching atom; `6` multiple matching atoms |
| cell reason | `u8`: `0` incomplete; `1` space group, `str` name; `2` placeholder |
| assembly reason | `u8`: `0` unidentified; `1` no generators; `2` expression, `str`; `3` unknown operator, `str`; `4` unreadable operator, `str`; `5` not a rotation, `str` operator; `6` too many operations |

| Kind | Issue | Fields |
| --- | --- | --- |
| 0 | `EntityTypeInferred` | `asym_id:str` `kind:entity kind` |
| 1 | `ElementsInferredFromAtomNames` | `source_lines:lines` |
| 2 | `ConnectionsIgnored` | `connection_type:str` `count:usize` |
| 3 | `ConnectionUnresolved` | `connection_id:opt str` `connection_type:str` `partner:u8` `source_line:opt usize` `reason:connection reason` |
| 4 | `ConnectionAmbiguous` | `connection_id:opt str` `connection_type:str` `partner:u8` `source_line:opt usize` `candidates:usize` `reason:connection reason` |
| 5 | `CoordinateModelIgnored` | `model_id:str` `atom_site_rows:usize` |
| 6 | `AlternateLocationOmitted` | `atom_name:str` `alt_id:opt str` `residue` `source_line:usize` |
| 7 | `AlternateLocationIncomplete` | `residue` `alternative:str` `missing_atoms:list(str)` |
| 8 | `AlternateLocationOccupancyMissing` | `residue` `source_lines:lines` |
| 9 | `AlternateLocationCombinationRejected` | `residue` `alternative:str` `reason:str` |
| 10 | `AlternateLocationOccupancyTie` | `residues:list(residue)` `alternatives:list(str)` |
| 11 | `ConnectivityCandidatesInferred` | `atom_count:usize` `candidate_count:usize` |
| 12 | `ResidueBondsInferred` | `residue` `component_id:str` `bonds:usize` `neutral_centres` |
| 13 | `HydrogenAttachedByDistance` | `residue` `atom_name:str` `heavy_atom_name:str` |
| 14 | `ChainBreak` | `residue` `next:residue` |
| 15 | `ChargesFromBonds` | `residue` `component_id:str` `charged_atoms` |
| 16 | `ProtonationFromHydrogens` | `residue` `component_id:str` `variant:opt str` `charged_atoms` |
| 17 | `ResidueFragmented` | `residue` `fragments:usize` |
| 18 | `CellOmitted` | `reason:cell reason` `line:usize` `column:opt usize` |
| 19 | `AssemblyOmitted` | `assembly:opt str` `reason:assembly reason` `line:opt usize` |
| 20 | `DisulfideInferred` | `first:residue` `second:residue` |
| 21 | `ForceFieldTemplate` | `residue` `component_id:str` `force_field:str` |
| 22 | `ResidueBondOrdersUnstated` | `residue` `component_id:str` `bonds:usize` `neutral_centres` |
| 23 | `BondNotInTemplate` | `residue` `component_id:str` `first_atom:str` `second_atom:str` |
| 24 | `BondOrderDiffersFromTemplate` | `residue` `component_id:str` `first_atom:str` `second_atom:str` `order:bond order` `template_order:template order` |
| 25 | `PolymerLinkSkipped` | `residue` `next:residue` |
| 26 | `LinkingAtomMissing` | `residue` `next:residue` |
| 27 | `ResidueFitsNoTemplate` | `residue` `component_id:str` |
| 28 | `StatedOrdersDisagreeWithHydrogens` | `residue` `component_id:str` |
| 29 | `MetalValenceIncomplete` | `residue` `component_id:str` `atom_name:str` `valence:u8` |
| 30 | `MetalDonors` | `residue` `component_id:str` `atom_names:list(str)` |
| 31 | `ElementsFromTemplates` | `source_lines:lines` |
| 32 | `UnsignedCharges` | `source_lines:lines` |
| 33 | `HexadecimalNumbers` | `field:number field` `source_line:usize` |
| 34 | `NumbersRestart` | `field:number field` `source_line:usize` |
| 35 | `MetalBondsUnstated` | `residue` `bonds:usize` |
| 36 | `ProtonationAssumed` | `components:list(component_id:str residues:usize)` |
| 37 | `HydrogensMissing` | `residue` `component_id:str` `atoms:list(str)` |
| 38 | `ZeroOccupancyHydrogens` | `residue` `atoms:list(str)` |
| 39 | `HydrogenReplacedByCoordination` | `residue` `component_id:str` `atoms:list(str)` |
| 40 | `StatedChargeKept` | `residue` `component_id:str` `atom_name:str` `stated:i8` `derived:i8` |
| 41 | `StatedChargeRejected` | `residue` `component_id:str` `atom_name:str` `stated:i8` `kept:i8` |
| 42 | `TemplateChargeUnknown` | `residue` `component_id:str` `atoms:list(str)` |
| 43 | `TemplateMissing` | `residue` `component_id:str` |
| 44 | `AtomsMissing` | `residue` `component_id:str` `atoms:list(str)` |
| 45 | `TerminalAtomMissing` | `residue` `component_id:str` `atom_name:str` `anchor:str` |
| 46 | `PolymerLinkMissing` | `residue` `component_id:str` `atom_name:str` |
| 47 | `StatedChargeResonance` | `residue` `component_id:str` `charged_atoms` |
| 48 | `SequenceNotPlaced` | `chain_id:str` |
| 49 | `ChargesFromDictionary` | `residue` `component_id:str` `charged_atoms` `unheld:charged atoms` |
| 50 | `DictionaryAtomsUnmatched` | `residue` `component_id:str` `atoms:list(str)` |
| 51 | `HydrogenWithSeveralBonds` | `residue` `atom_name:str` `bonds:usize` |
| 52 | `HydrogenBeyondTemplateBond` | `residue` `atom_name:str` `anchor_name:str` |
| 53 | `PolymerNeighbourUnmodelled` | `residue` `component_id:str` `atom_name:str` |
| 54 | `ChainIdentifierMissing` | `source_lines:lines` |
| 55 | `AtomNamesRepeated` | `residue` `atom_names:list(str)` `source_lines:lines` |

## Inspecting

`native::inspect` reads a file's container without decoding its object. It
reports the header's version and kind code, one summary per chunk tag in the
order the tags first appear, and how the input ends. A summary gives the
tag's chunk count, payload bytes, and first offset, and whether the tag is
critical and known. The input ends intact, with a checksum that does not
match, or with damaged framing at an offset; the chunks before the damage are
listed. The kind is the header's, so an interpreted structure or structure
set inspects as one without reports; only decoding tells them apart.
Inspection describes inputs that `read` refuses: a newer version, an
unknown kind, an unknown critical chunk, or a checksum that does not match.
It refuses only input that is not in the format: other or pre-release magic
bytes, or a header cut short. The `native_inspect` example prints it:

```sh
cargo run -p kekule --example native_inspect -- structure.kekule
```

## Restoring

The reader rebuilds every owner through a crate-private restore path, not
through `MoleculeEditor` or `TopologyBuilder` publication. The decoder checks
each field as it reads it: codes are known, values are in range and finite
where the type requires it, counts agree, and limits hold. The restore module
([`io/native/restore.rs`](../crates/kekule/src/io/native/restore.rs)) then
makes the fixed set of checks of how a molecule's or topology's parts relate,
listed below. Neither applies chemistry policy: normalization and
publication rules such as the oxohalogen form apply only in editors and
importers. Restoring brings stored stereo into its canonical form, which
never rejects; when that changes an element, the stored CIP descriptors are
discarded, as an edit discards them. It rewrites nothing else. Any failure is
a `diagnostics::FormatError` with `Format::Native`, never a panic.

The checks are frozen. Removing a check is allowed, and adding one is a
format break, so the set of files a reader accepts never shrinks. A test
rejects one case for each restore check below. It accepts the boundary of
each molecule, stereo, and group check, and for topologies an empty
hierarchy, a chain without residues, a residue without sites, and a
reordered atom order.

A restored molecule may hold chemistry today's editors reject, such as an
unnormalized oxohalogen. It reads, writes, and perceives like any molecule.
A change that tightens an editor or publication rule must, in the same
change, make editors repair molecules restored from older files, by
normalizing or pruning what the rule rejects. It must never make them fail
to load or fail to publish.

Restore checks:

| Part | A restored owner is rejected when |
| --- | --- |
| Molecule | it has no atoms |
| | a bond names an atom past the molecule's atoms |
| | a bond joins an atom to itself |
| | two bonds join the same two atoms |
| | a mode-`1` adjacency list is not a permutation of its atom's bonds |
| | it has more than one component |
| Stereo | an element names an atom past the molecule's atoms |
| | an element names a bond past the molecule's bonds |
| | two elements share a focus |
| | a tetrahedral element lists a carrier twice |
| | a tetrahedral carrier atom is not bonded to the center |
| | a neighbor of a tetrahedral center is none of its carriers |
| | a center's fixed hydrogen count differs from its implicit-hydrogen carriers |
| | a double-bond element's bond is not double |
| | a double-bond element's focus atoms are not its bond's ends, or the ends of the odd cumulene around it |
| | an allene element's center is not the middle atom of a cumulated chain whose ends are its focus atoms |
| | a double-bond or allene carrier is a lone pair |
| | a double-bond or allene carrier is the other focus atom or in the chain |
| | a double-bond or allene carrier atom is not bonded to its endpoint |
| | an implicit-hydrogen carrier's endpoint has a fixed count of zero |
| | a double-bond or allene endpoint or an axis end has more than two substituents |
| | an axis carrier is not an atom |
| | an axis carrier is bonded to neither axis end, or to both |
| | both axis carriers are on the same end |
| Stereo groups | a group has no members |
| | a group names an element past the molecule's elements |
| | a group lists a member twice |
| | an element is a member of two groups |
| Topology | it has no instances |
| | an instance names a definition past the stored definitions |
| | a definition has no instance |
| | a mode-`1` atom order has another length than the instances' atoms |
| | a mode-`1` atom order names an atom no instance holds |
| | a mode-`1` atom order lists an atom twice |
| | the residue columns differ in length, or their site lists are not in order |
| | the site columns differ in length, or name a missing metadata row |
| | a chain lists a missing residue |
| | a residue is listed twice |
| | a residue lists a missing site |
| | a site is listed twice |
| | no chain lists a residue |
| | no residue lists a site |
| | two sites place the same atom |
| | a site places an atom no instance holds |

Decoder checks:

| Owner | Checks |
| --- | --- |
| Molecule | Atomic numbers 1–118. A radical's spin is `0` or a multiplicity `m` with `1 <= m <= electrons + 1` and `m` of the other parity than the electron count; no spin without electrons. An inferred hydrogen declaration has count `0`. Known bond orders, stereo kinds, carriers, orientations, and group kinds. |
| Properties | Valid, strictly ascending keys. One row per entity of the table's scope. At least one present cell per column. Units with finite, positive scale. |
| Topology | Known class codes. |
| Geometry | Positions, velocities, and forces finite, one per atom. A cell has finite vectors, at least one periodic axis, and a volume above `f64::EPSILON` nm³; periodic-axis bits above bit 2 are zero. Occupancies and B factors finite. |
| Structure set | One place in the order per geometry; finite times and coordinates. A set's geometry has no owner values. Sampling temperature and pressure finite and positive; valid column keys, each named once; a named column the set holds is a real column of energies. Column periods finite, start below end, keys valid and strictly ascending; a periodic column the set holds is a real column of the period's dimension. Reports, when the set states them, number one per geometry; a description states none. |
| Weights | Finite log weights. A stated temperature finite and positive. |
| Clustering | Every assigned cluster is stored; every representative is a geometry of its own cluster. |
| Report | Known codes outside issue payloads; an issue whose payload does not decode, an unknown code in it included, is kept as `Unrecognized`. Dictionary indices name table values, and a table has no more values than rows. Required strings present. Packed widths 1, 2, 4, or 8. An assembly operation is a rigid motion: every entry of RᵀR and its determinant within 10⁻³ of the identity's. |

Stored perception is checked against the decoded graph section by section,
in chunk order: references in range, ring sets of simple cycles that agree
with ring membership, conjugation and resonance consistent with aromaticity,
inferred hydrogens only on atoms whose count is inferred, and CIP descriptors
of the kind of their element. Each ring or resonance group lists at most the
molecule's atoms and bonds; the lists together are bounded by the input
bytes. A section that fails, holds an unknown code, or cannot be decoded is
discarded, together with the sections that depend on it (conjugation and
resonance on aromaticity). Limit and I/O failures still fail the read. These
checks read only stored values, so a later model or revision cannot make them
fail; a discarded section is perceived again on demand.

Stored perception is installed as stored. A restored definition never counts
as perceived by the default profile, so `Topology::perceived()` perceives it
again whole, and a perceived topology never mixes revisions.

## Limits

`NativeReadOptions` bounds the input bytes; the atoms and bonds of one
molecule or topology (including the instance expansion of a topology), which
also bound atom sites and residue site lists; the geometries of one structure
set, weights, or clustering, a clustering's clusters, hierarchy chains and
residues, property columns and owner values, and the entries of report lists;
and the byte length of one string. The atoms and bonds of one report's
instance provenance count against the atom and bond limits. Block lengths and
skipped chunks count against the input bytes. The defaults are exported as
`DEFAULT_NATIVE_MAX_*` constants. Exceeding a limit is a `FormatError` of
kind `DiagnosticKind::Limit` carrying `LimitExceeded`. A topology can expand
few input bytes into many atoms by instantiating a large definition many
times, so set `max_atoms` to what the caller can hold when decoding untrusted
input.

A dense property column allocates its rows when its presence bits are read:
up to 24 bytes per row, and each row costs at least one input bit. A
column's memory is therefore at most about 192 bytes per input byte, and
its rows are capped by the atom, bond, geometry, and item limits of its
table's scope. An issue payload is bounded by the input bytes only.

A topology holds at most 2³² − 1 atoms, 2³² − 1 bonds, and 2³² − 1 chains,
residues, and sites. A file beyond that capacity fails with a `Limit` error,
whatever the caller's limits. Capacity is a resource bound, not a restore
check.

The writer does not apply read limits. They bound a reader's resources, a
caller may raise them, and a file beyond the defaults is valid. A read that
exceeds one names the limit, so the caller can raise it.

## Identifiers

An identifier is a position in the stored owner. `AtomId`, `BondId`,
`StereoElementId`, `StereoGroupId`, `MoleculeDefinitionId`,
`MoleculeInstanceId`, `ChainId`, `ResidueId`, `AtomSiteId`,
`TopologyAtomIndex`, and `TopologyBondIndex` encode as their `raw()` `u32`,
restored with `new(raw)`. `InstanceAtomId` and `InstanceBondId` encode as
`to_bits()`, a `u64` holding the instance in the high and the local ID in the
low 32 bits, restored with `from_bits`. These encodings are frozen.

Decoding and encoding never change an identifier: a decoded owner has the
IDs of the owner that was written. An edit changes them. A molecule edit's
correspondence maps old atoms, bonds, stereo elements, and stereo groups to
new ones; a topology edit's maps atoms, bonds, residues, and chains only. Interpreting a source file again may
give other IDs. An identifier is meaningful only against the owner it was
taken from or that owner's native round trip.
