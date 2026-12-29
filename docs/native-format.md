# Native serialization format

Kekule's native format is the exact persistence of one canonical owner: a
`Topology`, `Structure`, or `StructureSet`. A structure or structure set may
carry the provenance of its source, which makes it a `SourcedStructure` or a
`SourcedStructureSet`. A structure set may store only the number of its
geometries, kept elsewhere, which makes it a `StructureSetDescription`.
Analysis results, such as weights and clusterings, are not native objects:
the host that computes them persists them. Scientific formats (SMILES,
Molfile, mmCIF, PDB, trajectory codecs) are interchange formats, not native
persistence; see [Formats](../SPEC.md#formats). The API lives in
[`kekule::native`](../crates/kekule/src/native.rs); the codec is in
[`io/native`](../crates/kekule/src/io/native/mod.rs).

A file in the native format has the extension `.kekule`
(`NATIVE_FILE_EXTENSION`). Readers identify the format by its magic bytes,
not by the file name.

## Design

- **Exact.** A round trip preserves everything topology equality compares:
  atoms, bonds, and represented stereo at their indices, and the hierarchy
  (chains and residues in order with their label and author identifiers,
  component IDs, sequence numbers, and insertion codes, each atom's residue,
  and its label and author names). It also preserves properties at every
  scope with their units, every geometry of a structure or structure set with
  its positions, cell, occupancies, B factors, velocities, and forces, a
  set's order, columns, column periods, and owner properties.
  Provenance round-trips field by field and compares equal. It is what the
  source states about the structure: identifiers, coordination, sequences, and
  assemblies. How an interpretation went, with its issues, choices, and bond
  evidence, belongs to that interpretation's report and is not stored.
  Floating-point values are stored as their IEEE-754 bits, so coordinates come
  back bitwise identical (`-0.0` stays `-0.0`).
- **Additive.** A file is a header and a sequence of tagged chunks. New data
  is a new chunk, a new trailing field of a chunk or entry, or a new property
  type. A reader skips unknown ancillary chunks, unknown trailing bytes, and
  property values and columns of unknown types, and reads an unknown
  annotation code as its unknown or default value. The version changes only
  for a real break.
- **Built like any reader's.** Decoding builds a topology through a fresh
  `TopologyEditor` and publishes it, so a stored topology passes the checks
  every reader's topology passes, and keeps every stored index. See
  [Restoring](#restoring).
- **Derived state is not stored.** Perception, molecules, and classes are
  derived from the represented state, so the format stores none of them. A
  decoded topology has no perception and derives it on demand. An atom's
  incident-bond traversal order is not stored either; equality ignores it.
- **Bounded.** Declared counts are checked against `NativeReadOptions`
  limits (reported as `LimitExceeded`) before anything is allocated, and
  storage grows only as input bytes arrive, so a short input cannot allocate
  much memory. Dense property columns are the one exception; see
  [Limits](#limits).
- **Streaming.** The writer and reader work on `std::io::Write` and
  `std::io::Read`. The writer encodes through a staging buffer of at most
  128 KiB, plus the entry it is writing for a stereo element, polymer entity,
  or assembly, whose length precedes its fields. It never holds the whole file. The reader reads exactly the bytes of one
  object, so several objects can follow each other in one stream. Neither
  buffers the caller's I/O: wrap an unbuffered file in `BufReader` or
  `BufWriter`.
- **Canonical.** Equal values encode to equal bytes. The writer emits chunks
  in one fixed order, cuts blocks at fixed sizes, and writes owner properties
  and property columns in key order. The reader rejects keys that are not
  strictly ascending.

## Versioning and compatibility

The header carries one format version, `NATIVE_FORMAT_VERSION`, which is
**2**. The reader reads every version from `NATIVE_FORMAT_OLDEST`, which is
**2**, to the newest. Before the first release the format changes freely
and keeps no readers for older versions: version 2 dropped the molecule
kind, molecule definitions and instances, atom sites, classes, and stored
perception of version 1. A version outside the range is rejected with
`NativeReadErrorKind::Version` of kind `DiagnosticKind::Unsupported`: "The
input is in native format version 3, written by a newer Kekule. Update
Kekule to read it." for a newer one, and "The input is in native format
version 1, which this Kekule no longer reads. Write it again with the Kekule
that wrote it, in another format." for an older one. Version 0 is not a
version and is rejected as invalid.

A file that starts with the magic of the pre-release format (first byte
`0x89`) is rejected with `NativeReadErrorKind::PreRelease` of kind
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
- a new object kind;
- a new code of an annotation enum (see [Enumerated codes](#enumerated-codes)).

An older reader skips an unknown ancillary chunk, ignores trailing bytes it
does not know, drops property values and columns of a type it does not
know, and reads an unknown annotation code as its unknown or default value.
It reports none of these. It rejects an unknown critical chunk
("written by a newer Kekule") and an unknown object kind. A new code of a
structural enum is a real break: an older reader rejects it as an invalid
value. A newer reader reads every older file, and gives each absent trailing
field its stated default.

### Enumerated codes

An enumerated field is either an annotation or structural. An annotation
classifies or describes what the file holds; dropping it to its unknown or
default value leaves every other field meaning what it meant. A structural
code decides what the other fields are, how many follow, or how they are
read, so an older reader cannot guess it.

| Annotation enum | An unknown code reads as |
|---|---|
| Entity kind | `EntityKind::Other` with an empty name |
| Entity polymer type | no polymer type |
| Sequence and monomer source | `SequenceSource::Derived`, never `Stated` |
| Code origin | `CodeOrigin::Unknown` |

Structural enums refuse the file on an unknown code: the object kind (as
written by a newer Kekule), bond order, stereo element kind, carrier,
orientation, and group kind, atomic number, radical, hydrogen declaration,
order kind, packed width, and every presence, option, and boolean byte. A
property value or column of an unknown type is dropped.

A new annotation code carries no payload: its meaning is the code alone, so
an older reader that reads it as the fallback skips nothing. Data a new
annotation needs goes into a trailing field or a new chunk.

An older reader assumes the default of every trailing field it does not know.
A trailing field may therefore hold only data whose default an older reader
may safely assume, such as an annotation it may drop. Data that changes the
meaning of fields an older reader does know needs a new critical chunk.

Fields of a chunk or entry are append-only. A field is never removed,
reordered, or reinterpreted, and a tag or code is never reused. Shared field
encodings (`strings`, `packed`, …) are frozen; a change is a new
encoding used by new fields. `unit` is an entry, so it grows by trailing
fields like any entry, and its existing fields are frozen.

### Breaks

A change that an addition cannot express is a real break. Before the first
release, a break raises both versions and drops the old decoder. Once a
generation is released, a break gets a new chunk tag instead: the reader
keeps a decoder for the old tag beside the new one, so files with the old tag
stay readable, and the main decoder never branches on the version.

### Freezing

The fixture files are kept in generations: `v2/`, then `v2-2/`, `v2-3/`, and
so on, named by the format version they hold. A Kekule release freezes the newest generation: a `RELEASED` file in
its folder marks the freeze (RELEASING.md). Once any generation has been
released:

- `NATIVE_FORMAT_OLDEST` never rises, and a break gets a new chunk tag, not a
  new version;
- the files of a frozen generation are never regenerated, and the record
  test refuses to write into a folder that holds `RELEASED`;
- a change that alters the bytes of any fixture goes into the newest
  generation without `RELEASED`, or starts the next one when the newest is
  frozen.

The newest generation without `RELEASED` changes in place. Its files and fuzz
seeds are regenerated whenever the layout or a fixture changes:

```sh
cargo test -p kekule --test formats native_versions::record -- --ignored
cargo test -p kekule --lib record_every_code -- --ignored
```

The fixtures are `.kekule` files in `crates/kekule/tests/fixtures/native/`.
The newest generation holds files of every object kind, every chunk, every
enumerated code, every optional branch and mode, every
packed width, and a chunk of several blocks. Hand-built files add an
unknown ancillary chunk (skipped), an unknown critical chunk (refused),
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

A `required` string column or dictionary has no absent entries.

### Container

```text
file    := header chunk* end
header  := magic[8] version:u32 kind:u8
magic   := 0x8B 'K' 'E' 'K' 0x0D 0x0A 0x1A 0x0A
kind    := 1 topology | 2 structure | 3 structure set
chunk   := tag[4] block* 0:u32
block   := length:u32 bytes[length]           1 <= length <= 2^31
end     := 'K' 'E' 'N' 'D' crc:u32
```

The magic's non-ASCII first byte and its CR LF, EOF, and LF bytes detect
text-mode transfer damage, as in PNG. Kind `0` is invalid; a kind above `3`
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
(`NativeReadErrorKind::Checksum` otherwise).

### Chunks

| Tag | Class | Holds |
| --- | --- | --- |
| `TOPO` | critical | A topology's atoms, bonds, stereo, hierarchy, and properties |
| `GEOM` | critical | One geometry |
| `SSET` | critical | A structure set's properties, geometry count, order, columns, and column periods |
| `GEXT` | critical | Marks a structure set whose geometries are stored elsewhere; empty payload |
| `PROV` | critical | The provenance of one structure or geometry |

The tags `MOLE`, `pval`, `prng`, `paro`, `pcnj`, `pres`, and `pcip` of version
1 are retired and never reused.

Each object kind has one chunk grammar:

```text
topology kind       := TOPO
structure kind      := TOPO GEOM PROV?
structure set kind  := TOPO SSET (GEXT | GEOM{n} PROV{n}?)
```

`n` is the geometry count `SSET` states. A structure set stores either no
provenance or one per geometry, in geometry order, as its `provenance` flag
states, so a set of no geometries keeps whether it has provenance. A
structure with provenance decodes as a `SourcedStructure`, a structure set
with provenance as a `SourcedStructureSet`, and a structure set with `GEXT`
as a `StructureSetDescription`. `GEXT` excludes provenance.

The writer emits chunks in this order and nothing else. The reader requires
every known chunk at its place in this order, and rejects a known chunk out
of place. An unknown ancillary chunk may stand at
any chunk boundary, from just after the header to just before the end, and
is skipped: the reader cannot know where a newer writer placed it, and
skipping it is safe wherever it stands. An unknown critical chunk is rejected with `NativeReadErrorKind::Chunk` of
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

Stereo elements, property values and columns, units, polymer entities, and
assemblies are entries. Atoms, bonds, stereo groups, chains, residues,
provenance atoms, and coordination records are columns. A component that
repeats at object level and can be large is a chunk of its own: each
geometry and each provenance.

### Topology

Topology indices are dense, so every column is in index order and each index
is its position.

```text
TOPO        := atoms bonds stereo hierarchy topology_properties
atoms       := atom_count:count
               element:u8[atom_count] isotope:u16[atom_count] charge:i8[atom_count]
               radical_electrons:u8[atom_count] radical_spin:u8[atom_count]
               hydrogens:u8[atom_count] hydrogen_count:u8[atom_count]
               atom_map:u32[atom_count]
bonds       := bond_count:count a:u32[bond_count] b:u32[bond_count] order:u8[bond_count]
stereo      := element_count:count stereo_element[element_count]
               group_count:count kind:u8[group_count] members:lists(group_count)
hierarchy   := chains residues atom_columns
chains      := c:count
               label:strings(c)                   required
               author:strings(c)
residues    := r:count
               chain:u32[r]
               name:strings(r)                    required
               label_comp:strings(r)
               author_comp:strings(r)
               has_label_seq:bits(r) label_seq:i32[present]
               author_seq:strings(r)
               insertion_code:strings(r)
atom_columns := in_residue:bits(atom_count) residue:u32[present]
               label_name:strings(atom_count)
               author_name:strings(atom_count)
```

- `element` is the atomic number (1–118). `isotope` and `atom_map` use `0`
  for none. `radical_electrons` `0` means no radical, and `radical_spin` `0`
  means no explicit spin multiplicity. `hydrogens` is `0` (inferred, count
  `0`) or `1` (fixed `hydrogen_count`).
- Bond `order`: `0` zero, `1` single, `2` double, `3` triple, `4` quadruple,
  `5` dative.
- Residues are listed in index order, which is chain order: the residues of
  chain 0 in their order within it, then those of chain 1, and so on. Every
  residue holds an atom and every chain a residue.
- `label_seq` holds one `i32` for each set bit of `has_label_seq`, and
  `residue` one residue index for each set bit of `in_residue`, in order.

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
unit       := length:u32 symbol:str
```

Keys are valid `PropertyKey`s, strictly ascending in byte order within each
owner or table, skipped entries included. `type` is `0` bool (cells `bool`),
`1` int (`i64`), `2` real (`f64` in the `unit`), or `3` string (`str`). Each
value and column is an entry of `length` bytes, and a reader skips one of a
type it does not know. A stored column has at least one present cell. A
unit is the symbol of a `PropertyUnit`, such as `nm`, `kJ/mol` or `1` for a
pure number; the reader rejects a symbol it does not know. A unit is an entry
too, so a new field of it is a trailing addition.

```text
topology_properties  := owner table(atoms) table(bonds) table(chains) table(residues)
geometry_properties  := owner table(atoms) table(bonds)
```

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
                provenance:bool [periods]
order        := 0                                  (none)
              | 1 times:opt [f64; geometry_count] steps:opt [u64; geometry_count]
                                                   (time)
              | 2 [u64; geometry_count]            (steps)
              | 3 unit [f64; geometry_count]       (a coordinate in that unit)
periods      := count (key:str unit min:f64 max:f64)[count]
GEXT         := (empty)
```

Values are in Kekule's fixed units: positions and cell vectors in nm,
B factors in nm², velocities in nm/ps, forces in kJ/(mol·nm), and time in
ps. Cell vectors are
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

`periods` is a trailing field: the period of each periodic column, such as a
dihedral's from −180° to 180°, in strictly ascending key order, with its
bounds in its unit. The writer leaves it out when no column has a period.
Without it no column is periodic. An older reader that drops it keeps every
value of the columns and reads them as not periodic.

With `GEXT`, the record is a `StructureSetDescription`: its
`geometry_count` bounds its order and columns as stored geometries would.
`StructureSetDescription::of` describes a set in memory or read from a
trajectory file, so a host stores a file's order and columns beside the
file.

### Provenance

Provenance is stored as it is: its indices name atoms, chains, and residues
of its structure, and the reader does not resolve them.

```text
PROV        := block_name:str selected_model:opt str
               entity_definitions:usize coordinate_models:usize
               ignored_coordinate_models:list(str)
               space_group:opt str
               atoms
               coordination
               polymer_entities:list(entry(entity))
               assemblies:list(entry(assembly))
               [crystal:opt entry(crystal)
                symmetry_links:list(entry(symmetry_link))]
entry(T)    := length:u32 T
atoms       := n:count has_provenance:bits(n) rows(m)     m set bits
kinds(m)    := code:packed(m) other:dict(code 4 rows)       required
rows(m)     := source_line:packed(m) source_order:packed(m)
               atom_site_id:strings(m)
               type_symbol:dict(m)               required
               atom_name:dict(m)                 required
               label_component_id:dict(m)
               component_id:dict(m)              required
               auth_component_id:dict(m)
               label_asym_id:dict(m)
               asym_id:dict(m)                   required
               auth_asym_id:dict(m)
               entity_id:dict(m)
               residue_key:dict(m)               required
               author_sequence_id:dict(m) insertion_code:dict(m)
               selected_alternate_location:dict(m)
               entity_kind:kinds(m)
               has_label_sequence:bits(m) label_sequence:i32[present]
               has_occurrence:bits(m) occurrence:packed(present)
coordination := n:count a:u32[n] b:u32[n]
               connection_id:strings(n) connection_type:strings(n)   required
               has_line:bits(n) source_line:packed(present)
```

`atoms` holds at most one entry per atom of the structure, in atom order:
whether the source has the atom, and for the `m` atoms it has, their rows in
atom order. A record of more entries than the structure has atoms is
rejected as `Inconsistent`.
`space_group` is the source's space group when its symmetry made the reader
omit the cell. `crystal` and `symmetry_links` are trailing fields: they
stand only when the provenance has a crystal or a link to a symmetry mate,
and a record that ends before them has neither. Coordination atoms are atom
indices. Entity kinds: `0` polymer, `1` branched, `2` non-polymer, `3`
water, `4` another value, stored in `other`.

```text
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
crystal      := vectors:f64[9] origin:f64[3] operations:list(str)
symmetry_link := partner partner connection_id:opt str connection_type:str
                 source_line:opt usize
partner      := atom:u32 operation:usize cells:i32[3]
```

A crystal's vectors and origin are in nm, each
`x y z`, and its operations are in the order that numbers its copies, each
as its text, such as `-x+1/2,y,-z`. The reader requires them to be a group
whose operations keep the cell's lengths and angles. A partner's atom is an
atom index, its operation the index of a crystal operation from zero, and
its cells the whole cells along the three vectors.

An operation's rotation is its three columns, each `x y z`; its translation
is in nm. Polymer types: `0` polypeptide(L), `1`
polypeptide(D), `2` polydeoxyribonucleotide, `3` polyribonucleotide, `4`
DNA/RNA hybrid, `5` peptide nucleic acid, `6` cyclic-pseudo-peptide, `7`
polysaccharide(D), `8` polysaccharide(L), `9` another value. Sequence
sources: `0` stated, `1` derived. Code origins: `0` component, `1` parent,
`2` sequence, `3` unknown.

## Inspecting

`native::inspect` reads a file's container without decoding its object. It
reports the header's version and kind code, one summary per chunk tag in the
order the tags first appear, and how the input ends. A summary gives the
tag's chunk count, payload bytes, and first offset, and whether the tag is
critical and known. The input ends intact, with a checksum that does not
match, or with damaged framing at an offset; the chunks before the damage are
listed. The kind is the header's, so a structure or structure set
with provenance inspects as one without; only decoding tells them apart.
Inspection describes inputs that `read` refuses: a newer version, an
unknown kind, an unknown critical chunk, or a checksum that does not match.
It refuses only input that is not in the format: other or pre-release magic
bytes, or a header cut short. The `native_inspect` example prints it:

```sh
cargo run -p kekule --example native_inspect -- structure.kekule
```

## Restoring

The reader builds every topology as other readers do: through a fresh
`TopologyEditor`, published with its checks
([`io/native/restore.rs`](../crates/kekule/src/io/native/restore.rs)). The
decoder checks each field as it reads it: codes are known, values are in
range and finite where the type requires it, counts agree, and limits hold.
Restoring then adds, in stored order, the atoms, the bonds, the stereo
elements, the stereo groups, the chains, and the residues; places each atom
in its residue and gives it its names; installs the property tables; and
publishes. Stored hydrogen counts stand as stored: atoms an editor adds keep
their declared counts. Decoding mints a new layout. Any failure is a
`diagnostics::FormatError` with `Format::Native`, never a panic.

The editor rejects what it rejects for any caller, as an invalid reference
(`InvalidReference`) or invalid chemistry (`Chemistry`):

- a bond that names a missing atom, joins an atom to itself, or joins two
  atoms another bond joins;
- a stereo element the editor refuses: a missing focus or carrier,
  duplicated, non-adjacent, or incomplete carriers, a focus bond of the
  wrong order, or a focus another element has;
- a stereo group that is empty, lists a member twice or a missing element,
  or takes an element of another group;
- a residue of a missing chain, or an atom placed in a missing residue;
- what publication refuses, such as an unnormalized oxohalogen.

Publication must then keep every stored index. A topology is rejected as
`Inconsistent` when:

- a stored residue holds no atoms, or a stored chain no residues, so
  publication would remove it;
- the residues are not stored in chain order, so publication would number
  them otherwise;
- publication would keep fewer stereo elements than are stored.

A test rejects one case of each check.

Decoder checks:

| Owner | Checks |
| --- | --- |
| Topology | Atomic numbers 1–118. A radical's spin is `0` or a multiplicity `m` with `1 <= m <= electrons + 1` and `m` of the other parity than the electron count; no spin without electrons. An inferred hydrogen declaration has count `0`. Known bond orders, stereo kinds, carriers, orientations, and group kinds. Chain labels and residue names present. |
| Properties | Valid, strictly ascending keys. One row per entity of the table's scope. At least one present cell per column. Units named by a known symbol. |
| Geometry | Positions, velocities, and forces finite, one per atom. A cell has finite vectors, at least one periodic axis, and a volume above `f64::EPSILON` nm³; periodic-axis bits above bit 2 are zero. Occupancies and B factors finite. |
| Structure set | One place in the order per geometry; finite times and coordinates. A set's geometry has no owner values. Column periods finite, start below end, keys valid and strictly ascending; a periodic column the set holds is a real column of the period's dimension. Provenance, when the set states it, numbers one per geometry; a description states none. |
| Provenance | Known structural codes. Dictionary indices name table values, and a table has no more values than rows. Required strings present. Packed widths 1, 2, 4, or 8. An assembly operation is a rigid motion: every entry of RᵀR and its determinant within 10⁻³ of the identity's. |

## Limits

`NativeReadOptions` bounds the input bytes; the atoms and bonds of one
topology; the geometries of one structure set, hierarchy chains and
residues, property columns and owner values, and the entries of provenance
lists; and the byte length of one string. A provenance has at most one atom
record per atom of its structure. Block lengths and skipped chunks count against the
input bytes. The getters of `NativeReadOptions::default()` report the
defaults. Exceeding a limit is a `FormatError` of kind
`DiagnosticKind::Limit` carrying `LimitExceeded`.

A dense property column allocates its rows when its presence bits are read:
up to 24 bytes per row, and each row costs at least one input bit. A
column's memory is therefore at most about 192 bytes per input byte, and
its rows are capped by the atom, bond, geometry, and item limits of its
table's scope. A provenance's atom records likewise allocate one entry per
atom of its structure, a few hundred bytes each, when their presence bits
are read; they are capped by the structure's atoms.

A topology holds at most 2³² − 1 atoms, bonds, stereo elements and groups,
chains, and residues, as every count is a `u32`; a file beyond the editor's
capacity fails with a `Limit` error, whatever the caller's limits.

The writer does not apply read limits. They bound a reader's resources, a
caller may raise them, and a file beyond the defaults is valid. A read that
exceeds one names the limit, so the caller can raise it.

## Identifiers

An identifier is a position in the stored owner. `AtomIndex`, `BondIndex`,
`ResidueIndex`, `ChainIndex`, `StereoElementId`, and `StereoGroupId` encode as
their `raw()` `u32`, restored with `new(raw)`.

Decoding and encoding never change an index: a decoded topology has the
indices of the topology that was written, with a new layout. An edit changes
them, and its `EditMap` maps old atoms, bonds, residues, and chains to new
ones. Interpreting a source file again may give other indices. An index is
meaningful only against the topology it was taken from, topologies sharing
its layout, or its native round trip.
