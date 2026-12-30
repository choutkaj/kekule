# Component dictionary files

Kekule bundles templates of the components that nearly every structure has.
A component dictionary file adds every other component of the wwPDB
[Chemical Component Dictionary](https://www.wwpdb.org/data/ccd) (CCD), about
52,000 ligands, sugars, lipids, and modified residues, with the amino acid
variants of the wwPDB
[Protonation Variants Companion Dictionary](https://www.wwpdb.org/data/ccd).
It is one file of about 52 MB that a program ships or downloads beside itself.
Kekule reads single entries from it when they are needed: opening it takes
milliseconds, and an entry some tens of microseconds.

```rust
use std::sync::Arc;
use kekule::components::ComponentDictionary;
use kekule::formats::{ConnectivityOptions, StructureInterpretOptions};
use kekule::pdb;

let dictionary = Arc::new(ComponentDictionary::open("components.kekccd")?);
let imatinib = dictionary.get("STI")?.expect("a CCD component");
assert_eq!(imatinib.component().atoms().len(), 68);

let options = StructureInterpretOptions {
    connectivity: ConnectivityOptions {
        dictionary: Some(Arc::clone(&dictionary)),
        ..ConnectivityOptions::default()
    },
    ..StructureInterpretOptions::default()
};
let text = std::fs::read_to_string("1iep.pdb")?;
let structure = pdb::parse_str(&text, Default::default())?.interpret(options)?;
```

## What an entry holds

`ComponentDictionary::get` gives a `ComponentDictionaryEntry`:

- `component()`, the template: atoms with their names, alternate names,
  elements, isotopes, formal charges, aromatic and leaving flags, R and S
  configurations, and ideal and model coordinates; bonds with their orders,
  aromatic flags, and E and Z configurations; the component's name, type,
  one-letter code, and parents. It equals what `Component::from_mmcif_block`
  reads from the dictionary's own entry.
- `details()`: release status, the components that replace an obsolete one,
  the date of the last change, synonyms, a SMILES string, and the InChIKey.
- `variants()`: the companion dictionary's variants, for the standard amino
  acids. See [Protonation](protonation.md#the-companion-dictionarys-variants).

`ComponentDictionary::library` copies chosen templates into a
`ComponentLibrary`, for code that takes one.

## Precedence

A residue takes its template from the first of these that has one for its
name:

1. the caller's `ComponentLibrary`, whether or not the residue's atoms fit it;
2. the bundled library, by the dictionary's or by CHARMM's atom names, if the
   atoms fit;
3. the AMBER, then the CHARMM library, if the atoms fit;
4. the caller's component dictionary, if the atoms and hydrogens fit;
5. the bundled library, whose misfit is then an error or reported.

So a dictionary changes only residues that would have no template. The atoms
fit when each has a distinct atom of its name and element in the template;
hydrogens the template does not name are allowed. A residue that a program
named `LIG` for want of a better name therefore does not take the
chemistry of the dictionary's `LIG`: it reads as it does without a
dictionary, and the report has a `DictionaryAtomsUnmatched` issue. A molecule
whose atom names all happen to be those of the dictionary's component of the
same name does take it; pass a library with the right template to prevent it.

The hydrogens fit when no atom has more of them than the template leaves it
room for, apart from protons that make a cation. A ligand modelled as another
tautomer than the dictionary's therefore also reads as it does without a
dictionary (`DictionaryHydrogensUnmatched`). Hydrogens the model lacks do not
matter.

Where only a name is known, as for the linkage of a sequence's monomers, the
order is the caller's library, the bundled one, and the dictionary.

`ConnectivityOptions`, `MmcifWriteOptions`, and `PdbWriteOptions` each have
a `dictionary`. The mmCIF writer leaves out the bonds that a template
implies, so give it a dictionary only when the file's readers have one.
Programs other than Kekule often lack one; without the option, the writer
states every such bond. The PDB writer lists every bond of `HETATM` residues
that `CONECT` records can state in either case, and with a dictionary relies
on it for the others, such as dative bonds.

Builder placement takes a library, `Placement::with_components`: the hydrogens it adds
then take the names their residue's template has for them, and heavy atoms none
that the template has for another atom. Load
the components of the structure with `ComponentDictionary::library`. Without a
template, a ligand's hydrogens are numbered, `H1`, `H2`.

`SequenceOptions` takes a library only: the codes of every polymer component
are bundled, so a dictionary adds none.
`DictionaryCharges`, the bundled charges of the whole dictionary, apply to
residues without a template, so not to those that take one from a dictionary
file.

## Building the file

The `component_dictionary` example converts the wwPDB's files, checks that
every entry reads back exactly, and records checksums:

```sh
cargo run --release -p kekule --example component_dictionary -- \
    --components components.cif.gz --variants aa-variants-v1.cif.gz \
    --output components.kekccd --lock dictionary.lock.json --report report.tsv
```

[`tools/components`](../tools/components/README.md#component-dictionary-file)
says where the sources come from and which components are not converted. Equal
sources give equal bytes. `ComponentDictionaryWriter` writes a file of any
other templates.

## Shipping it

The file is data under CC0 1.0, as the wwPDB archive is, and belongs beside
the program, not in it: neither the crate nor its repository contains it. An
application can

- add it to its installer, and open it by its path;
- download it on first use from the application's own server, check its
  SHA-256 against the lock file's, and rename it into place, so that an
  interrupted download is never opened;
- work without it: pass `None` where opening fails, and residues read with
  the bundled templates.

The wwPDB changes the dictionary weekly. `ComponentDictionary::release` gives
the date of the latest change a file holds. Entries are read from the open
file while the `ComponentDictionary` lives, so replace a file under a new
name, or drop the dictionary first. Reading an entry can fail when the file is
damaged or its drive is gone; interpretation then fails with an error that
says so rather than reading the residue without its template.

## Format, version 1

Numbers are little endian. A *varint* is an unsigned LEB128 number in its
shortest form. A *text* is a varint byte count and UTF-8 bytes; an absent text
is empty. *Texts* are a varint count and that many texts. A *name* is the
varint position of a text in the directory's name table. A *zigzag* number
maps 0, −1, 1, −2 to 0, 1, 2, 3. *Packed* values of *w* bits follow one
another from the least significant bit of each byte, and the last byte is
filled with zeros. A *class column* of *n* values is a varint count of
distinct values, those values in order of first use, and *n* packed positions
among them, of as many bits as the largest position needs.

| Part | Content |
| --- | --- |
| Header | `8B 4B 43 44 0D 0A 1A 0A` (`KCD` between bytes that text transfers damage), version as `u32` |
| Records | One per component, end to end |
| Directory | Release (text); name table (texts); varint number of components; for each, in ascending order: its identifier in capitals (text), the varint length of its record, the CRC-32 of the record (`u32`) |
| Trailer | Offset and length of the directory (`u64` each), CRC-32 of the header and directory (`u32`), `KCDE` |

A record starts where the one before it ends. It holds the identifier (text),
the component, the details, and a varint number of variants, each a text and
a component. A component is:

| Field | Encoding |
| --- | --- |
| Flags | A byte: 1 one-letter code, 2 source of the model coordinates, 4 force field, 8 parents, 16 alternate atom names |
| Name, type | Text, name |
| Optional fields | Those flagged 1, 2, and 4 as texts, 8 as texts |
| Atoms | Varint count; a name each |
| Alternate atom names | If flagged: one packed bit per atom, then a name for each set one |
| Atom classes | Class column: element (byte), isotope (varint, 0 if none, else plus 1), formal charge (varint, 0 if unknown, else its zigzag plus 1), and a byte of aromatic (1), leaving (2), and configuration (times 4: none, R, S, E, Z) |
| Ideal, then model coordinates | See below |
| Bonds | Varint count; class column: order (byte: single, double, triple, quadruple, aromatic, delocalized, pi, polymeric from 1), and a byte of aromatic (1), metal coordination (2), and configuration (times 4); then two packed atom positions per bond |

A coordinate set starts with a byte: 0 for none, 1 for decimal numbers, 2 for
`f64` bits, plus 128 if some atoms have no position, in which case one packed
bit per atom says which have one. Decimal sets have a byte of decimal places
*d*, up to 6, then for each axis the lowest value (zigzag varint), a byte of
bits per value, and the packed differences from the lowest, all in units of
10⁻ᵈ Å. The writer takes the fewest places that give every coordinate back
exactly, and the bits only where none does.

The details are the release status and date of the last change (names), the
replacing components and synonyms (texts), the SMILES string, and the
InChIKey (text).

A record has at most 1 MiB and a directory 256 MiB. Readers check every count
against the bytes left before they reserve memory, every reference, and that
a component's atoms have distinct names; the `component_dictionary` fuzz
target covers them. A reader rejects files of a newer version.
