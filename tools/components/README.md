# Bundled component templates

`crates/kekule-io/data/components` holds unmodified entries of the wwPDB
[Chemical Component Dictionary](https://www.wwpdb.org/data/ccd) (CCD), one
file per component as served by RCSB at
`https://files.rcsb.org/ligands/view/<ID>.cif`. Kekule embeds them as the
templates of `kekule::components::ComponentLibrary::bundled`. wwPDB archive data,
including the CCD, are available under CC0 1.0.

| File | Purpose |
| --- | --- |
| `fetch.py` | Selection; downloads the entries and writes the lock |
| `sources.lock.json` | URL, byte count, SHA-256 and dictionary modification date of each entry |
| `test_provenance.py` | Offline check that the shipped files, the locks and the Rust bundle list agree |
| `codes.py` | Generates the one-letter code table from the complete dictionary |
| `codes.lock.json` | URL, SHA-256 and latest modification date of the dictionary the table comes from, and the table's SHA-256 |
| `charges.py` | Generates the formal-charge table from the complete dictionary |
| `charges.lock.json` | URL, SHA-256 and latest modification date of the dictionary the charge table comes from, and the table's SHA-256 |
| `test_charges.py` | Offline checks of the charge table generator |
| `dictionary.lock.json` | URLs, byte counts, SHA-256 and release of the dictionaries a component dictionary file was built from, the file's byte count and SHA-256, and the components it lacks |

## Selection

The selection was fixed before use, by role rather than by observed frequency:

- Amino acids: the 20 standard residues, selenocysteine (`SEC`),
  pyrrolysine (`PYL`) and selenomethionine (`MSE`).
- Chain caps: the acetyl group `ACE` and methylamine `NME`.
- Nucleotides: `A`, `C`, `G`, `U`, `DA`, `DC`, `DG`, `DT`.
- Water: `HOH` and heavy water `DOD`.
- Ions: `ZN`, `MG`, `CA`, `NA`, `K`, `CL`, `MN`, `FE`, `FE2`, `CU`, `CU1`,
  `NI`, `CO`, `CD`, `HG`, `IOD`, `BR`, `LI`, `RB`, `CS`, `SR`, `BA`, `AL`,
  `F`.
- Cofactors: `HEM`, `HEC`, `FAD`, `FMN`, `NAD`, `NAI`, `NAP`, `NDP`, `ATP`,
  `ADP`, `AMP`, `GTP`, `GDP`, `SAM`, `SAH`, `COA`, `ACO`, `PLP`, `TPP`, `BTN`,
  `SF4`, `FES`, `F3S`, `CLA`.
- Crystallization additives: `SO4`, `PO4`, `GOL`, `EDO`, `ACT`, `PEG`, `DMS`,
  `MPD`.

The dictionary defines histidine only as the imidazolium cation, and aspartic
and glutamic acids protonated on `OD2` and `OE2`. Kekule derives the two
neutral histidine tautomers and the acids protonated on `OD1` and `OE1` in code
(`crates/kekule-io/src/components/bundled.rs`); they are not dictionary
entries.

## One-letter codes

`crates/kekule-io/data/components/codes.tsv` lists every dictionary component
whose type links it into a polypeptide or a polynucleotide (about 2,700),
with its one-letter code (`_chem_comp.one_letter_code`) and parents
(`_chem_comp.mon_nstd_parent_comp_id`), so that modified residues the bundle
does not hold still have codes. `codes.py` generates it from the complete
dictionary, `components.cif.gz`, and records the source in
`codes.lock.json`.

## Formal charges

`crates/kekule-io/data/components/charges.tsv` lists every dictionary
component with an atom whose `_chem_comp_atom.charge` is nonzero or unknown
(`?`), with each atom's name and charge. Uncharged hydrogens are left out,
and an atom's element is written only when it is not the first letter of
its name. Readers charge residues of components without a template from it
(`kekule::components::DictionaryCharges`, [protonation](../../docs/protonation.md)).
The table's header and `charges.lock.json` record the release, the latest
modification date of the dictionary's entries. The current table comes from
the dictionary of entries modified up to 2026-11-13: 3,136 components with
charged atoms and 836 with unknown charges, 728 of those also with charged
atoms, out of 52,190. `charges.py` reads the dictionary as data and does not
keep it.

## Component dictionary file

A [component dictionary file](../../docs/component-dictionary.md) holds the
complete dictionary for programs that ship or download it. Neither this
repository nor the crate holds the file. The `component_dictionary` example of
`kekule` builds it from two files of the wwPDB:

- <https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz>, 122 MB
- <https://files.wwpdb.org/pub/pdb/data/monomers/aa-variants-v1.cif.gz>, 86 KB

```sh
cargo run --release -p kekule --example component_dictionary -- \
    --components components.cif.gz --variants aa-variants-v1.cif.gz \
    --output components.kekccd --lock tools/components/dictionary.lock.json \
    --report report.tsv
```

It converts every entry, then reads the file back and compares each entry with
its source exactly. Equal sources give equal bytes; `dictionary.lock.json`
records the checksums. The wwPDB replaces its files weekly, so a later download
gives another file.

`--report` lists the components that are not converted, with a class for each.
Of the 52,450 of release 2026-12-18, 52,445 are converted. The others are
placeholders of the dictionary itself, not chemistry: `ASX`, `GLX`, `UNX`, and
the obsolete `DUM` have atoms of the element `X`, and `UNL` defines no atoms.

## Reproduce

Run from the repository root. Upstream entries change over time, so a fresh
download may differ from the lock; review such changes like any data update.

```sh
python tools/components/fetch.py
python tools/components/codes.py
python tools/components/charges.py
python -m unittest discover -s tools/components -p "test_*.py"
```

`codes.py` and `charges.py` each download the 121 MB dictionary unless
given one with `--source components.cif.gz`. `charges.py` keeps no copy;
`codes.py` saves its download in `tools/components`. Do not commit it.
