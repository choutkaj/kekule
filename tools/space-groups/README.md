# Space-group settings

`crates/kekule-core/data/space_groups/settings.tsv` holds the 230 space groups in
532 settings: 527 tabulated ones and five that only the PDB archive uses
(`C 1 21 1`, `I 1 21 1`, `P 21 21 2 A`, `C 4 21 2`, `F 4 2 2`). Each line
gives a setting's number in International Tables A, its Hermann-Mauguin
name, its Hall symbol, its other names, and its operators in order. Kekule
embeds the file as the table behind `kekule::crystal::SpaceGroup::from_name`,
and holds no symbol parser of its own.

| File | Purpose |
| --- | --- |
| `harvest.py` | Collects the space-group names of the PDB archive and, for each, the operators `REMARK 290` lists, in their order |
| `archive.lock.json` | Those names and operators, with the entries each list was read from |
| `generate.py` | Generates the table from `cctbx.sgtbx` and `archive.lock.json` |
| `settings.lock.json` | The cctbx release, the SHA-256 of `archive.lock.json` and of the table, and the number of settings |
| `test_provenance.py` | Offline check that the table and the locks agree |

## Sources

- **Tabulated settings**: `cctbx.sgtbx` (cctbx-base 2026.11,
  BSD-3-Clause-LBNL), used as a program: `space_group_symbol_iterator` lists
  the settings, and each one's Hall symbol gives its operators. No cctbx
  source or table is copied; the output is the facts of International
  Tables for Crystallography, Volume A.
- **Archive names, settings and operator order**: `REMARK 290` of the
  PDB-format files of wwPDB entries, available under CC0 1.0. RCSB's search
  service lists every distinct `symmetry.space_group_name_H_M`; for each,
  the headers of a few entries give the operators. A name whose entries
  list different operators is left out, and `generate.py` refuses a list
  that is not a group.

The order of a setting's operators matters: `_struct_conn.ptnr2_symmetry`
and the symmetry fields of PDB `LINK` and `SSBOND` records number them. A
setting the archive uses takes the archive's order, checked to be the same
group as the tabulated one. Any other setting takes cctbx's order.

Names are compared without spaces, parentheses or underscores, and without
regard to case. Beyond the tabulated names the table lists, per setting, the
archive's spellings and the short monoclinic and old cubic symbols.
`SpaceGroup::from_name` adds the conventions that depend on more than one
setting: an unqualified `R` name is the rhombohedral setting and an `H` name
the hexagonal one, and an unqualified name of a group with two origin
choices is the first.

## Regenerating

```sh
python tools/space-groups/harvest.py --cache <directory>
python tools/space-groups/generate.py
python -m unittest discover -s tools/space-groups -p "test_*.py"
```

`harvest.py` needs network access and only the standard library; it keeps
the headers it downloads in the cache directory. `generate.py` needs cctbx
(`micromamba create -p <env> -c conda-forge python=3.12 cctbx-base`). The
unit tests of `kekule::crystal` then check that every setting is a group of
its number's order that starts with the identity, and that every name reads
its own setting.
