# Space-group table provenance

`settings.tsv` holds the 230 space groups in 532 settings: for each its
number in International Tables for Crystallography, Volume A, its
Hermann-Mauguin name, its Hall symbol, its other names, and its operators in
order. It is compiled into the library as the table behind
`kekule::crystal::SpaceGroup::from_name`.

## Sources and licences

- The tabulated settings, their symbols and their operators were generated
  with `cctbx.sgtbx` (cctbx-base 2026.11), used as a program. cctbx is
  distributed under a BSD-3-Clause-LBNL licence. No cctbx source or data
  file is copied; the table states facts of the International Tables.
- The names the PDB archive writes, the five settings only it uses, and the
  order of each setting's operators come from `REMARK 290` of the PDB-format
  files of wwPDB entries. wwPDB archive data are available under the
  [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/)
  public domain dedication (see the
  [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies)).

## Lock

`tools/space-groups` in the Kekule repository holds the generator, the
archive entries each operator list was read from (`archive.lock.json`), and
the cctbx release with the SHA-256 of the table (`settings.lock.json`).
