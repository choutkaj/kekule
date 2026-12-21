# Sources and attribution

The Rust code is licensed under MIT OR Apache-2.0. Bundled materials keep their
own licenses; the license of the code does not relicense them.

## Parameter sets

Each set in `data/parameters/<charges>/<solvent>.json` has a `.license` file
beside it (REUSE convention) that names its license, where it was copied
from, and the data it was fitted to with their authors and licenses. Keep it
when redistributing a set; `AlpbParameters::license` returns its text to
programs. The sets contain fitted numbers only, none of the data. They are
fitted with the PyTorch implementation of the same model in the `alpb-ff`
repository, which also holds the fitting data's splits and reports, and were
installed with `tools/install_parameters.py`, which writes the `.license`
files from the provenance of each set.

- The 48 sets of the solvents other than water are licensed under the
  [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/)
  (CC BY 4.0), the license of their data: solvation free energies of
  SolProp v1.2 (F. H. Vermeire, Y. Chung, W. H. Green, J. Am. Chem. Soc. 144,
  10785 (2022); F. H. Vermeire, W. H. Green, Chem. Eng. J. 418, 129307
  (2021); doi:10.5281/zenodo.5970538) and, for DMSO, acetonitrile, methanol,
  DMF and ethanol, ion solvation free energies of DISSOLVE v1 (Nevolianis et
  al., Fluid Phase Equilib. (2023), doi:10.22000/883) and DISSOLVE2-ANIONS
  data v2a (Nevolianis, Zheng et al., J. Am. Chem. Soc. 147, 30626 (2025),
  doi:10.5281/zenodo.15604045). They are provisional fits.
- The sets of benzaldehyde, furan, phenol and water-saturated octanol, for
  which SolProp has no data, are fitted to GFN2-xTB/ALPB solvation free
  energies that alpb-ff computed with tblite 0.7.0 (LGPL-3.0), linked as a
  library at run time, for the solutes of 1-octanol in SolProp. Only the
  program's outputs were used, as fitting targets; no code or parameter table
  of xtb or tblite was copied. Their `.license` files say so.
- The two water sets are, for now, placeholders: alpb-ff's starting set
  `params/alpb-ff-initial.json` of literature values (D3 van der Waals radii
  of mctc-lib, Apache-2.0; HCT/OBC screening factors and the GBSA surface
  tension of OpenMM), licensed MIT OR Apache-2.0 like the code. The fitted
  water sets will be CC BY-SA 4.0, because they are fitted to the mean
  solvent forces of P. Katzberger and S. Riniker (doi:10.3929/ethz-b-000667722,
  CC BY-SA 4.0), besides FreeSolv and aqueous ion data under CC BY 4.0.

## Model

The model is implemented from its publications:

- ALPB: G. Sigalov, A. Fenley, A. Onufriev, J. Chem. Phys. 124, 124902 (2006).
- The combination of terms, the smooth surface, the hydrogen-bond term, the
  parameters per element and the 25 solvents: S. Ehlert, M. Stahn, S.
  Spicher, S. Grimme, J. Chem. Theory Comput. 17, 4250 (2021).
- P16 kernel: A. W. Lange, J. M. Herbert, J. Chem. Theory Comput. 8, 1999
  (2012).
- Born radii: A. Onufriev, D. Bashford, D. A. Case, Proteins 55, 383 (2004);
  pair integral: G. D. Hawkins, C. J. Cramer, D. G. Truhlar, J. Phys. Chem. 100,
  19824 (1996).

No code or parameter table comes from xtb or tblite, which are LGPL-3.0. The
solvents' names, xtb's names for them and their permittivities (from the
Minnesota Solvent Descriptor Database, which takes them from the CRC Handbook
of Chemistry and Physics; furan and phenol from The Engineering ToolBox) are
those of alpb-ff's `spec/solvents.json`.

## Quadrature grids

`data/lebedev` holds grids of V. I. Lebedev and D. N. Laikov, Dokl. Math. 59,
477 (1999), generated with SciPy; see `data/lebedev/PROVENANCE.md`.

## Test data

The tests and their data are not part of the published crate.

`tests/fixtures/alpb-ff` holds the ten parity fixtures of alpb-ff
(`fixtures/*.json` at its commit 2f62d1d, fixture format 3 of its spec
version 3), copied unchanged. alpb-ff's Rust implementation wrote them and its
PyTorch implementation reproduces them; `tests/fixtures/alpb-ff/PROVENANCE.md`
gives their sources: FreeSolv v0.52 (CC BY 4.0) and FlexiSol (MIT), with
NAGL Ash charges and parameters derived from alpb-ff's starting set.

`tests/fixtures/molecules.json` holds 33 molecules with one conformer and
NAGL Ash partial charges, from the `alpb-ff` repository. Nothing in it is an
experimental value. The molecules and coordinates, converted to nm, come
from:

| Molecules | Source | License |
| --- | --- | --- |
| `mobley_*` | FreeSolv v0.52, D. L. Mobley, J. P. Guthrie, J. Comput. Aided Mol. Des. 28, 711 (2014) | CC BY 4.0 |
| `flexisol:*` | [FlexiSol](https://github.com/grimme-lab/flexisol), commit 7b44798 | MIT |
| `ionsolv:*` | IonSolv-Aq v1.0, J. W. Zheng, W. H. Green, J. Phys. Chem. A 127, 10268 (2023), doi:10.5281/zenodo.10081239 | CC BY 4.0 |
| `dissolve:*` | DISSOLVE v1, Nevolianis et al., Fluid Phase Equilib. (2023), doi:10.22000/883 | CC BY 4.0 |
| `d2a:*` | DISSOLVE2-ANIONS v2a, Nevolianis, Zheng et al., J. Am. Chem. Soc. 147, 30626 (2025), doi:10.5281/zenodo.15604045 | CC BY 4.0 |
