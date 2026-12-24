# Sources and attribution

The Rust code is licensed under MIT OR Apache-2.0. Bundled materials keep their
own licenses; the license of the code does not relicense them.

## Parameter set: CC BY-SA 4.0

`data/parameters/ash.json` is licensed under the
[Creative Commons Attribution-ShareAlike 4.0 International License](https://creativecommons.org/licenses/by-sa/4.0/),
because it is fitted to data under that license. The `.license` file beside it
names the data and their authors. Keep it when redistributing the set;
`AlpbParameters::license` returns its text to programs. The set contains fitted
numbers only, none of the data.

It is fitted with the PyTorch implementation of the same model in the `alpb-ff`
repository, which also holds the protocol, the data splits and the report.

## Model

The model is implemented from its publications:

- ALPB: G. Sigalov, A. Fenley, A. Onufriev, J. Chem. Phys. 124, 124902 (2006).
- The combination of terms for water, the smooth surface and the
  charge-surface term: S. Ehlert, M. Stahn, S. Spicher, S. Grimme, J. Chem. Theory Comput. 17,
  4250 (2021).
- P16 kernel: A. W. Lange, J. M. Herbert, J. Chem. Theory Comput. 8, 1999
  (2012).
- Born radii: A. Onufriev, D. Bashford, D. A. Case, Proteins 55, 383 (2004);
  pair integral: G. D. Hawkins, C. J. Cramer, D. G. Truhlar, J. Phys. Chem. 100,
  19824 (1996).

No code or parameter table comes from xtb or tblite, which are LGPL-3.0.

## Quadrature grid

`data/lebedev/194.txt` is a rule of V. I. Lebedev and D. N. Laikov, Dokl. Math.
59, 477 (1999), generated with SciPy; see `data/lebedev/PROVENANCE.md`.

## Test data

`tests/fixtures/golden.json`, which is not part of the published crate, holds 44
molecules with one geometry and Ash charges, and the atom types, energies and
gradients that the PyTorch implementation gives for them. Nothing in it is an
experimental value. The molecules and geometries, converted to nm, come from:

| Molecules | Source | License |
| --- | --- | --- |
| `mobley_*` | FreeSolv v0.52, D. L. Mobley, J. P. Guthrie, J. Comput. Aided Mol. Des. 28, 711 (2014) | CC BY 4.0 |
| `flexisol:*` | [FlexiSol](https://github.com/grimme-lab/flexisol), commit 7b44798 | MIT |
| `ionsolv:*` | IonSolv-Aq v1.0, J. W. Zheng, W. H. Green, J. Phys. Chem. A 127, 10268 (2023), doi:10.5281/zenodo.10081239 | CC BY 4.0 |
| `dissolve:*` | DISSOLVE v1, Nevolianis et al., Fluid Phase Equilib. (2023), doi:10.22000/883 | CC BY 4.0 |
| `d2a:*` | DISSOLVE2-ANIONS v2a, Nevolianis, Zheng et al., J. Am. Chem. Soc. 147, 30626 (2025), doi:10.5281/zenodo.15604045 | CC BY 4.0 |
