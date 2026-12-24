# Sources and attribution

The Rust code is licensed under MIT OR Apache-2.0. Bundled materials keep their
own licenses; the license of the code does not relicense them.

## Parameter sets: CC BY-SA 4.0

`data/parameters/ash.json` and `data/parameters/eeq-graph.json` are licensed under the
[Creative Commons Attribution-ShareAlike 4.0 International License](https://creativecommons.org/licenses/by-sa/4.0/),
because they are fitted to data under that license. The `.license` file beside each
names the data and their authors. Keep it when redistributing the set;
`AlpbParameters::license` returns its text to programs. The sets contain fitted
numbers only, none of the data.

They are fitted with the PyTorch implementation of the same model in the `alpb-ff`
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

The unfitted GBSA model, `GbsaPotential`, takes from publications:

- Born radii: OBC-II of the Onufriev, Bashford and Case paper above, with its mbondi2 radii.
- Kernel: W. C. Still, A. Tempczyk, R. C. Hawley, T. Hendrickson, J. Am. Chem. Soc. 112,
  6127 (1990).
- ACE surface term: M. Schaefer, C. Bartels, M. Karplus, J. Mol. Biol. 284, 835 (1998).
- Screening factors: Hawkins, Cramer and Truhlar, with the values that Amber and OpenMM use.
- Radii of other elements: Bondi and Alvarez, from `kekule`.

## Quadrature grid

`data/lebedev/194.txt` is a rule of V. I. Lebedev and D. N. Laikov, Dokl. Math.
59, 477 (1999), generated with SciPy; see `data/lebedev/PROVENANCE.md`.

## Test data

`tests/fixtures/golden.json`, which is not part of the published crate, holds 44
molecules with one geometry and Ash charges, and the atom types, energies and
gradients that the PyTorch implementation gives for them. `tests/fixtures/golden-eeq-graph.json`
holds the EEQ-graph charges of the same molecules with their energies and gradients. Nothing in
either is an
experimental value. `tests/fixtures/golden-gbsa.json` holds energies and gradients of OpenMM's OBC2
model for them, computed with `tools/gbsa-reference/generate.py`. The molecules and geometries, converted to nm, come from:

| Molecules | Source | License |
| --- | --- | --- |
| `mobley_*` | FreeSolv v0.52, D. L. Mobley, J. P. Guthrie, J. Comput. Aided Mol. Des. 28, 711 (2014) | CC BY 4.0 |
| `flexisol:*` | [FlexiSol](https://github.com/grimme-lab/flexisol), commit 7b44798 | MIT |
| `ionsolv:*` | IonSolv-Aq v1.0, J. W. Zheng, W. H. Green, J. Phys. Chem. A 127, 10268 (2023), doi:10.5281/zenodo.10081239 | CC BY 4.0 |
| `dissolve:*` | DISSOLVE v1, Nevolianis et al., Fluid Phase Equilib. (2023), doi:10.22000/883 | CC BY 4.0 |
| `d2a:*` | DISSOLVE2-ANIONS v2a, Nevolianis, Zheng et al., J. Am. Chem. Soc. 147, 30626 (2025), doi:10.5281/zenodo.15604045 | CC BY 4.0 |
