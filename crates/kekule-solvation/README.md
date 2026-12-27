# kekule-solvation

Implicit water for [`kekule`](https://crates.io/crates/kekule): the ALPB solvation
model (generalized Born, shape correction and surface terms) with parameters
fitted for fixed partial charges. It gives the free energy of solvation of a solute
and its gradient as a
[`kekule-potentials`](https://crates.io/crates/kekule-potentials) `Potential`, to be
added to a vacuum force field for minimization or dynamics. For other elements and
charge models there is an approximate, unfitted [GBSA model](#other-elements-and-charges).

```rust
use kekule::charges::assign;
use kekule::structure::StructureView;
use kekule_solvation::{AlpbParameters, AlpbPotential};
use kekule_nagl::NaglModel;
use kekule_potentials::Potential;

fn solvation(structure: StructureView<'_>) -> Result<f64, Box<dyn std::error::Error>> {
    let charges = assign(&NaglModel::ash()?, structure.shared_topology())?;
    let water = AlpbPotential::new(&charges, &AlpbParameters::ash(), Default::default())?;
    Ok(water.energy(structure)?.total().into_value()) // kJ/mol
}
```

A parameter set belongs to one charge model. The crate checks that charges and parameters
match, and reads sets fitted for other models from JSON files. Two sets ship with it:

- `AlpbParameters::ash()`, for OpenFF's Ash NAGL model (`kekule-nagl`), whose charges the
  Rosemary force field also uses. Use it wherever Ash charges are available.
- `AlpbParameters::eeq_graph()`, for `kekule::charges::EeqGraph`, which needs no
  `kekule-nagl`. It is less accurate, see below.

There is none for Gasteiger charges: a set fitted for them in the same way gave torsional
forces no better than an unfitted model.

## Accuracy

The Ash set, next to OBC2/ACE (OBC-II radii, mbondi2, ACE surface term),
the usual implicit water of molecular dynamics, with the same charges:

| | Ash set | OBC2/ACE |
|---|---|---|
| Torsional forces, external test set (1,000 molecules), relative error | 0.72 | 0.84 |
| Torsional forces, blind set (973 molecules), relative error | 0.65 | 0.70 |
| Atomic forces, external test set, relative error | 0.32 | 0.56 |
| Hydration free energy, FreeSolv test (128), mean absolute error | 3.8 kJ/mol | 6.6 kJ/mol |
| Hydration free energy, SolProp outside FreeSolv (530) | 6.9 kJ/mol | 9.2 kJ/mol |
| Hydration free energy, FlexiSol (270) | 10.1 kJ/mol | 13.1 kJ/mol |
| Solvation free energy of ions, experimental (61) | 10.5 kJ/mol | 26.8 kJ/mol |

A torsional force is the torque of the mean solvent force about a rotatable bond; it
decides between conformers. A relative error of 1 is that of a model without forces.

The EEQ-graph set on the same test molecules, next to OBC2/ACE with EEQ-graph charges:

| | EEQ-graph set | OBC2/ACE |
|---|---|---|
| Torsional forces, external test set (1,000 molecules), relative error | 0.83 | 0.91 |
| Atomic forces, external test set, relative error | 0.52 | 0.78 |
| Hydration free energy, FreeSolv test (128), mean absolute error | 5.2 kJ/mol | 11.3 kJ/mol |
| Hydration free energy, SolProp outside FreeSolv (530) | 7.4 kJ/mol | 12.6 kJ/mol |
| Hydration free energy, FlexiSol (270) | 14.1 kJ/mol | 19.3 kJ/mol |
| Solvation free energy of ions, experimental (61) | 23.4 kJ/mol | 44.1 kJ/mol |

## Limits

Both sets are for neutral and singly charged organic molecules of H, C, N, O, F, P, S, Cl,
Br and I, also where the charge model covers more elements. Neither has been tested on
conformer populations or proteins. With the Ash set, free energies of large lipophilic
molecules are too positive, by 13 kJ/mol on average above 20 heavy atoms in one test set.

The EEQ-graph set has further limits:

- Molecules with four or more fluorine atoms come out far too soluble, with a mean absolute
  error of 33 kJ/mol. An estimate from the numbers of atoms has 23.
- It is not suited to ions. Their median error is 16 kJ/mol, and hydroxide is wrong by
  198 kJ/mol.
- For the drug-like molecules of FlexiSol it is not shown to be better than an estimate from
  the numbers of atoms.

## Other elements and charges

`GbsaPotential::new(&charges)` is plain OBC2 GBSA with the ACE surface term, as OpenMM
evaluates it. It takes charges of any model, and every element up to einsteinium except
promethium. It is approximate, because nothing in it is fitted to the charges: use the ALPB
model for molecules that its sets cover.

- It is the OBC2/ACE model of the tables above. With Gasteiger charges its mean absolute
  error is 18.0 kJ/mol on FreeSolv, where an estimate from the numbers of atoms has 9.2.
- Elements other than H, C, N, O, F, Si, P, S and Cl have tabulated van der Waals radii.
  `approximated_atoms` lists their atoms.
- Of the elements outside the ALPB sets, only silicon was compared with experiment, on seven
  compounds: the mean absolute error is 21 kJ/mol with EEQ-graph charges and 9 kJ/mol with
  Gasteiger charges.
- Do not trust the numbers for metal ions and metal complexes.

[MODEL.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-solvation/MODEL.md)
specifies the equations, the atom types and the file format of the ALPB model. The
[`alpb-ff`](https://github.com/choutkaj/alpb-ff) repository holds the fit, the
validation protocol and the full report.

The crate is pure Rust. The code is MIT OR Apache-2.0. The parameter sets in
`data/parameters` are CC BY-SA 4.0, because they are fitted to data under that license;
see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-solvation/THIRD_PARTY.md).
