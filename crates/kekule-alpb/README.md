# kekule-alpb

Implicit water for [`kekule`](https://crates.io/crates/kekule): the ALPB solvation
model (generalized Born, shape correction and surface terms) with parameters
fitted for fixed partial charges. It gives the free energy of solvation of a solute
and its gradient as a
[`kekule-potentials`](https://crates.io/crates/kekule-potentials) `Potential`, to be
added to a vacuum force field for minimization or dynamics.

```rust
use kekule::charges::assign;
use kekule::structure::StructureView;
use kekule_alpb::{AlpbParameters, AlpbPotential};
use kekule_nagl::NaglModel;
use kekule_potentials::Potential;

fn solvation(structure: StructureView<'_>) -> Result<f64, Box<dyn std::error::Error>> {
    let charges = assign(&NaglModel::ash()?, structure.shared_topology())?;
    let water = AlpbPotential::new(&charges, &AlpbParameters::ash(), Default::default())?;
    Ok(water.energy(structure)?.total().into_value()) // kJ/mol
}
```

The parameters belong to one charge model, OpenFF's Ash NAGL model (`kekule-nagl`),
whose charges the Rosemary force field also uses. The crate checks that charges and
parameters match, and reads sets fitted for other models from JSON files.

Accuracy of the shipped set, next to OBC2/ACE (OBC-II radii, mbondi2, ACE surface term),
the usual implicit water of molecular dynamics, with the same charges:

| | alpb-ff | OBC2/ACE |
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

Know its limits: it is for neutral and singly charged organic molecules of H, C, N, O, F,
P, S, Cl, Br and I. Free energies of large lipophilic molecules are too positive, by
13 kJ/mol on average above 20 heavy atoms in one test set. It has not been tested on
conformer populations or proteins.

[MODEL.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/MODEL.md)
specifies the equations, the atom types and the file format. The
[`alpb-ff`](https://github.com/choutkaj/alpb-ff) repository holds the fit, the
validation protocol and the full report.

The crate is pure Rust. The code is MIT OR Apache-2.0. The parameter set in
`data/parameters` is CC BY-SA 4.0, because it is fitted to data under that license;
see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/THIRD_PARTY.md).
