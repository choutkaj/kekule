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

@ACCURACY@

[MODEL.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/MODEL.md)
specifies the equations, the atom types and the file format. The `alpb-ff`
repository holds the fit, the validation protocol and the full report.

The crate is pure Rust. The code is MIT OR Apache-2.0. The parameter set in
`data/parameters` is CC BY-SA 4.0, because it is fitted to data under that license;
see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/THIRD_PARTY.md).
