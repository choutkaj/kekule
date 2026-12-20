# kekule-alpb

Implicit water for [`kekule`](https://crates.io/crates/kekule): the ALPB
solvation model (generalized Born, shape correction, surface tension and
hydrogen bonds) with parameters fitted for fixed partial charges. It gives the
free energy of solvation of a solute and its gradient as a
[`kekule-potentials`](https://crates.io/crates/kekule-potentials) `Potential`,
to be added to a vacuum force field.

```rust
use kekule::charges::{assign, Gasteiger};
use kekule::structure::StructureView;
use kekule_alpb::{AlpbParameters, AlpbPotential};
use kekule_potentials::Potential;

fn solvation(structure: StructureView<'_>) -> Result<f64, Box<dyn std::error::Error>> {
    let charges = assign(&Gasteiger::default(), structure.shared_topology())?;
    let parameters = AlpbParameters::for_charges(&charges)?;
    let water = AlpbPotential::new(&charges, &parameters, Default::default())?;
    Ok(water.energy(structure)?.total().into_value()) // kJ/mol
}
```

Parameters belong to one charge model. The crate ships a set for the charges
of OpenFF's Ash NAGL model (`kekule-nagl`) and one for Kekule's Gasteiger
charges, checks that charges and parameters match, and reads sets fitted for
other models from JSON files.

[MODEL.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/MODEL.md)
specifies the equations, the atom types, the file format and the accuracy of
both sets.

The crate is pure Rust. The code is MIT OR Apache-2.0. The two parameter sets
in `data/parameters` are CC BY-SA 4.0, because they are fitted to data under
that license; see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/THIRD_PARTY.md).
