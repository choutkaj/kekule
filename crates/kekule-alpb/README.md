# kekule-alpb

Implicit solvents for [`kekule`](https://crates.io/crates/kekule): the ALPB
solvation model (generalized Born, shape correction, surface tension and
hydrogen bonds) with parameters per element, fitted for fixed partial charges,
in water and the 24 other solvents of xtb's ALPB model. It gives the free
energy of solvation of a solute and its gradient as a
[`kekule-potentials`](https://crates.io/crates/kekule-potentials) `Potential`,
to be added to a vacuum force field.

```rust
use kekule::charges::{assign, Gasteiger};
use kekule::structure::StructureView;
use kekule_alpb::{AlpbParameters, AlpbPotential};
use kekule_potentials::Potential;

fn solvation(structure: StructureView<'_>) -> Result<f64, Box<dyn std::error::Error>> {
    let charges = assign(&Gasteiger::default(), structure.shared_topology())?;
    // Any of the 25 solvents, also by its xtb name, such as "woctanol".
    let parameters = AlpbParameters::for_charges_in(&charges, "chloroform")?;
    let solvent = AlpbPotential::new(&charges, &parameters, Default::default())?;
    Ok(solvent.energy(structure)?.total().into_value()) // kJ/mol
}
```

Parameters belong to one solvent and one charge model. The crate ships a set
for every solvent and each of two charge models, OpenFF's Ash NAGL model
(`kekule-nagl`) and Kekule's Gasteiger charges, checks that charges and
parameters match, and reads sets fitted for other solvents or models from
JSON files.

The bundled sets are provisional: those of the 24 solvents other than water
are first fits, and the two water sets are unfitted placeholders until their
fits are installed.

[MODEL.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/MODEL.md)
specifies the equations, the solvents, the file format and the bundled sets.

The crate is pure Rust. The code is MIT OR Apache-2.0. The parameter sets in
`data/parameters` keep the licenses of the data they are fitted to, CC BY 4.0
for the sets fitted so far, and each has a `.license` file; see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-alpb/THIRD_PARTY.md).
