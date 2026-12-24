# kekule-build

System building for topology-bound
[`kekule`](https://crates.io/crates/kekule) structures. `add_periodic_box`
gives a structure a cubic, dodecahedral, octahedral or explicit periodic cell
centered on it, and `solvate` fills the cell with TIP3P water, neutralizing
counterions and salt. Neither assigns a force field nor equilibrates anything.

```rust
use kekule::{smiles, structure::{Positions, Structure}};
use kekule::units::{Quantity, MOLAR, NANOMETER};
use kekule_build::{add_periodic_box, solvate, BoxShape, PeriodicBoxOptions, SolventOptions};

let sodium = smiles::to_molecules("[Na+]")?.remove(0);
let mut structure = Structure::from_molecule(sodium, &Positions::zeros(1))?;
add_periodic_box(&mut structure, &PeriodicBoxOptions::Padding {
    padding: Quantity::new(1.0, NANOMETER),
    shape: BoxShape::Cube,
})?;
let salt = Quantity::new(0.15, MOLAR);
let report = solvate(&mut structure, &SolventOptions::default().with_ionic_strength(salt))?;
assert!(report.waters_added() > 0);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Placing atoms and fragments on a structure is part of `kekule` itself
(`kekule::structure::placement`).

## Installation

```sh
cargo add kekule kekule-build
```

Licensed under MIT or Apache-2.0. The bundled water box comes from OpenMM (MIT);
see `src/solvent/data/PROVENANCE.md`.
