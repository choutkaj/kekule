# kekule-openff

SMIRNOFF force-field parameterization for
[`kekule`](https://crates.io/crates/kekule), with native NAGL partial charges
from [`kekule-nagl`](https://crates.io/crates/kekule-nagl). It bundles the
OpenFF Rosemary force field, and `kekule-nagl` bundles the Ash charge model,
so a complete parameterization needs no Python, external files, or network
access.

```rust
use kekule::smiles;
use kekule_nagl::NaglModel;
use kekule_openff::ForceField;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut molecule = smiles::to_molecules("CCO")?.remove(0);
    molecule.perceive()?;
    molecule.add_hydrogens(Default::default())?;
    let model = NaglModel::ash()?;
    let parameters = ForceField::rosemary()?.parameterize_molecule(molecule, &model)?;
    println!("{} bonds, charges {:?}", parameters.bonds().len(), parameters.charges().value());
    Ok(())
}
```

Systems are parameterized from a shared topology with
`ForceField::parameterize`, assigning each reusable molecule definition once.
There is no molecule size limit. Custom OFFXML within the supported SMIRNOFF
subset and other exported NAGL bundles (`kekule_nagl::NaglModel::load`) are
supported; see
[CONTRACT.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-openff/CONTRACT.md) for the supported subset, assignment semantics, error
kinds, and validation record. `ParameterizedTopology::to_partial_charges` returns the charges as Kekule's
checked `PartialCharges`. With the default `mm` feature, `ParameterizedTopology::to_mm_system` lowers a result to a `kekule-mm` system, whose `MmPotential` evaluates energies and gradients for minimization with `kekule-potentials`.

The Rosemary force field and the Ash model are licensed under CC BY 4.0; see
`kekule-nagl` for the model and
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-openff/THIRD_PARTY.md). The crate is pure Rust; the Rust code is
MIT OR Apache-2.0.
