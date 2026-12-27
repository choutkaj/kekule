# kekule-nagl

Native OpenFF NAGL graph-neural-network partial charges for
[`kekule`](https://crates.io/crates/kekule). It bundles the Ash charge model
(`openff-gnn-am1bcc-1.0.0`) through the default `ash` feature, so charging
needs no Python, external files, or network access.

```rust
use kekule::{charges, smiles, topology::Topology};
use kekule_nagl::NaglModel;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut molecule = smiles::to_molecules("CCO")?.remove(0);
    molecule.perceive()?;
    molecule.add_hydrogens(Default::default())?;
    let model = NaglModel::ash()?;
    println!("{:?}", model.assign_charges(&molecule)?.charges().value());
    // Or through Kekule's charge contract, one definition at a time.
    let checked = charges::assign(&model, Topology::from_molecule(molecule)?)?;
    println!("{:?}", checked.charges().value());
    Ok(())
}
```

`NaglModel::load` loads other exported model bundles. Charges come from the
model's lookup table, otherwise neural inference, corrected to conserve the
formal charge. There is no molecule size limit. See
[CONTRACT.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-nagl/CONTRACT.md)
for the supported models, lookup semantics, error kinds, and validation
record. The OpenFF force field of
[`kekule-mm`](https://crates.io/crates/kekule-mm) takes these models, like any
charge model, for SMIRNOFF parameterization.

The Ash model is licensed under CC BY 4.0; see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-nagl/THIRD_PARTY.md).
The crate is pure Rust; the Rust code is MIT OR Apache-2.0.
