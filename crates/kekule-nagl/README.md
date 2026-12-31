# kekule-nagl

Native OpenFF NAGL graph-neural-network partial charges for
[`kekule`](https://crates.io/crates/kekule). It bundles the Ash charge model
(`openff-gnn-am1bcc-1.0.0`) through the default `ash` feature, so charging
needs no Python, external files, or network access.

```rust
use kekule::{charges, perception::Perception, smiles};
use kekule_nagl::NaglModel;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut topology = smiles::read("CCO", &Default::default())?.topology;
    let perception = Perception::of(&topology)?;
    kekule::hydrogens::add_hydrogens(&mut topology, &perception, Default::default())?;
    let model = NaglModel::ash()?;
    let molecule = topology.molecule(0).ok_or("no molecule")?;
    println!("{:?}", model.assign_charges(molecule)?.charges);
    // Or through Kekule's charge contract, once per unique molecule.
    let checked = charges::assign(&model, topology)?;
    println!("{:?}", checked.charges());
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
