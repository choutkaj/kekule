# kekule-mm

Molecular-mechanics systems for topology-bound
[`kekule`](https://crates.io/crates/kekule) structures. An `MmSystem` is a
validated description of the classical terms of one topology: harmonic bonds
and angles, cosine-expansion angles, periodic torsions, inversions,
Lennard-Jones and Coulomb nonbonded interactions with excluded and scaled
pairs, distance constraints and masses, all in canonical units. `MmPotential`
evaluates its energies and exact gradients as a
[`kekule-potentials`](https://crates.io/crates/kekule-potentials) `Potential`,
so it can be minimized and summed with other potentials.

Force fields lower their parameters to an `MmSystem`: `kekule-openff` and
`kekule-uff` do so through `to_mm_system` behind their default `mm` feature.

```rust,ignore
let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
let potential = kekule_mm::MmPotential::new(parameters.to_mm_system()?);
```

## Installation

```sh
cargo add kekule-mm
```

Licensed under MIT or Apache-2.0.
