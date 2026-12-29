# kekule-mm

Molecular-mechanics systems for topology-bound
[`kekule`](https://crates.io/crates/kekule) structures. An `MmSystem` is a
validated description of the classical terms of one topology: harmonic bonds
and angles, cosine-expansion angles, periodic torsions, inversions,
Lennard-Jones and Coulomb nonbonded interactions with excluded and scaled
pairs, distance constraints and masses, all in fixed units (nm, rad, kJ/mol,
e, Da). `MmPotential` evaluates its energies and exact gradients as a
[`kekule-potentials`](https://crates.io/crates/kekule-potentials) `Potential`,
so it can be minimized and summed with other potentials.

Two force fields ship as modules and lower their parameters to an `MmSystem`
with `to_mm_system`: `kekule_mm::openff`, SMIRNOFF parameterization with the
bundled OpenFF Rosemary force field and charges of any `kekule::charges`
model, and `kekule_mm::uff`, Universal Force Field typing and parameters
following RDKit.

```rust,ignore
let parameters = kekule_mm::uff::parameterize(structure.as_structure_view())?;
let potential = kekule_mm::MmPotential::new(parameters.to_mm_system()?);
```

## Installation

```sh
cargo add kekule-mm
```

The code is licensed under MIT or Apache-2.0. The UFF parameter table is
derived from RDKit (BSD-3-Clause) and the bundled OpenFF force fields are
CC BY 4.0; see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-mm/THIRD_PARTY.md).
