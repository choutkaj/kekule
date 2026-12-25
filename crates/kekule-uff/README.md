# kekule-uff

Universal Force Field (UFF) atom typing and parameters for
[`kekule`](https://crates.io/crates/kekule). It types every atom of a structure's
topology and assigns the bond, angle, torsion, inversion and van der Waals
parameters of Rappé et al. (J. Am. Chem. Soc. 1992, 114, 10024), following
RDKit Release_2026_03_3 rule for rule except at some coordination centers.
Transition metals, halogens and noble gases with several neighbors, and centers
with equatorial lone pairs take their angles from their coordination geometry
where UFF's atom type was made for another one: PtCl4(2-) is square planar and
perchlorate tetrahedral.

```rust
use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
use kekule::units::{Quantity, NANOMETER};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let topology = smiles::to_topology("[H]C([H])=O")?;
    let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
    let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
    let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
    println!("{} bonds, {} angles", parameters.bonds().len(), parameters.angles().len());
    Ok(())
}
```

Coordinates are read only to choose which neighbors of a square-planar,
bipyramidal or octahedral center are opposite each other.
Every hydrogen must be an explicit atom. With the default `mm` feature,
`UffParameters::to_mm_system` lowers the parameters to a `kekule-mm` system,
whose `MmPotential` evaluates energies and gradients for minimization with
`kekule-potentials`. The crate documentation lists every departure from RDKit.

The atom typing and the parameter table are ported from RDKit (BSD-3-Clause);
see
[THIRD_PARTY.md](https://github.com/choutkaj/kekule/blob/main/crates/kekule-uff/THIRD_PARTY.md).
The crate is pure Rust; the Rust code is MIT OR Apache-2.0.
