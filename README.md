<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/choutkaj/kekule/main/assets/kekule-logo-dark.svg">
    <img alt="KEKULE - cheminformatics in Rust" src="https://raw.githubusercontent.com/choutkaj/kekule/main/assets/kekule-logo-light.svg" width="250">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/choutkaj/kekule/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/choutkaj/kekule/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://crates.io/crates/kekule"><img alt="crates.io version" src="https://img.shields.io/crates/v/kekule.svg"></a>
  <a href="https://github.com/choutkaj/kekule/blob/main/Cargo.toml"><img alt="MSRV 1.89" src="https://img.shields.io/badge/MSRV-1.89-blue.svg"></a>
  <a href="https://github.com/choutkaj/kekule#license"><img alt="License: MIT OR Apache-2.0" src="https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg"></a>
</p>

`kekule` is an experimental chemistry backend scoped for both small molecules and macromolecules. The project is intended to cover regular cheminformatics workflows, as well as modeling-oriented tasks. `kekule` is human-architected and AI-coded.

The architectural contract lives in [`SPEC.md`](https://github.com/choutkaj/kekule/blob/main/SPEC.md).

> [!NOTE]
> `kekule` is in early development and should be considered unstable.

## Installation

```sh
cargo add kekule
```

Sister crates add the rest of the workspace:

| Crate | Provides |
| --- | --- |
| [`kekule-openff`](https://crates.io/crates/kekule-openff) | SMIRNOFF force-field parameterization with the bundled OpenFF Rosemary force field and NAGL partial charges from `kekule-nagl`, lowered to `kekule-mm` systems |
| [`kekule-nagl`](https://crates.io/crates/kekule-nagl) | Native OpenFF NAGL partial charges, with the bundled Ash model, as a `kekule::charges` model |
| [`kekule-openff-ash`](https://crates.io/crates/kekule-openff-ash) | The OpenFF Ash charge model as data, a default dependency of `kekule-nagl` |
| [`kekule-uff`](https://crates.io/crates/kekule-uff) | Universal Force Field atom typing and parameters following RDKit, lowered to `kekule-mm` systems |
| [`kekule-alpb`](https://crates.io/crates/kekule-alpb) | ALPB implicit water as a `kekule-potentials` potential, with parameters for the Ash NAGL charges and, less accurate, for the EEQ-graph charges of `kekule`; and approximate OBC2 GBSA water for other elements and charge models |
| [`kekule-mm`](https://crates.io/crates/kekule-mm) | Molecular-mechanics systems of a topology, with their energies and gradients |
| [`kekule-potentials`](https://crates.io/crates/kekule-potentials) | The energy and gradient contract for potentials, sums of potentials, and L-BFGS geometry minimization |

## Concepts

`Molecule` is the foundational type storing one molecule without its geometry. `Molecule` must be a connected graph. Its `Graph` owns authoritative chemistry, while its `Perception` stores derived chemical perception such as rings and aromaticity. `Topology` is a collection of one or more `Molecule`s together with their hierarchy of chains, residues, and atom sites, read through `ChainView`, `ResidueView`, and `AtomSiteView`. `Molecule`s in `Topology` are not stored naively, but as `MoleculeDefinition`s and instances. For example, a hundred water molecules will be stored as one definition and a hundred instances. Coordinates are detached from `Molecule` and `Topology`: they live in a `Geometry`, which is where the atoms are plus the per-atom state recorded at that arrangement: `Positions`, an optional periodic cell, and geometry properties, with velocities and forces where a source records them.
```text
Molecule  = Graph + Perception + Properties
Topology  = collection of Molecules (stored as definitions and instances) + Hierarchy
Hierarchy = Chain -> Residue -> AtomSite
```
Higher, modeling-oriented objects are built around `Topology` and contain actual instances of molecules including their coordinates. A `Structure` is a topology with one geometry of it. A `StructureSet` holds many geometries of one system, with columns of one value per geometry such as a bias energy. An optional order places every geometry: in time for a trajectory, by step for an optimization, or along one coordinate for a scan. Optional log weights, one natural log per geometry as a plain slice, weigh a set's geometries in RMSF, contact occupancy, and clustering, and a `Clustering` groups some of its geometries into clusters, each with a representative. Both are values beside the set, indexed by its geometries; reweighting, landscapes, and sampling records belong to the host. `StructureSet::from_reader` loads chosen geometries of any set, such as every tenth frame of a file. A structure set read from an indexed trajectory file (`traj::io::open_indexed_trajectory(..)?.into_structure_set()`) holds no geometries in memory and decodes each one when it is read. `traj::Processed` makes molecules whole, wraps, centers, fits, smooths, and subsets geometries as they are read, and RMSF, contact occupancy, RMSD, and pairwise fits read any set through the `StructureSetRead` trait.

```text
Structure    = Topology + positions, cell, occupancies, B-factors, properties
StructureSet = Topology + Geometries (positions, cell, occupancies, B-factors, velocities, forces, atom and bond properties)
               + optional Order (times and steps, steps, or coordinate values)
               + columns (a row per geometry)
StructureSet<IndexedFile> = the same, with each geometry read from a trajectory file
Log weights  = an optional natural-log weight per geometry, a plain slice
Clustering   = an optional cluster per geometry + a representative geometry per cluster
```

## Formats

Supported formats:

| Format | Read | Write |
| --- | --- | --- |
| SMILES, including CXSMILES extensions and `.smi` record streams | yes | yes |
| Molfile V2000 and V3000 | yes | yes |
| SDF, streamed record by record | yes | yes |
| mmCIF | yes | yes |
| PDB | yes | no |

## Examples

### SMILES

Load and inspect a simple chiral molecule, assign its stereochemistry, detect
its rotatable bonds, then write canonical and isomeric SMILES:

```rust
use std::error::Error;

use kekule::{
    descriptors::{self, RotatableBondOptions},
    smiles::{self, SmilesWriteOptions},
    stereo,
};

fn main() -> Result<(), Box<dyn Error>> {
    // A dot-free SMILES produces one connected molecule.
    let mut molecules = smiles::to_molecules("C[C@@H](C(=O)O)N")?;
    let mut molecule = molecules.pop().expect("SMILES contains one molecule");
    molecule.perceive()?;

    println!("atoms: {}", molecule.atom_count());
    println!("bonds: {}", molecule.bond_count());
    println!("formal charge: {}", molecule.formal_charge());

    // Print canonical and isomeric SMILES
    let (canonical, _report) = smiles::write(&molecule, SmilesWriteOptions::canonical())?;
    let (isomeric, _report) = smiles::write(&molecule, SmilesWriteOptions::isomeric())?;
    println!("canonical SMILES: {canonical}");
    println!("isomeric SMILES: {isomeric}");

    // Assign and print stereochemistry
    let stereochemistry = stereo::cip::assign_cip_descriptors(&mut molecule, Default::default())?;
    for assignment in stereochemistry.assigned() {
        println!("{}: {:?}", assignment.element(), assignment.descriptor());
    }

    // Assign and print rotatable bonds
    let rotatable = descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)?;
    for &bond_id in rotatable.bond_ids() {
        let bond = molecule.bond(bond_id).expect("detected bonds are in the molecule");
        println!("rotatable {bond_id}: {}-{}", bond.a(), bond.b());
    }
    Ok(())
}
```

### SDF and mmCIF structures

Load one small molecule from an SDF record and another from an mmCIF data block, inspect and save both structures, then combine them into a new structure and write it as mmCIF. The example reads
`ligand.sdf` and `cofactor.cif` from the working directory:

```rust,no_run
use std::{
    error::Error,
    fs::{self, File},
};

use kekule::{
    mmcif::{self, MmcifBlockSource, MmcifWriteOptions},
    sdf::{self, SdfWriteOptions},
    structure::Structure,
};

fn print_structure(label: &str, structure: &Structure) {
    println!(
        "{label}: {} molecules, {} atoms, {} bonds",
        structure.topology().instance_count(),
        structure.atom_count(),
        structure.topology().bond_count(),
    );
}

fn main() -> Result<(), Box<dyn Error>> {
    // SDF is record-oriented. This example deliberately loads one record.
    let sdf_document = sdf::parse_str(&fs::read_to_string("ligand.sdf")?, Default::default())?;
    let sdf_record = sdf_document.records().first().expect("SDF has a record");
    let sdf_structure = sdf_record.interpret(Default::default())?.into_structure();
    assert_eq!(sdf_structure.topology().instance_count(), 1);
    print_structure("SDF structure", &sdf_structure);
    sdf::write_to(
        &mut File::create("ligand-copy.sdf")?,
        [&sdf_structure],
        SdfWriteOptions::default(),
    )?;

    // mmCIF is block-oriented. `interpret` requires exactly one atom-site block
    // and selects one coordinate model using the default options.
    let cif_document = mmcif::parse_str(&fs::read_to_string("cofactor.cif")?, Default::default())?;
    let cif_interpretation = cif_document.interpret(Default::default())?;
    let cif_structure = cif_interpretation.structure();
    assert_eq!(cif_structure.topology().instance_count(), 1);
    print_structure("mmCIF structure", cif_structure);
    // Writing with the provenance keeps the source entity semantics.
    let block = MmcifBlockSource::from(&cif_interpretation);
    mmcif::write_to(
        &mut File::create("cofactor-copy.cif")?,
        [block],
        MmcifWriteOptions::default(),
    )?;

    // Initiate Structure builder and combine both structures
    let mut builder = Structure::builder();
    builder.add_molecule(
        sdf_structure.topology().instances().next().unwrap().molecule().clone(),
        sdf_structure.positions(),
    )?;
    builder.add_molecule(
        cif_structure.topology().instances().next().unwrap().molecule().clone(),
        cif_structure.positions(),
    )?;
    let combined = builder.build()?;
    print_structure("combined structure", &combined);

    // Write the combined Structure into mmCIF file
    mmcif::write_to(
        &mut File::create("combined.cif")?,
        [&combined],
        MmcifWriteOptions::default(),
    )?;

    Ok(())
}
```
The combined-structure example intentionally requires one connected small molecule per input. Multi-record SDF documents, multi-block or multi-model mmCIF documents, and macromolecular systems require explicit source selection.


## Contributing

Currently not accepting contributions.

## License

`kekule` is available under either the [Apache License 2.0](https://github.com/choutkaj/kekule/blob/main/LICENSE-APACHE) or the [MIT license](https://github.com/choutkaj/kekule/blob/main/LICENSE-MIT), at your option.

Bundled third-party code and data keep their own licences, which each crate's
`license` field declares: `kekule` contains RDKit-derived code
([BSD-3-Clause](https://github.com/choutkaj/kekule/blob/main/crates/kekule/LICENSE-RDKit)),
the OpenMM TIP3P water box (MIT), and the published EEQ parameters and covalent
radii as tad-multicharge and tad-mctc give them (Apache-2.0);
`kekule-nagl` and `kekule-uff`
contain RDKit-derived code (BSD-3-Clause); `kekule-nagl` ports
openff-nagl (MIT); and `kekule-openff`, `kekule-nagl` and `kekule-openff-ash`
bundle OpenFF data under CC BY 4.0. The parameter sets of `kekule-alpb` are under
CC BY-SA 4.0.
