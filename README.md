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

`kekule` re-exports five library crates under one path per module. A crate
that needs only part of the library can depend on the lowest one it uses:

| Crate | Provides |
| --- | --- |
| [`kekule-core`](https://crates.io/crates/kekule-core) | Units, math, diagnostics, elements, atoms and bonds, `Topology` and its editor, molecules, the hierarchy, represented stereo, properties, selections, geometries, structures and structure sets, and crystal symmetry |
| [`kekule-chem`](https://crates.io/crates/kekule-chem) | Perception, CIP, stereo perception, hydrogens, canonical labels, SMILES, SMARTS and substructure search, tautomers, standardization, descriptors, preparation, and charges |
| [`kekule-io`](https://crates.io/crates/kekule-io) | Molfile and SDF, XYZ, CIF and mmCIF, PDB, chemical component dictionaries, structure provenance, and assembly definitions |
| [`kekule-analysis`](https://crates.io/crates/kekule-analysis) | Building, alignment and RMSD, sequence alignment, clustering, DSSP, interactions, structure validation, and the selection language |
| [`kekule-native`](https://crates.io/crates/kekule-native) | The native format, and detection of every format Kekule reads |

Sister crates add the rest of the workspace:

| Crate | Provides |
| --- | --- |
| [`kekule-nagl`](https://crates.io/crates/kekule-nagl) | Native OpenFF NAGL partial charges, with the bundled Ash model, as a `kekule::charges` model |
| [`kekule-openff-ash`](https://crates.io/crates/kekule-openff-ash) | The OpenFF Ash charge model as data, a default dependency of `kekule-nagl` |
| [`kekule-solvation`](https://crates.io/crates/kekule-solvation) | ALPB implicit water as a `kekule-potentials` potential, with parameters for the Ash NAGL charges and, less accurate, for the EEQ-graph charges of `kekule`; and approximate OBC2 GBSA water for other elements and charge models |
| [`kekule-mm`](https://crates.io/crates/kekule-mm) | Molecular-mechanics systems of a topology, with their energies and gradients, and the force fields that lower to them: SMIRNOFF parameterization with the bundled OpenFF Rosemary force field and charges of any `kekule::charges` model (`kekule_mm::openff`), and Universal Force Field atom typing and parameters following RDKit (`kekule_mm::uff`) |
| [`kekule-potentials`](https://crates.io/crates/kekule-potentials) | The energy and gradient contract for potentials, sums of potentials, and L-BFGS geometry minimization |
| [`kekule-traj`](https://crates.io/crates/kekule-traj) | XYZ, DCD, TRR and XTC trajectory codecs, streaming readers and writers, indexed trajectories with file fingerprints, and unwrapping through time |

## Concepts

`Topology` is the foundational type: the chemistry of a system without its geometry. It stores atoms, bonds and represented stereo in flat columns indexed by `AtomIndex` and `BondIndex`, together with a hierarchy of chains and residues, read through `ChainView` and `ResidueView`. Derived chemistry, such as rings, aromaticity and inferred hydrogens, is a separate value: `Perception::perceive(&topology)` computes it, and functions that need it take both. A topology may be disconnected. Its molecules are its connected components, derived on request: `molecules()` gives `Molecule` views that borrow the topology, and `unique_molecules()` groups equal molecules, so work such as perception or partial charges is done once for a hundred waters and copied to each. Coordinates are detached from `Topology`: they live in a `Geometry`, which is where the atoms are plus the per-atom state recorded at that arrangement: `Positions`, an optional periodic cell, and geometry properties, with velocities and forces where a source records them. A `TopologyEditor` edits a topology and returns the edited one with an `EditMap` from old to new indices.
```text
Topology  = atoms + bonds + stereo + Hierarchy + properties
Perception = rings, aromaticity, hydrogens and more, computed from a Topology
Molecule  = a view of one connected component of a Topology
Hierarchy = Chain -> Residue -> atoms
```
Higher, modeling-oriented objects are built around `Topology` and contain actual instances of molecules including their coordinates. A `Structure` is a topology with one geometry of it. A `StructureSet` holds many geometries of one system in memory. Each geometry carries its own time and step and its own properties, such as the energy of an optimization step or the coordinate of a scan point, and `StructureSet::column` reads one such property across the set; the set itself gives its order no meaning. Optional log weights, one natural log per geometry as a plain slice, weigh a set's geometries in RMSF, contact occupancy, and clustering, and a `Clustering` groups some of its geometries into clusters, each with a representative. Both are values beside the set, indexed by its geometries; reweighting, landscapes, and sampling records belong to the host. `StructureSet::select` copies chosen geometries, such as every tenth frame. Where bonds break or form, as along a reaction, a `MultiTopologySet` holds geometries of the same atoms with several topologies and the one each geometry belongs to; you provide the topologies, and it converts to a `StructureSet` without copying coordinates. An indexed trajectory file of `kekule-traj` (`kekule_traj::io::open_indexed_trajectory(..)?.into_indexed_trajectory()`, a `kekule_traj::IndexedTrajectory`) reads any geometry by index and loads chosen ones into a set; streaming readers fill one reused `Geometry` frame by frame, and RMSF and contact-occupancy accumulators observe each frame in turn.

```text
Structure    = Topology + positions, cell, occupancies, B-factors, properties
StructureSet = Topology + Geometries (positions, cell, occupancies, B-factors, velocities, forces, time, step, own and atom properties)
               + set properties
MultiTopologySet = Topologies of the same atoms + Geometries + the topology index of each geometry + set properties
IndexedTrajectory = a trajectory file read by geometry index, loading chosen geometries into a StructureSet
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
| PDB | yes | yes |
| XYZ, one or many frames | yes | yes |
| Native Kekule format | yes | yes |
| DCD, TRR and XTC trajectories, with `kekule-traj` | yes | yes |

## Examples

### First steps

```rust
use kekule::{descriptors, perception::Perception, smiles};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let aspirin = smiles::read("CC(=O)Oc1ccccc1C(=O)O")?;
    let perception = Perception::perceive(&aspirin)?;
    let formula = descriptors::molecular_formula(&aspirin, &perception)?;
    println!("{formula} {}", smiles::write(&aspirin)?);
    // C9H8O4 CC(=O)Oc1ccccc1C(=O)O
    Ok(())
}
```

### SMILES

Load and inspect a simple chiral molecule, assign its stereochemistry, detect
its rotatable bonds, then write canonical and isomeric SMILES:

```rust
use std::error::Error;

use kekule::{
    descriptors::{self, RotatableBondOptions},
    perception::Perception,
    smiles::{self, SmilesWriteOptions},
    stereo,
};

fn main() -> Result<(), Box<dyn Error>> {
    // A dot-free SMILES produces one connected molecule.
    let molecule = smiles::read("C[C@@H](C(=O)O)N")?;
    assert!(molecule.is_connected());
    let mut perception = Perception::perceive(&molecule)?;

    println!("atoms: {}", molecule.atom_count());
    println!("bonds: {}", molecule.bond_count());
    println!("formal charge: {}", molecule.formal_charge());

    // Print canonical and isomeric SMILES
    let canonical = smiles::write(&molecule)?;
    let isomeric = smiles::write_with(&molecule, &SmilesWriteOptions::isomeric())?;
    println!("canonical SMILES: {canonical}");
    println!("isomeric SMILES: {isomeric}");

    // Assign and print stereochemistry
    let stereochemistry = stereo::cip::assign_cip_descriptors(&molecule, &mut perception)?;
    for assignment in &stereochemistry.assigned {
        println!("{}: {:?}", assignment.element, assignment.descriptor);
    }

    // Assign and print rotatable bonds
    let rotatable = descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT)?;
    for &bond_id in rotatable.bond_indices() {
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
    mmcif::{self, MmcifBlockSource},
    sdf,
    structure::Structure,
};

fn print_structure(label: &str, structure: &Structure) {
    println!(
        "{label}: {} molecules, {} atoms, {} bonds",
        structure.topology().molecule_count(),
        structure.atom_count(),
        structure.topology().bond_count(),
    );
}

fn main() -> Result<(), Box<dyn Error>> {
    // SDF is record-oriented. This example deliberately loads one record.
    let sdf_record = sdf::records(File::open("ligand.sdf")?)
        .next()
        .expect("SDF has a record")?;
    let sdf_structure = sdf_record.molfile.structure;
    assert!(sdf_structure.topology().is_connected());
    print_structure("SDF structure", &sdf_structure);
    sdf::write_to(File::create("ligand-copy.sdf")?, [&sdf_structure])?;

    // mmCIF is block-oriented. `interpret` requires exactly one atom-site block
    // and selects one coordinate model using the default options.
    let cif_document = mmcif::parse(&fs::read_to_string("cofactor.cif")?)?;
    let cif_interpretation = cif_document.interpret()?;
    let cif_structure = cif_interpretation.structure();
    assert!(cif_structure.topology().is_connected());
    print_structure("mmCIF structure", cif_structure);
    // Writing with the provenance keeps the source entity semantics.
    let block = MmcifBlockSource::from(&cif_interpretation);
    mmcif::write_to(File::create("cofactor-copy.cif")?, [block])?;

    // Append the cofactor to the ligand's topology, then give the edited
    // structure the cofactor's positions for the atoms it added.
    let mut editor = sdf_structure.topology().edit();
    editor.append(cif_structure.topology())?;
    let (topology, map) = editor.finish()?;
    let combined = sdf_structure.edited(topology, &map, cif_structure.positions().values())?;
    print_structure("combined structure", &combined);

    // Write the combined Structure into mmCIF file
    mmcif::write_to(File::create("combined.cif")?, [&combined])?;

    Ok(())
}
```
The combined-structure example intentionally requires one connected small molecule per input. Multi-record SDF documents, multi-block or multi-model mmCIF documents, and macromolecular systems require explicit source selection.


## Contributing

Currently not accepting contributions.

## License

`kekule` is available under either the [Apache License 2.0](https://github.com/choutkaj/kekule/blob/main/LICENSE-APACHE) or the [MIT license](https://github.com/choutkaj/kekule/blob/main/LICENSE-MIT), at your option.

Bundled third-party code and data keep their own licences, which each crate's
`license` field declares: `kekule-core` and `kekule-chem` contain RDKit-derived
code
([BSD-3-Clause](https://github.com/choutkaj/kekule/blob/main/crates/kekule-chem/LICENSE-RDKit)),
`kekule-chem` the published EEQ parameters and covalent radii as
tad-multicharge and tad-mctc give them (Apache-2.0), and `kekule-analysis` the
OpenMM TIP3P water box (MIT);
`kekule-nagl` and `kekule-mm`
contain RDKit-derived code (BSD-3-Clause); `kekule-nagl` ports
openff-nagl (MIT); and `kekule-mm`, `kekule-nagl` and `kekule-openff-ash`
bundle OpenFF data under CC BY 4.0. The parameter sets of `kekule-solvation` are under
CC BY-SA 4.0.
