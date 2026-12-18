# Sources and attribution

Original Rust integration is licensed under MIT OR Apache-2.0. Ported upstream
material retains its own license; the package license does not relicense it.

* **Greg Landrum and other RDKit contributors**: UFF atom typing, parameter
  assignment and the parameter table are ported from
  [RDKit Release_2026_03_3](https://github.com/rdkit/rdkit/tree/Release_2026_03_3)
  (commit `e74e7b0a5a2fc4e7f77c04ec26a61d4b8edbf22f`):
  * `Code/ForceField/UFF/Params.cpp`: the atomic parameter table
    (`defaultParamData`), transcribed in its row order and units into
    `src/atom_types/table.rs` with lawrencium's row relabelled from `Lw6+3`
    to `Lr6+3`, and the bond-rest-length, force-constant and torsion-barrier
    formulas;
  * `Code/GraphMol/ForceFieldHelpers/UFF/AtomTyper.cpp`: atom labels,
    hybridization and oxidation-state rules, and the angle, torsion and
    inversion parameter rules;
  * `Code/GraphMol/ForceFieldHelpers/UFF/Builder.cpp`: which bonds, angles,
    torsions, inversions and pairs get terms, the small-ring and
    trigonal-bipyramid angle rules, and torsion barriers shared about a bond;
  * `Code/ForceField/UFF/Nonbonded.cpp`: the van der Waals evaluation cutoff;
  * `Code/GraphMol/MolOps.cpp`: the sanitization cleanup of nitrogen and
    phosphorus oxides drawn with five bonds.

  Hybridization and conjugation (`Code/GraphMol/ConjugHybrid.cpp`) come from
  the `kekule` crate, which carries its own RDKit notice in `LICENSE-RDKit`.

  BSD 3-Clause license included at `data/LICENSE-rdkit`. RDKit itself is a
  benchmark reference only, never a dependency.
