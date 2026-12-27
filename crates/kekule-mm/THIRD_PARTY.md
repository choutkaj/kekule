# Sources and attribution

Original Rust integration is licensed under MIT OR Apache-2.0. Ported and
bundled upstream materials retain their own licenses; the package license does
not relicense them.

## UFF

* **Greg Landrum and other RDKit contributors**: UFF atom typing, parameter
  assignment and the parameter table are ported from
  [RDKit Release_2026_03_3](https://github.com/rdkit/rdkit/tree/Release_2026_03_3)
  (commit `e74e7b0a5a2fc4e7f77c04ec26a61d4b8edbf22f`):
  * `Code/ForceField/UFF/Params.cpp`: the atomic parameter table
    (`defaultParamData`), transcribed in its row order and units into
    `src/uff/atom_types/table.rs` with lawrencium's row relabelled from
    `Lw6+3` to `Lr6+3`, and the bond-rest-length, force-constant and
    torsion-barrier formulas;
  * `Code/GraphMol/ForceFieldHelpers/UFF/AtomTyper.cpp`: atom labels,
    hybridization and oxidation-state rules, and the angle, torsion and
    inversion parameter rules;
  * `Code/GraphMol/ForceFieldHelpers/UFF/Builder.cpp`: which bonds, angles,
    torsions, inversions and pairs get terms, the small-ring and
    trigonal-bipyramid angle rules, and torsion barriers shared about a bond;
  * `Code/ForceField/UFF/Nonbonded.cpp`: the van der Waals evaluation cutoff.

  Hybridization and conjugation (`Code/GraphMol/ConjugHybrid.cpp`) and the
  sanitization cleanup of nitrogen and phosphorus drawn with five bonds
  (`Code/GraphMol/MolOps.cpp`) come from the `kekule` crate, which carries
  its own RDKit notice in `LICENSE-RDKit`.

  BSD 3-Clause license included at `data/LICENSE-rdkit`. RDKit itself is a
  benchmark reference only, never a dependency.

## OpenFF

* **Open Force Field Initiative / Open Forcefield Group**: Rosemary
  `openff-3.0.0-rc1.offxml`, copied unchanged from
  [openff-forcefields](https://github.com/openforcefield/openff-forcefields/blob/1a4063b18a16636833a0f0f0a119a9d741cf3c61/openforcefields/offxml/openff-3.0.0-rc1.offxml)
  to `data/rosemary.offxml`.
  SHA-256 `e9fc46e05019ee03514529931494f2079eccb436becfd0f5b164f35f8f6f5c62`.
  Licensed under **CC BY 4.0**, included at `data/LICENSE-forcefields`.
* **Divalent ion parameters**: `data/divalent-ions-opc3.offxml` is written for
  this crate. Its numbers are those printed in Table 4 of Z. Li, L. F. Song,
  P. Li and K. M. Merz Jr., "Systematic Parametrization of Divalent Metal Ions
  for the OPC3, OPC, TIP3P-FB, and TIP4P-FB Water Models", *J. Chem. Theory
  Comput.* 2020, 16, 4429-4442,
  [10.1021/acs.jctc.0c00194](https://doi.org/10.1021/acs.jctc.0c00194). No
  file of another program was read for it.
* **OpenFF NAGL and the Ash model**: native NAGL inference, its normalization
  data, the Ash model, and the reference fixtures `audit.json.gz` and
  `models.json.gz` that this crate's tests also read live in the
  `kekule-nagl` crate, which records their sources in its `THIRD_PARTY.md`.
  This crate ships no NAGL code, data or fixtures.
* SMIRNOFF handler semantics follow the OpenFF Toolkit 0.19.0 and Interchange
  0.5.5 reference implementations. Rust code uses Kekule's existing graph and
  SMARTS engine.

`tests/fixtures/solvent.json` holds OpenFF's observations of the bundled force
field's water, ions and xenon, and `tests/fixtures/offxml-generalization.json.gz`
the Toolkit's reading of the whole file. `tools/openff` generates both.
