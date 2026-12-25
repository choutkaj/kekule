# Sources and attribution

Original Rust integration is licensed under MIT OR Apache-2.0. Bundled upstream
materials retain their own licenses; the package license does not relicense them.

* **Open Force Field Initiative / Open Forcefield Group**: Rosemary
  `openff-3.0.0-rc1.offxml`, copied unchanged from
  [openff-forcefields](https://github.com/openforcefield/openff-forcefields/blob/1a4063b18a16636833a0f0f0a119a9d741cf3c61/openforcefields/offxml/openff-3.0.0-rc1.offxml).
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
  data, and the Ash model's attribution live in the `kekule-nagl` crate and
  its `THIRD_PARTY.md`; this crate ships no NAGL code or normalization data. The two-model test
  fixture `tests/fixtures/models.json.gz` records OpenFF observations of the
  Ash `openff-gnn-am1bcc-1.0.0.pt` and `openff-gnn-am1bcc-0.1.0-rc.2.pt`
  checkpoints from [openff-nagl-models](https://github.com/openforcefield/openff-nagl-models)
  (CC BY 4.0), with checkpoint/bundle fingerprints and package versions also
  in `tools/openff/models.lock.json`.
* **RDKit**: the private nitrogen and phosphorus preparation that
  parameterization uses is `kekule_nagl::prepare_molecule`, which follows
  RDKit and carries its attribution and BSD license in the `kekule-nagl`
  crate and its `THIRD_PARTY.md`; this crate ships no RDKit-derived code.
* SMIRNOFF handler semantics follow the OpenFF Toolkit 0.19.0 and Interchange
  0.5.5 reference implementations. Rust code uses Kekule's existing graph and
  SMARTS engine. No InChI implementation is linked or copied.

`tests/fixtures/audit.json.gz` is a byte-identical copy of the original external
reference observations, SHA-256
`cb4fb4b9527049fc8d6fa9364fff060de99e7595c61793a5d423db39e00f13fe`.
It contains upstream NAGL fixture selections and PubChem molecules, with original
source provenance recorded in the retired
[`benchmarks/openff/fixtures/sources.lock.json`](https://github.com/choutkaj/kekule/blob/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff/fixtures/sources.lock.json),
the PubChem corpus locks and
[`benchmarks/openff/archive/previous-validation.zip`](https://github.com/choutkaj/kekule/blob/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff/archive/previous-validation.zip)
at that revision. Tests use reference
fields; original native observations and failures remain unmodified.

The two-model fixture contains independent OpenFF observations on the
original 23 cases and ten additional PubChem cases; their source locks are in
the retired [`benchmarks/openff`](https://github.com/choutkaj/kekule/tree/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff).
Both fixtures are byte-identical to the copies in `kekule-nagl`. They used
Rosemary `openff_no_water-3.0.0-alpha2b.offxml`, which gives the same rules to
every molecule in them but water, sodium and chloride.

`tests/fixtures/solvent.json` holds OpenFF's observations of the bundled force
field's water, ions and xenon, and `tests/fixtures/offxml-generalization.json.gz`
the Toolkit's reading of the whole file. `tools/openff` generates both.
