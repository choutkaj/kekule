# Sources and attribution

Original Rust integration is licensed under MIT OR Apache-2.0. Bundled upstream
materials retain their own licenses; the package license does not relicense them.

* **Open Force Field Initiative / Open Forcefield Group**: Rosemary
  `openff_no_water-3.0.0-alpha2b.offxml`, copied unchanged from
  [openff-forcefields](https://github.com/openforcefield/openff-forcefields/blob/e2b6c5c778db03c3c6b4436fb597f2e66db43b95/openforcefields/offxml/openff_no_water-3.0.0-alpha2b.offxml).
  SHA-256 `13040a7d2dd0e993010e2ec9da8ca2ee21cd8b141ce369b4300d74f2b7a31d57`.
  Licensed under **CC BY 4.0**, included at `data/LICENSE-forcefields`.
* **OpenFF NAGL and the Ash model**: native NAGL inference, its normalization
  data, and the Ash model's attribution live in the `kekule-nagl` crate and
  its `THIRD_PARTY.md`; this crate ships no NAGL code or normalization data. The two-model test
  fixture `tests/fixtures/models.json.gz` records OpenFF observations of the
  Ash `openff-gnn-am1bcc-1.0.0.pt` and `openff-gnn-am1bcc-0.1.0-rc.2.pt`
  checkpoints from [openff-nagl-models](https://github.com/openforcefield/openff-nagl-models)
  (CC BY 4.0), with checkpoint/bundle fingerprints and package versions also
  in `tools/openff/models.lock.json`.
* **Greg Landrum and other RDKit contributors**: private nitrogen and phosphorus
  preparation follows
  [RDKit Release_2026_03_3](https://github.com/rdkit/rdkit/tree/Release_2026_03_3),
  especially `Code/GraphMol/MolOps.cpp`.
  BSD license included at `data/LICENSE-rdkit`; RDKit itself is reference-only.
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
Both fixtures are byte-identical to the copies in `kekule-nagl`.
