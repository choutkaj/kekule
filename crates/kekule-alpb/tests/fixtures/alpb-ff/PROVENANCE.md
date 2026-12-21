# alpb-ff parity fixtures

The ten `*.json` files are unchanged copies of `fixtures/*.json` of the
alpb-ff repository at commit 2f62d1d (2026-12-21): format `alpb-ff/fixture`,
version 3, of alpb-ff's spec version 3 (its `docs/MODEL.md` §10.2). alpb-ff's
Rust implementation wrote them (`alpbff fixtures 0.1.0`) and its PyTorch
implementation reproduces them at the tolerances of its `docs/MODEL.md`
§10.3, which `tests/alpb_ff_fixtures.rs` and the unit test
`born_radii_and_areas_match_the_alpb_ff_fixtures` apply.

Each file holds a lowered model (globals and per-atom values) and two
conformers with energies, gradients, Born radii and areas. The parameters are
alpb-ff's `params/alpb-ff-initial.json` with every hydrogen-bond strength set
by element and an energy shift of 1.25 kJ/mol; the charges are NAGL Ash
(`openff-gnn-am1bcc-1.0.0`) charges. Each file's `description` names its
source record and edits.

Sources, as alpb-ff's `fixtures/README.md` states them:

- FreeSolv v0.52, CC BY 4.0 (data). D. L. Mobley, J. P. Guthrie,
  J. Comput.-Aided Mol. Des. 28, 711 (2014); G. Duarte Ramos Matos et al.,
  J. Chem. Eng. Data 62, 1559 (2017), doi:10.1021/acs.jced.7b00104; Zenodo
  doi:10.5281/zenodo.1161245. The fixtures adapt its structures (geometries
  perturbed, protons removed or added, parameters assigned).
- FlexiSol (github.com/grimme-lab/flexisol at 7b44798), MIT license (below).
  L. Wittmann, C. E. Selzer, S. Grimme, Chem. Sci. 16, 22976 (2025),
  doi:10.1039/D5SC06406F. Used for `fipronil.json` and
  `picloram_zwitterion.json`.

FlexiSol license, as distributed in its `LICENSE.txt`:

```text
MIT License

Copyright (c) 2025 L. Wittmann, C. E. Selzer, S. Grimme

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
