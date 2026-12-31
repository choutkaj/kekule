# Native NAGL charges and the Ash model

`NaglModel` charges explicit-hydrogen molecules with an exported OpenFF NAGL
model: an exact entry of the model's lookup table first, otherwise neural
inference, corrected to conserve the formal charge. `NaglModel::ash()` loads
the bundled Ash model (`openff-gnn-am1bcc-1.0.0`), which OpenFF's Rosemary
force field requires. `kekule-mm`'s OpenFF parameterization takes it, as it
takes any charge model, where a force field's LibraryCharges take precedence.

```rust
use kekule::{charges, smiles};
use kekule_nagl::{NaglModel, NaglSource};

let mut topology = smiles::read("CCO", &Default::default())?.topology;
let perception = kekule::perception::Perception::of(&topology)?;
kekule::hydrogens::add_hydrogens(&mut topology, &perception, Default::default())?;
let model = NaglModel::ash()?;
let assigned = model.assign_charges(topology.molecule(0).unwrap())?;
assert!(matches!(assigned.source, NaglSource::Lookup { .. }));
assert_eq!(&assigned.model, model.identity());

// Through Kekule's charge contract, each unique molecule is charged once.
let checked = charges::assign(&model, topology)?;
assert_eq!(checked.origins()[0].model().as_str(), "openff.nagl");
# Ok::<(), Box<dyn std::error::Error>>(())
```

`NaglModel` is `Send + Sync`, so one loaded model can serve concurrent
assignments. It implements `kekule::charges::ChargeModel` as `openff.nagl`:
`kekule::charges::assign` charges each unique molecule of a topology once,
gives each molecule an origin whose detail is its unique molecule's
`NaglOrigin` (the `ModelIdentity` and the `NaglSource`), and checks the
per-molecule sums. Every origin named `openff.nagl` carries a `NaglOrigin`, and
the model's file name without `.pt` as its model ID, also in OpenFF
parameterizations. A molecule the model cannot
charge fails as a `ChemistryError` of kind `ChargeModel` naming the molecule,
with the `NaglError` as its source.

## Errors

Every failure is a `kekule_nagl::NaglError`. `NaglError::kind()` returns a
stable `NaglErrorKind` for programmatic handling. The display text is one or
two sentences: the file that failed to load, then the detail. File failures
name the file through `NaglError::path()`. Failures caused by particular atoms
name every such atom through `NaglError::atoms()`, by its index in the
topology of the molecule passed in: all atoms with implicit hydrogens or radicals (a metal ion without
bonds is no radical), all atoms of
elements outside the model's domain, all atoms a forbidden domain pattern
matches, and the atoms whose element, connectivity, or delocalized bonds the
features cannot encode. `NaglModel::elements()` and
`NaglModel::supports_element()` give the element domain, so a host can refuse
a molecule before charging it. A wrapped lower-level error (I/O, JSON, or a
Kekule perception error) is the source, for downcasting; an application
writes the `source()` chain after the message.

| Kind | Meaning |
| --- | --- |
| `Io` | Reading a bundle file failed |
| `Model` | A model bundle is malformed, corrupt, unsupported, or has inconsistent lookup data |
| `UnsupportedMolecule` | Implicit hydrogens, radicals, delocalized bonds, or elements, connectivities, or patterns outside the model domain |
| `Charges` | Charge equilibration is singular or yields nonfinite values |
| `Identity` | A lookup hit cannot be mapped onto its entry |
| `Limit` | A bounded combinatorial search exceeded the limit it holds |
| `Chemistry` | An underlying Kekule perception, matching, or editing operation failed |

OpenFF parameterization keeps the `ChemistryError`, and through it the
`NaglError`, as the source of its own failure.

## Lookup and normalization semantics

Private copies come from `kekule::perception::prepare`, with RDKit-compatible
neutral valence-five nitrogen and phosphorus cleanup that preserves the total
charge, and radicals refused; OpenFF parameterization prepares the same copy.
NAGL then uses its own
pinned normalization, resonance averaging, and selected SSSR ring features.
This is not a general RDKit sanitization port.

Lookup selects an entry when the prepared input is exactly that entry's
molecule (elements, connectivity, formal charges, bond orders and stereo;
isotopes ignored), then maps it with bounded graph matching, relaxing formal
charge/bond order and finally stereo as upstream does. Upstream instead keys
the table by fixed-H InChI, which also merges some other bond-order and
charge-placement forms of an entry's molecule; those forms use inference here.
For Ash, whose entries have at most three heavy atoms, upstream's own lookup
was observed for 484,369 valid forms of the entries' constitutions. Every
native hit selects upstream's entry, apart from six inputs whose molecule two
entries share with identical charges and two S#N+ species upstream cannot
identify. Upstream hits not written as their entry, mostly with formal charges
of magnitude 2-6, use inference here. It retains the table's small
asymmetries rather than averaging equivalent atoms. Results receive the
toolkit's uniform total-charge correction. `NaglCharges::source()` says
whether the lookup table or inference supplied the charges, and
`NaglCharges::model()` names the model; `NaglCharges::origin()` holds both.

## Model data and native dependencies

Inference is Rust CPU code. Bundle loading, feature configuration, GraphSAGE
evaluation, and charge assignment are separate internal modules with one public
`NaglModel` type. No Python, PyTorch, RDKit, network access or pickle loading
occurs in the Rust runtime. Direct `.pt` import is not implemented.

`NaglModel::ash()` loads the Ash model (`openff-gnn-am1bcc-1.0.0`) bundled in the
`kekule-openff-ash` crate, which the default `ash` feature enables. The bundle was
exported from the checksum-pinned checkpoint with the exporter below; re-exporting
reproduces it byte for byte. It stores the unchanged float32 weights as zlib-compressed
byte planes, which keeps the crate within the crates.io size limit, and decoding is
validated exactly like a bundle loaded from files. The weights are CC BY 4.0; see
that crate's `ATTRIBUTION.md`. Disable the `ash` feature to load models only from files.

`NaglModel::load(directory)` loads a schema-2 bundle: `model.json` and
little-endian float32 `weights.bin`. The manifest declares original checkpoint
identity, weights checksum, complete tensor layout, NAGL configuration, chemical
domain, optional lookup tables and preparation profile.

| Configuration | Supported subset |
| --- | --- |
| Preparation | `openff-nagl-0.6.1`: existing normalization, resonance and SSSR semantics |
| NAGL config | Version `0.1`, no bond features, exactly one charge readout |
| Atom features | Element and connectivity one-hot categories in declared order; average formal charge; ring sizes 3–6 |
| Categories | Unique canonical element symbols; unique connectivity values in 0–6; missing input categories fail |
| Convolution | SAGEConv with mean aggregation, 1–16 layers, widths 1–2048 |
| Activations | ReLU, sigmoid, identity |
| Readout | Atom pooling, 0–16 hidden layers, widths 1–2048, regularized charge equilibration with three outputs |
| Dropout | Training probability 0–1 accepted; always disabled during evaluation |
| Lookup | Zero or one table matching the readout name; duplicate keys rejected; map/charge correspondence checked on a hit |

Feature lists may contain up to 64 entries and produce up to 256 columns. The
loader caps metadata at 64 MiB and weights at 256 MiB, including file-growth
checks. It validates tensor shapes, offsets, complete nonoverlapping storage,
finite weights and checksums. Unknown fields, schemas, profiles, features or
operations fail explicitly. An empty domain element list means unrestricted
elements at the domain-check stage; feature categories still must cover inputs.

Export a bundle in the reference environment (output must be new); with no
`--checkpoint`, this exports the Ash bundle that `kekule-openff-ash` ships, and
`package_ash.py` converts such an export into that crate's data:

```text
micromamba run -p target/openff-reference python tools/openff/export_model.py target/ash-bundle
python tools/openff/package_ash.py target/ash-bundle crates/kekule-openff-ash/data
cargo run -p kekule-mm --release --example parameterize -- CCO --model target/ash-bundle
```

For another trusted checkpoint, supply `--checkpoint PATH` and
`--checkpoint-sha256 SHA256`; optionally supply its `--license PATH`. The
exporter verifies the checkpoint before Python deserialization and records its
configuration. The Rust loader determines whether that configuration is
supported. The default Ash resolver may download its model; custom checkpoint
paths are local. See [model export and provenance](../../tools/openff/README.md).

Bundle checksums detect corruption; the declared original checkpoint hash is
provenance from the exporter, not proof that arbitrary edited bundles reproduce
that checkpoint. Distribute bundles with independently pinned fingerprints and
retain source licenses. The two validation bundles are externally supplied and
are not checked into Git. Supporting their configuration does not establish
scientific accuracy for arbitrary user-trained weights.

No InChI implementation is linked; the crate is pure Rust and needs no C
toolchain. The crate's own tests check the stored key of the selected entry.
There is no identifier size limit; molecules larger than the largest lookup
entry are never looked up.

## Boundaries and validation

There is no molecule size limit. Normalization, resonance averaging, features,
and inference all scale linearly with the molecule. The remaining bounds stop
only pathological combinatorial searches, and fail rather than silently
truncate:

- Normalization matching per rule: at least 1,000,000 matches, 10,000,000
  search states, and 16,000,000 candidate pairs, growing by 64 matches, 1,000
  states, and 64 pairs per atom.
- Lookup mapping: at least 1,000,000 search states, growing by 1,000 per atom.
- Normalization: as many applications of one rule as the molecule has atoms
  (at least 200, upstream NAGL's fixed limit), which only a cycling rule reaches.
- Resonance averaging, per conjugated fragment: one million transfer-path
  visits and 10,000 stored or queued states, independent of molecule size.

Native regression tests use an unchanged, externally sourced 23-molecule audit
fixture: fixed-H identifiers and all 22 NAGL feature columns. They run by
default against the bundled Ash model:

```text
cargo test -p kekule-nagl
```

The two-model suite checks Ash 1.0.0 (22 features, 13,944 lookup entries) and
OpenFF `0.1.0-rc.2` (21 features, no lookup table) on 33 externally sourced
molecules in both atom orders for each model: all feature columns, forced
inference and assigned charges, input immutability, and rejection of
malformed bundles. Forced-inference tolerance is `1e-6 e`; assigned-charge
tolerance is `5e-5 e`. It needs both exported bundles:

```powershell
$env:KEKULE_OPENFF_MODELS = (Resolve-Path target/openff-models).Path
cargo test --release -p kekule-nagl --lib models -- --include-ignored
```

The original Ash live comparison contains those 23 molecules plus ten
independently retrieved PubChem cases, each in forward and reversed atom
order: **66/66 pass**. The largest forced-inference error was `2.54e-7 e`.
Measured maxima and commands are recorded in the retired [validation report](https://github.com/choutkaj/kekule/blob/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff/VALIDATION.md).

Archived checks of the former native InChI adapter against the 13,944 stored
lookup entries yielded 13,235 identical stored keys. Of 709 disagreements, the current official toolkit
rejects 689 inputs; 19 native identifiers agree with the current toolkit but
differ from the stored key; one input is accepted by the toolkit but rejected
by that adapter and is outside the Ash inference domain. Raw failures are retained
in the archived reports. These are identity checks, not exhaustive charge
remapping or whole-domain validation. Broader molecules, all normalizations and
large-system performance still warrant independent reference coverage.
Charge lookup ignores isotopic masses on a private copy, matching the reference
toolkit while preserving the input graph.

This implements the Ash architecture, not every NAGL architecture. New network
architectures require their own implementations and reference validation.
See [THIRD_PARTY.md](THIRD_PARTY.md) for attribution.
