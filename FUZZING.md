# Fuzzing

Fuzz targets live in the standalone `fuzz/` package so fuzz-only dependencies
do not enter the runtime workspace graph.

List the registered targets and run a bounded campaign from the repository root:

```bash
cargo install cargo-fuzz --version 0.13.2 --locked
cargo +nightly fuzz list
cargo +nightly fuzz run <target> -- -runs=256 -max_len=4096 -seed=1
```

The input-parser targets are `mol_v2000`, `mol_v3000`, `sdf_v2000`, `smiles`,
`mmcif`, `pdb`, and `xyz`; `pdb` also writes every interpreted model the
writer accepts and checks that it reads back with the same atoms, and `xyz`
checks that every interpreted frame keeps its atoms and has one topology bond
per reported inferred bond. The trajectory targets are `trajectory_detection`,
`trajectory_xyz`, `trajectory_dcd`, `trajectory_trr`, `trajectory_xtc`, and
`trajectory_index`. `trajectory_index` decodes untrusted frame indexes, each
accepted one re-encoding to the same bytes, and opens a fixture of every
format through checksummed indexes with fuzzed offsets, each with the step
and time of a frame of the file: every frame read through one must be a frame
of the file. Its seeds are the version 3 indexes of those fixtures.
`native` decodes Kekule's native binary format under small resource limits;
every successfully decoded object, of any readable version, must encode in the
current version, decode again, and re-encode to the same bytes. Its seeds,
`<generation>_<fixture>.kekule`, are the files of every fixture generation
(`crates/kekule/tests/fixtures/native/`); recording the newest generation's
files writes its seeds too.
`component_dictionary` opens component dictionary files whose checksums it
corrects first, so that changed bytes reach the decoder; every entry that
reads must write and read back as the same. Its seed holds the entries of
`crates/kekule/tests/fixtures/components/`, two to a file.
`frame_table` reads frame tables; every accepted table must write under its
own header and read back to the same steps and cells. Its seeds hold a
header with a sampling record, periodic columns, a pending tail, NUL blocks,
and missing and escaped text.
`select` parses selection-language text; every accepted expression must print
canonical text that parses back to an equal expression and prints the same,
and every error must carry a span within the input.
`smarts` checks query parsing; `smarts_match` compares complete collection and
streaming match results under shared resource bounds. `resonance` enumerates
resonance contributors of small parsed SMILES molecules under structure and
work bounds, and checks that every contributor keeps the source's atoms and
bonds.

The SMILES target requires every successful plain write to parse and interpret.
For perceivable molecules with at most 32 atoms and 48 bonds, it also checks
plain/isomeric/canonical output composition (including isotope, charge, radical,
map and hydrogen counts), canonical identity, and canonical fixed points.
Unsupported writes remain valid errors; failures after a successful write are
assertions. The same checks run in deterministic Rust regressions, including
deliberately corrupted outputs that must be detected. Larger inputs retain the
parser/plain-writer path; this is a fuzz search bound, not a public API limit.
Hosted SMILES campaigns also copy the eight externally supplied PubChem SMILES
from `crates/kekule/tests/fixtures/corpus/smoke/data/pubchem_smiles/` into the
seed directory. Their source identities and hashes remain in
`crates/kekule/tests/fixtures/corpus/smoke/sources.lock.json`; no test fixtures
or expected outputs are changed.

Longer manual campaigns can omit `-runs` and raise `-max_len`. Seed inputs are
committed under `fuzz/corpus/<target>/`. Crashing inputs are written under
ignored `fuzz/artifacts/`; preserve and add any reproducer as a focused
regression test before fixing it.

The manual bounded-fuzzing workflow runs one selected target for five minutes
and uploads crash artifacts on failure. CI runs on pull requests and main, as
well as manual dispatch, with a 256-input smoke campaign for every target reported by
`cargo +nightly fuzz list`. Download an artifact before the workflow retention
period expires, reproduce it locally with `cargo +nightly fuzz run <target>
<artifact>`, and commit a minimized input only when its redistribution terms
permit it. Never commit inputs containing secrets, private structures, or
unreviewed third-party data.

Fuzzing demonstrates the explored executions, not parser correctness or
unbounded-input safety. The targets cap generated input length; the public
Molfile, SDF, SMILES, mmCIF, PDB, and trajectory readers also enforce their
documented runtime limits.
