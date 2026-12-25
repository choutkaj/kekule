# Scientific benchmark

Measures where Kekule's results differ from established toolkits, on
purpose-built datasets, and keeps every known difference in a checked-in list.
A run passes when every difference is known and no known difference has grown.

| Dataset | Contents | Reference toolkits |
| --- | --- | --- |
| `small` | ~4,800 small molecules: ChEMBL clinical, natural-product, large, isotope, uncommon-element, charged, multi-component, stereo-rich and uniform strata; wwPDB CCD ligands, including metal and cluster components; RDKit's atropisomer and V3000 test inputs; 519 RDKit SMARTS table rows | RDKit |
| `bio` | 200 wwPDB entries across 11 strata: ultra-high-resolution, typical and cryo-EM structures, NMR ensembles, nucleic acids and complexes, glycans, modified residues, cofactors, antibodies, neutron structures | gemmi, Biotite, mkdssp |
| `perception` | The wwPDB Chemical Component Dictionary: every released component with its ideal and model coordinates. See [Bond order perception](#bond-order-perception) | the dictionary itself; RDKit beside it |

`bench.py crystal` checks crystal symmetry on entries the caller supplies,
against cctbx; see [Crystal symmetry](#crystal-symmetry).

Records are chosen only from upstream metadata, never from whether either
toolkit can read them. `datasets/<name>/selection.toml` states the rules,
`selection.lock.json` what they resolved to, `manifest.jsonl` every file with
its upstream URL and SHA-256, and `LICENSES.md` the attributions. The curated
tier (`curated.txt`, `curated/`) is committed; the full tier is a hash-locked
release archive.

## Run

A run needs only Rust and Python's standard library:

```sh
python benchmarks/bench.py run small --tier curated
python benchmarks/bench.py fetch bio && python benchmarks/bench.py run bio --tier full
```

`run` builds the release observer, observes every case with Kekule, compares
with the stored reference observations, triages, and writes `report.md`,
`report.json` and `cases.jsonl` under `target/kekule-bench/reports/`. It exits
non-zero on a new difference, a stale known difference or a bound exceeded.
`--task` selects tasks by glob, `--limit` the first records, `--jobs` the
observer threads. `KEKULE_BENCH_CACHE` moves the data and report caches, which
otherwise live in `target/kekule-bench`.

Reference observations are computed once, by maintainers, in the pinned
environment, and stored: `datasets/<name>/references-curated.jsonl.gz` in git,
the full set inside the dataset's release archive. Regenerate them after
changing a dataset or a reference observer it uses: each file records the
dataset version, a digest of the tier's input files and a fingerprint of the
observer source, and a run refuses a file whose record does not match. Generation takes about two minutes for `small`
and four for `bio`; RDKit's resonance enumeration is capped at a fixed number of steps
(`RESONANCE_WORK_LIMIT`) so that a few porphyrins cannot stall it.

```sh
micromamba create -y -p target/bench-reference -f benchmarks/conda-linux-64.lock   # or conda-win-64.lock
micromamba run -p target/bench-reference python benchmarks/bench.py reference small
micromamba run -p target/bench-reference python benchmarks/bench.py pack small
```

## How a comparison works

`observer/` (the unpublished `kekule-bench` crate) reports what Kekule's public
API computes and `kbench/references/` what the reference computes, as the same
facts `[key..., value]`. Small-molecule atoms are keyed by source position and
mmCIF atoms by `_atom_site.id`, so storage choices never count as differences:
the parse compares elements, isotopes, charges, radicals, total hydrogens, maps,
bonds, components and stereo parity, not how hydrogens are stored. Molfile and
SDF writers are checked by Kekule reading its own output back against the
reference's reading of the original, coordinates included; SMILES round trips,
which reorder atoms, are pinned by the invariant suite. Tasks that
build on the parse are *blocked* when the parse already differs in what they
depend on, so one cause is counted once. `kbench/tasks.py` is the only routing
table.

Each difference becomes a signature `path|context|transition`, for example
`atom.hydrogens|N|ar|1→0`. Context comes from the reference's view of the
input, so it does not move when Kekule changes. Numeric tolerances live in one
table in `kbench/compare.py`, each half the printed precision of the compared
value; values are never rounded.

## Triage

`known-differences.toml` lists every accepted difference with a verdict
(`kekule-bug`, `kekule-gap`, `reference-limitation`, `intended-policy`), a
reason, example records and per-tier bounds. When a run reports a new
signature, either fix Kekule, or add an entry that explains it, with the
smallest example records. When an entry's count falls, rerun with
`--update-known` to lower its bound; bounds never rise. A stale entry, whose
examples no longer show the difference, is deleted. Never widen a tolerance or
drop a compared field to make a run pass.

## Datasets

`bench.py fetch` downloads and verifies the full-tier archives. Maintainers
change a dataset by editing `selection.toml`, bumping its version and running
`bench.py select <name>` (which contacts the upstream databases),
`bench.py reference <name>` and `bench.py pack <name>`, then uploading the
archive to the release named in `selection.lock.json`. ChEMBL records are CC BY-SA: never copy them into
`crates/*/tests/fixtures`.

## Bond order perception

`bench.py perception` measures `kekule::bond_orders`, which assigns bond
orders, formal charges and hydrogen counts from coordinates, against the
chemistry the Chemical Component Dictionary states for the same atoms. Its
reference is the dictionary, not a toolkit; RDKit's
`rdDetermineBonds.DetermineBondOrders` is scored beside Kekule by the same
comparison.

```sh
python benchmarks/bench.py perception --tier curated
python benchmarks/bench.py perception --ccd components.cif.gz
```

The curated tier is the committed sample
`datasets/perception/curated/ccd/components-sample.cif.gz`: every 125th
released component by sorted identifier, as whole data blocks. The full tier
is a `components.cif` or `components.cif.gz` from
<https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz>, which you
supply with `--ccd`. It is not yet a release archive, so `bench.py fetch`
does not download it. wwPDB rewrites that file weekly. `selection.toml` and
`manifest.jsonl` record the SHA-256 of the snapshot the full-tier bounds
were measured on (retrieved 2026-12-25), and each report records the SHA-256
of the file it read and whether it is that snapshot. `--mode` runs one mode,
`--jobs` sets the observer threads, and `--observations` compares a stored
`observations.jsonl` again without observing.

### What is compared

The observer (`observer/src/perception.rs`) reads the dictionary with
Kekule's mmCIF parser, one data block at a time. It compares every component
whose `_chem_comp.pdbx_release_status` is `REL` and that has at least two
heavy atoms and one bond. For each it builds the dictionary's atoms and
connectivity with every bond single, every charge zero and no implicit
hydrogens, and calls `kekule::bond_orders::assign_bond_orders` in six modes:

| Mode | Coordinates | Hydrogen atoms | Options |
| --- | --- | --- | --- |
| `ideal+H`, `model+H` | ideal, model | kept | default |
| `ideal-H`, `model-H` | ideal, model | removed | default |
| `ideal-H+q`, `model-H+q` | ideal, model | removed | the total charge is stated |

The default options leave the reading of the hydrogens to Kekule
(`HydrogenCompleteness::Auto`); the report counts how each mode's inputs were
read. A mode is skipped for a component that lacks a coordinate of an atom
the mode keeps. Deuterium and tritium are hydrogen.

Two things in the input and in the dictionary's side are not the dictionary
verbatim:

- A bond between a metal and a non-metal is given to Kekule as coordination
  (`BondOrder::Dative`), as Kekule's readers represent it, not as a single
  bond. Kekule assigns nothing at a metal.
- The dictionary draws most metal bonds as covalent bonds from a neutral
  donor. The comparison reads them as ionic: a donor whose drawn valence
  counts bonds to metals is the anion that gives the pair, so an oxygen with
  one bond to carbon and one to iron is compared as O(-). The charge stated in
  the `+q` modes is the sum of these charges over the atoms that are not
  metals. RDKit is given the dictionary's own net charge.

Components fall into three classes. `metal` has a metal atom
(`Element::is_metal`). `dictionary-valence` has no metal, and the
dictionary's own orders and charges give some atom a valence that Kekule's
valence model does not allow, so no assignment can match. Every other
component is `organic`.

### Equivalence tiers

An assignment reaches the strictest tier whose rule holds. Each tier contains
the previous one, and the report's percentages are cumulative. Charges,
hydrogen counts and bond orders are compared on atoms that are not metals; a
hydrogen count is the atom's hydrogen neighbours plus its implicit hydrogens.

- `exact`: every bond order and every formal charge is equal.
- `kekule`: every heavy atom has the same formal charge and hydrogen count;
  only the placement of double bonds differs.
- `kekule-symmetric`: the same up to a graph symmetry: the sorted
  Weisfeiler-Leman colours of the heavy-atom graph under the labels (element,
  hydrogen count, charge) are equal.
- `resonance`: every heavy atom has the same hydrogen count, the net charge
  is equal, and no atom is unresolved: two Lewis structures of one species.
- `resonance-symmetric`: the same up to a graph symmetry, under the labels
  (element, hydrogen count), with an equal net charge.
- `tautomer`: hydrogen counts are equal on atoms other than N, O, S, Se and
  P, up to a graph symmetry; the hydrogens on those atoms may sit elsewhere
  but their sum is equal; the net charge is equal.
- `protonation`: as `tautomer`, but only the sum of the hydrogens on N, O, S,
  Se and P minus the net charge is equal.

Colours are refined to their fixed point, on the dictionary's and the
assigned labels together, so equal colours are never a hash collision. Above
`exact`, an assignment with an unresolved atom reaches no tier.

The pass tier is `resonance-symmetric` in every mode. Without hydrogens and
without a stated charge the coordinates cannot tell a tautomer or a
protonation state from another, so for `ideal-H` and `model-H` read the
`protonation` column beside it. The report also counts, within `resonance`,
the assignments with a larger sum of absolute formal charges than the
dictionary's. Within the pass tier it counts those in which an atom with the
dictionary's charge and hydrogen count has a larger sum of bond orders, as a
thiophene sulfur drawn with two double bonds: such an assignment has equal
charges and hydrogens, so the tiers pass it as a Kekulé structure. The
report splits the model modes by coordinate quality: the root
mean square difference of the model and ideal lengths of the bonds between
heavy atoms, in buckets below 0.02, 0.04 and 0.08 Å and from 0.08 Å.

### Known differences

Every assignment below the pass tier is a failing case with a failure class:
`tautomer` or `protonation` (the tier it does reach), `unresolved` (an atom
Kekule could not give a valence), `search-limit`, `error`, or `other`.
`perception-known-differences.toml` holds one entry per mode and class or
failure class, in the format of `known-differences.toml`: the task is
`perception.<mode>` and the signature is `class|failure`. Each entry has a
verdict, a reason, example components and a bound for the curated tier and
for the pinned snapshot. A run exits non-zero on a failing case no entry
matches, on a count above its bound, and on a stale entry.
`--update-known` lowers bounds to the counts of the run and never raises
them.

### RDKit

`bench.py reference perception` stores RDKit's assignments for `ideal+H` and
`model+H`, in the pinned environment. RDKit gets the dictionary's
connectivity, every hydrogen atom and the dictionary's net charge, which
`DetermineBondOrders` requires; Kekule is not told the charge in those modes.
The modes without hydrogens are n/a for RDKit. Each assignment runs in a
worker process under a time limit (`--timeout`, 10 s by default). A timeout
or an exception is stored as a failure and counts against RDKit at every
tier; it is never skipped. The stored file records the RDKit version, the
input digest and the options, and also each assignment's time, so its bytes
differ from run to run.

```sh
micromamba run -p target/bench-reference python benchmarks/bench.py reference perception
micromamba run -p target/bench-reference python benchmarks/bench.py reference perception --ccd components.cif.gz
```

The first command writes `datasets/perception/references-curated.jsonl.gz`,
which is committed. The second writes the full snapshot's file into the
cache, where a full run finds it; `--sample N` computes one component in `N`,
chosen by a hash of the identifier, and the report then compares Kekule and
RDKit on those components. Regenerate both after changing
`kbench/references/perception.py` or the sample.

To change the sample, edit `datasets/perception/selection.toml`, bump its
version and run `bench.py select perception`, which downloads the dictionary,
or reads the file that `KEKULE_BENCH_CCD` names.

## Crystal symmetry

`bench.py crystal` measures `kekule::crystal` and the crystal that PDB and
mmCIF interpretation reads, on wwPDB entries the caller supplies as files or
as a list of files. Nothing is bundled, and no dataset is pinned: any set of
entries does.

```sh
python benchmarks/bench.py crystal 1ert.cif 1k4c.pdb
python benchmarks/bench.py crystal --list entries.txt --references references.jsonl
```

The observer (`observer/src/crystal.rs`, `kekule-observe crystal`) reads
each entry and writes its crystal, its links to symmetry mates with their
atoms, copies, distance and the distance the record states, the symmetry
mates within `--distance` (4 Å) of the model on each thread count of
`--threads` (`1,2,12`) with a digest of the result, and the pairs of heavy
atoms of different copies nearer than 2.2 Å. `kbench/crystal.py` judges
every entry by itself. An entry fails when:

- it is not read (`read error`);
- it states a space group and no crystal is read (`space group unread`);
- a link to a symmetry mate is not placed (`link unplaced`), or is placed
  more than 0.01 Å from the distance its record states (`link distance`);
- the mates differ between thread counts (`threads differ`).

Close pairs fail nothing, because they are the entry's own. Each is classed
by what explains it: a stated link, an atom of partial occupancy, or an atom
beside its own image at a symmetry element. The report lists the
unexplained ones.

### cctbx

With `--references`, each crystal is also compared with cctbx: the space
group's number, its operations as a set, the number of pairs of a model atom
and an atom of another copy within the distance, over all atoms and over
heavy atoms, and the shortest heavy-atom distance to 10⁻⁶ Å. A crystal
without a reference fails as `reference missing`.

`kbench/references/crystal.py` writes the references from the observer's
lines, so that cctbx counts over the atoms Kekule read. It needs `cctbx-base`,
which `environment.yml` does not hold:

```sh
micromamba create -p target/crystal-reference -c conda-forge python=3.12 cctbx-base
cargo build --release -p kekule-bench
target/release/kekule-observe crystal --sites --list entries.txt > observations.jsonl
micromamba run -p target/crystal-reference python -m kbench.references.crystal observations.jsonl > references.jsonl
python benchmarks/bench.py crystal --observations observations.jsonl --references references.jsonl
```

Run the reference module from `benchmarks/`. cctbx is used as a program:
`iotbx.pdb` reads each entry's cell and space group, `sgtbx` gives the
operations, and `crystal.pair_asu_table` finds the pairs. Two of its
settings are chosen so that it counts what Kekule counts, and the module
states both: cctbx moves a site within 0.5 Å of a special position onto it
before it measures, and its table holds pairs up to a millionth beyond the
distance. [Crystal symmetry](../docs/crystal-symmetry.md) gives the
measured agreement, and what cctbx's defaults change.
