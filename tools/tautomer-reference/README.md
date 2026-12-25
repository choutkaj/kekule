# Tautomer and standardization parity with RDKit

This optional scientific check compares `kekule::tautomers` and
`kekule::standardization` with RDKit's `MolStandardize` on externally supplied
molecules. RDKit is a development reference only, never a Rust runtime
dependency. The comparison is not a routine CI or release gate.

## Reproduction

Install `rdkit==2026.3.3` in a separate Python environment. Supply a text file
with an identifier, a tab and a SMILES on each line.

```text
python -I tools/tautomer-reference/reference.py tautomers INPUT.tsv target/reference.jsonl 4
cargo run -p kekule --release --example tautomer_reference -- tautomers INPUT.tsv target/kekule.jsonl 4
python -I tools/tautomer-reference/compare.py target/reference.jsonl target/kekule.jsonl
```

`standard-forms` in place of `tautomers` compares each standardization step.
`round-trips` in the Rust example has no reference: it reports the tautomers
whose own set or canonical tautomer differs from the input's.

RDKit applies transforms forward only, so the comparison uses
`with_reversible(false)`. Nothing is left out of the counts: molecules one side
cannot read, or on which a limit was reached, have their own lines. A
difference must be explained, not hidden by a looser comparison.
