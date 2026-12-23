# Agent rules

- Before changing an area, read the sections of `SPEC.md` that cover it, and
  keep its object boundaries and invariants intact. Its "Error messages" and
  "Tests" rules apply to every change.
- When you touch a unit test that needs only the public API, move it to the
  integration tests.
- Do not modify `README.md` without the human's consent.
- Do not push feature work directly to `main`; use a short-lived branch based
  on current `main`.
- RDKit, gemmi, Biotite, DSSP and similar tools are benchmark references only,
  never Rust runtime dependencies.
- Benchmark fixtures must be externally supplied. Toy molecules belong only in
  focused unit regressions.
- Do not weaken comparisons, remove asserted fields, widen tolerances, or raise
  known-difference bounds merely to hide a mismatch.

## Checks

Run these before handoff, and report any you skipped:

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings
cargo test --workspace --all-features --locked
```

CI runs the rest on every pull request (`.github/workflows/ci.yml`): feature
combinations, docs, packaging and the Python suites. Run the matching commands
from there when you change crate features, `tools/` or `benchmarks/`.
