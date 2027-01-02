# kekule-openff-ash

The OpenFF **Ash** NAGL partial-charge model (`openff-gnn-am1bcc-1.0.0`),
packaged as data for [`kekule-nagl`](https://crates.io/crates/kekule-nagl).
It is the model that OpenFF's Rosemary force field, in
[`kekule-mm`](https://crates.io/crates/kekule-mm), requires.

Use it through `kekule-nagl`, which depends on this crate by default:

```rust,ignore
let model = kekule_nagl::NaglModel::ash()?;
```

Releases up to 0.3.0 were published while the model loader lived in
`kekule-openff`, so their documentation still names
`kekule_openff::NaglModel::ash()`.

The model is licensed under CC BY 4.0; see [ATTRIBUTION.md](ATTRIBUTION.md) for
the source, checksums, and conversion. The Rust code is MIT OR Apache-2.0.
