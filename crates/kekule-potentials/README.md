# kekule-potentials

`kekule-potentials` defines the energy and gradient contract for topology-bound [`kekule`](https://crates.io/crates/kekule) structural views, and minimizes any potential with L-BFGS. A `Potential` names its energy components with open keys, so potentials in other crates fit in beside the built-in ones; `Sum` adds potentials of one topology, and a caller-owned `Workspace` keeps buffers across repeated evaluations. Classical force fields evaluate through [`kekule-mm`](https://crates.io/crates/kekule-mm), which `kekule-openff` and `kekule-uff` parameterizations lower to.

## Installation

```sh
cargo add kekule-potentials
```

Licensed under MIT or Apache-2.0.
