# kekule-traj

`kekule-traj` reads and writes molecular-dynamics trajectories of a fixed
[`kekule`](https://crates.io/crates/kekule) topology: pure-Rust XYZ, DCD, TRR
and XTC codecs, streaming readers that refill one reused `Geometry` frame by
frame, and writers that take structure views. An `IndexedTrajectory` verifies
and indexes a file for random access from any thread, follows a file that
grows by appending, and loads chosen frames into a `StructureSet`. A
`TrajectoryFileFingerprint` identifies a file's content for hosts that store
it. `kekule_traj::periodic` unwraps molecules through time; making them whole
and imaging them is `kekule::structure::periodic`.

## Installation

```sh
cargo add kekule-traj
```

Licensed under MIT or Apache-2.0.
