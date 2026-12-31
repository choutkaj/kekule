# Trajectory fingerprint and frame index

A trajectory fingerprint identifies a trajectory file's content. Hosts store
it, for example in project files, and compare it with the file later. A
frame index caches the scan of a trajectory file. The API lives in
[`kekule_traj::io`](../crates/kekule-traj/src/io/frame_index.rs):
`TrajectoryFileFingerprint` and `TrajectoryFrameIndex`.

## Fingerprint

The fingerprint is at version 1. Before 1.0 ([SPEC](../SPEC.md#stability))
its sampling, its hash, or its encoding may change: the change raises the
version, a stored fingerprint of another version fails to decode, and the
host fingerprints the file again. From 1.0 they never change, so a stored
fingerprint matches the same file forever. The fixture
[`tests/fixtures/traj/fingerprint-v1.tsv`](../crates/kekule-traj/tests/fixtures/traj/fingerprint-v1.tsv)
pins fixed inputs to the bytes of version 1; a new version gets a new
fixture, computed independently of the crate.

### Fields

| Field | Value |
| --- | --- |
| size | The file's size in bytes, `u64`. |
| modification time | Nanoseconds from the Unix epoch, `i128`, negative before it. Absent when the platform reports none. |
| content hash | The hash below, `u64`. |

### Content hash

The hash is 64-bit FNV-1a. Its state starts at `0xcbf29ce484222325`. For
each input byte `b`, the state becomes `(state XOR b) * 0x100000001b3`
modulo 2^64. The hash is the final state.

The input is, in order:

1. The size `n` as 8 bytes, little-endian.
2. The bytes of each sampled range, in this order:
   - When `n <= 262144` (256 KiB): one range, `[0, n)`.
   - Otherwise eighteen ranges: `[0, 65536)`; then for `k = 1` to `16`,
     4096 bytes from `floor(n * k / 17)`, computed exactly in integers;
     then `[n - 65536, n)`.

   The edge ranges overlap interior ones when `n < 1183728`. Overlapping
   bytes are hashed once for each range.

A DCD file's frame counts are not content. When `n >= 8` and the file's
first 8 bytes are a record marker of 84 in either byte order
(`54 00 00 00` or `00 00 00 54`) followed by the ASCII bytes `CORD`, the
bytes at offsets 8 to 11 (`NSET`) and 20 to 23 (`NSTEP`) are hashed as
zeros wherever a range covers them. DCD writers rewrite those fields as they
append frames.

The fingerprint of a file's first `n` bytes, as `prefix_fingerprint` and
`is_prefix_of_path` compute it, is this hash with `n` as the size. The
bytes after the first `n` are not read.

### Encoding

The encoding is 56 bytes, little-endian:

| Offset | Bytes | Field |
| --- | --- | --- |
| 0 | 8 | magic `KEKTRFPR` |
| 8 | 4 | version, `u32` 1 |
| 12 | 2 | reserved, 0 |
| 14 | 1 | 1 when the modification time is present, else 0 |
| 15 | 1 | reserved, 0 |
| 16 | 8 | size, `u64` |
| 24 | 16 | modification time, `i128`; 0 when absent |
| 40 | 8 | content hash, `u64` |
| 48 | 8 | checksum, `u64`: the FNV-1a hash above of bytes 0 to 47 |

The text form is the 56 bytes as 112 lowercase hexadecimal digits, in byte
order. It fits a text file, a file name, or a cache key.

A reader accepts exactly this: 56 bytes, the magic, version 1, a matching
checksum, zero reserved bytes, a presence byte of 0 or 1, and a zero time
when the presence byte is 0. Text must be 112 lowercase hexadecimal digits.
Anything else is an `InvalidIndex` error.

### Comparison

Two fingerprints are equal when all three fields are equal, so a touched
file no longer matches. `same_content` compares the size and the content
hash only, for a moved or copied file. `is_prefix_of_path` checks that a
file begins with the content a fingerprint describes, as a file that grew by
appending does.

The fingerprint detects a replaced, appended, truncated, or rewritten file.
It is not a cryptographic digest: a change to bytes between the samples of
a file over 256 KiB goes unnoticed.

## Frame index

A frame index is a cache of a trajectory file's scan: its format, the start
of each frame, each frame's time and step where the format records them, and
the fingerprint of the bytes it covers. `TrajectoryFrameIndex` documents its
current layout. The layout and its version change whenever the index needs
to; no host keeps an index as data.

`open_indexed_trajectory` takes the cached bytes from
`TrajectoryOpenOptions::frame_index` of its `IndexedOpenOptions::open`. It
uses them when they fit the file and the open options. Otherwise it scans
the file, as it does without them: opening never reports the cache as an
error.
An index does not fit when it has another version, its bytes are damaged,
it belongs to another file, the bytes it covers changed, or it disagrees
with the options, such as a DCD index built under another time policy. The
open report notes `IndexImported` when the index was used and
`IndexVerified` when the file was scanned; after a scan, the host stores the
new index.

A file that grew by appending still fits its index: the reader scans the
appended frames alone. Every frame read through an index is verified, so a
forged index can at most renumber whole, valid frames. A read through an
index fails with `IndexMismatch` when a frame does not lie where the index
says. Then the index passed the fingerprint but not the frame, as a forged
index or a file edited in place outside the sampled bytes does. The host
opens the file again without the index and stores the new one.
