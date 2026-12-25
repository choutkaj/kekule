"""Select the bond order perception dataset from the Chemical Component Dictionary.

Run through `python benchmarks/bench.py select perception`. The dictionary is
downloaded from the URL in `selection.toml`, or read from the file that
`KEKULE_BENCH_CCD` names when a maintainer already holds the snapshot.
"""
from __future__ import annotations

import gzip
import os
import re
import sys
from pathlib import Path

from kbench.datasets import Record, sha256_bytes
from kbench.selection import pool_hash

STATUS = re.compile(rb"(?m)^_chem_comp\.pdbx_release_status\s+(\S+)")


def blocks(text: bytes) -> list[tuple[str, bytes]]:
    """Each data block's name and bytes: a block starts at a `data_` line
    outside a semicolon text field."""
    starts = []
    in_text_field = False
    offset = 0
    for line in text.splitlines(keepends=True):
        if line.startswith(b";"):
            in_text_field = not in_text_field
        elif not in_text_field and line.startswith(b"data_"):
            starts.append(offset)
        offset += len(line)
    ends = starts[1:] + [len(text)]
    result = []
    for start, end in zip(starts, ends):
        block = text[start:end]
        result.append((block.split(b"\n", 1)[0][5:].strip().decode("ascii"), block))
    return result


def sample(text: bytes, status: str, stride: int) -> tuple[list[str], list[str], bytes]:
    """All block names, the sampled names, and the sampled blocks in name order."""
    released = {}
    names = []
    for name, block in blocks(text):
        names.append(name)
        match = STATUS.search(block)
        if match and match.group(1).decode("ascii") == status:
            released[name] = block
    chosen = sorted(released)[::stride]
    return names, chosen, b"".join(released[name] for name in chosen)


def select(context) -> list[Record]:
    config = context.selection["ccd"]
    url = config["url"]
    local = os.environ.get("KEKULE_BENCH_CCD")
    data = Path(local).read_bytes() if local else context.client.get(url)
    if sha256_bytes(data) != config["sha256"]:
        raise ValueError(
            f"the dictionary has SHA-256 {sha256_bytes(data)}, not the {config['sha256']} that selection.toml "
            f"pins (retrieved {config['retrieved']}); wwPDB rewrites it weekly"
        )
    text = gzip.decompress(data)
    names, chosen, sampled = sample(text, config["status"], int(config["stride"]))
    full = context.stage("ccd/components.cif.gz", data, "mmcif", url)
    curated = context.stage("ccd/components-sample.cif.gz", gzip.compress(sampled, compresslevel=9, mtime=0),
                            "mmcif", url)
    context.lock["strata"]["dictionary"] = {
        "source": "ccd",
        "pool_size": len(names),
        "pool_sha256": pool_hash(names),
        "sha256_uncompressed": sha256_bytes(text),
        "bytes": len(data),
        "retrieved": config["retrieved"],
    }
    context.lock["strata"]["sample"] = {
        "source": "ccd",
        "pool_size": len(chosen),
        "pool_sha256": pool_hash(chosen),
        "sha256_uncompressed": sha256_bytes(sampled),
    }
    print(f"dictionary: {len(names)} blocks; sample: {len(chosen)} components, "
          f"{len(sampled) / 1e6:.1f} MB uncompressed", file=sys.stderr, flush=True)
    return [
        Record("ccd:dictionary", "dictionary", "ccd", "components.cif.gz", (full,)),
        Record("ccd:sample", "sample", "ccd", f"every-{config['stride']}th-released", (curated,)),
    ]
