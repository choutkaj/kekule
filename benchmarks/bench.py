#!/usr/bin/env python3
"""Kekule scientific benchmark.

Comparison (standard library and the Kekule observer only):
  run DATASET --tier T     observe with Kekule, compare with stored references, triage
  perception --ccd FILE    bond orders from coordinates over a Chemical Component
                           Dictionary (`--tier curated` for the committed sample)
  crystal ENTRY...         space groups, symmetry mates and links to them over
                           PDB or mmCIF entries (`--references` for cctbx's counts)
Datasets:
  fetch [DATASET]          download and verify the published snapshot archives
  verify DATASET --tier T  check every file of a tier against the manifest
Maintainers only (in the environment from environment.yml):
  select DATASET           resolve selection.toml against upstream databases
  reference DATASET        compute and store every reference observation once
                           (`reference perception [--ccd FILE]` for RDKit's assignments)
  pack DATASET             build the snapshot archive (inputs and references)
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from kbench import datasets, selection  # noqa: E402

RELEASES = "https://github.com/choutkaj/kekule/releases/download"


def dataset_names() -> list[str]:
    return sorted(path.parent.name for path in datasets.DATASETS.glob("*/selection.toml"))


def command_select(arguments) -> None:
    records = selection.run(arguments.dataset)
    counts: dict[str, int] = {}
    for record in records:
        counts[record.stratum] = counts.get(record.stratum, 0) + 1
    print(json.dumps(counts, indent=2))


def command_pack(arguments) -> None:
    dataset = datasets.Dataset(arguments.dataset)
    tag = f"benchmark-data-{dataset.name}-v{dataset.version}"
    name = f"kekule-bench-{dataset.name}-v{dataset.version}.tar.xz"
    staging = datasets.cache_root() / "staging" / dataset.name / f"v{dataset.version}"
    archive = datasets.cache_root() / "archives" / name
    extras = {
        f"NOTICES/{notice}": (dataset.directory / notice).read_bytes()
        for notice in dataset.selection["dataset"]["notices"]
    }
    references = datasets.cache_root() / "references" / f"{dataset.name}-v{dataset.version}.jsonl.gz"
    if not references.exists():
        raise datasets.DatasetError(f"generate the references first: bench.py reference {dataset.name}")
    extras["references.jsonl.gz"] = references.read_bytes()
    digest = datasets.pack(staging, dataset.records.values(), archive, extras)
    lock_path = dataset.directory / "selection.lock.json"
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    lock["snapshot"] = {
        "name": name,
        "url": f"{RELEASES}/{tag}/{name}",
        "sha256": digest,
        "bytes": archive.stat().st_size,
        "extras": {member: datasets.sha256_bytes(data) for member, data in extras.items()},
    }
    lock_path.write_text(json.dumps(lock, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(f"{archive}\nsha256 {digest}\nupload as release asset of tag {tag}")


def command_reference(arguments) -> None:
    if arguments.dataset == perception_name():
        from kbench import perception

        perception.reference(arguments.ccd, arguments.jobs, arguments.timeout, arguments.sample,
                             build=not arguments.no_build)
        return
    if arguments.ccd or arguments.sample != 1:
        raise datasets.DatasetError("--ccd and --sample apply to the perception dataset")
    from kbench import generate

    generate.generate(arguments.dataset, arguments.jobs)


def perception_name() -> str:
    from kbench import perception

    return perception.DATASET


def command_perception(arguments) -> int:
    from kbench import perception

    tier = arguments.tier or ("full" if arguments.ccd else "curated")
    return perception.run(tier, arguments.ccd, arguments.jobs, build=not arguments.no_build,
                          update_known=arguments.update_known, modes=arguments.mode,
                          observations=arguments.observations)


def command_crystal(arguments) -> int:
    from kbench import crystal

    return crystal.run(arguments.entries, arguments.list, arguments.distance, arguments.threads,
                       arguments.references, build=not arguments.no_build, observations=arguments.observations)


def command_run(arguments) -> int:
    if arguments.dataset == perception_name():
        if arguments.task or arguments.limit:
            raise datasets.DatasetError("the perception dataset takes no --task or --limit; see `bench.py perception`")
        from kbench import perception

        return perception.run(arguments.tier, None, arguments.jobs, build=not arguments.no_build,
                              update_known=arguments.update_known)
    from kbench import run

    return run.run(arguments.dataset, arguments.tier, arguments.task, arguments.jobs, arguments.limit,
                   build=not arguments.no_build, update_known=arguments.update_known)


def command_fetch(arguments) -> None:
    for name in [arguments.dataset] if arguments.dataset else dataset_names():
        dataset = datasets.Dataset(name)
        if not arguments.dataset and "snapshot" not in dataset.lock:
            print(f"{name}: no published snapshot")
            continue
        directory = dataset.files("full")
        print(f"{name}: {directory}")


def command_verify(arguments) -> None:
    dataset = datasets.Dataset(arguments.dataset)
    directory = dataset.files(arguments.tier)
    print(f"{dataset.name} {arguments.tier}: {len(dataset.tier(arguments.tier))} records verified in {directory}")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="observe, compare and triage one dataset tier")
    run.add_argument("dataset", choices=dataset_names())
    run.add_argument("--tier", choices=["curated", "full"], default="curated")
    run.add_argument("--task", action="append", help="task id or glob; repeatable (default: all)")
    run.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="observer and reference workers")
    run.add_argument("--limit", type=int, help="first N records only, for development")
    run.add_argument("--no-build", action="store_true", help="use the existing release observer")
    run.add_argument("--update-known", action="store_true", help="lower known-difference bounds to observed counts")
    run.set_defaults(handler=command_run)
    perception = commands.add_parser("perception", help="bond orders from coordinates over a component dictionary")
    perception.add_argument("--ccd", help="a wwPDB components.cif or components.cif.gz: the full tier")
    perception.add_argument("--tier", choices=["curated", "full"], help="default: full with --ccd, else curated")
    perception.add_argument("--mode", action="append", help="one mode only; repeatable (default: all)")
    perception.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="observer workers")
    perception.add_argument("--no-build", action="store_true", help="use the existing release observer")
    perception.add_argument("--update-known", action="store_true",
                            help="lower known-difference bounds to observed counts")
    perception.add_argument("--observations", help="compare this stored observer output instead of observing")
    perception.set_defaults(handler=command_perception)
    crystal = commands.add_parser("crystal", help="space groups and symmetry mates of PDB or mmCIF entries")
    crystal.add_argument("entries", nargs="*", help="PDB or mmCIF files of wwPDB entries")
    crystal.add_argument("--list", help="a file of entry paths, one per line")
    crystal.add_argument("--distance", type=float, default=4.0, help="the mate distance in ångström")
    crystal.add_argument("--threads", default="1,2,12", help="thread counts whose results must agree")
    crystal.add_argument("--references", help="stored cctbx facts of these entries (kbench.references.crystal)")
    crystal.add_argument("--no-build", action="store_true", help="use the existing release observer")
    crystal.add_argument("--observations", help="judge this stored observer output instead of observing")
    crystal.set_defaults(handler=command_crystal)
    fetch = commands.add_parser("fetch", help="download and verify snapshot archives")
    fetch.add_argument("dataset", nargs="?", choices=dataset_names())
    fetch.set_defaults(handler=command_fetch)
    verify = commands.add_parser("verify", help="verify a tier against its manifest")
    verify.add_argument("dataset", choices=dataset_names())
    verify.add_argument("--tier", choices=["curated", "full"], default="curated")
    verify.set_defaults(handler=command_verify)
    select = commands.add_parser("select", help="maintainers: resolve the selection upstream")
    select.add_argument("dataset", choices=dataset_names())
    select.set_defaults(handler=command_select)
    reference = commands.add_parser("reference", help="maintainers: store the reference observations")
    reference.add_argument("dataset", choices=dataset_names())
    reference.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="reference workers")
    reference.add_argument("--ccd", help="perception: a components.cif[.gz] instead of the committed sample")
    reference.add_argument("--sample", type=int, default=1, help="perception: one component in N of --ccd")
    reference.add_argument("--timeout", type=float, default=10.0, help="perception: seconds per assignment")
    reference.add_argument("--no-build", action="store_true", help="perception: use the existing release observer")
    reference.set_defaults(handler=command_reference)
    pack = commands.add_parser("pack", help="maintainers: build the snapshot archive")
    pack.add_argument("dataset", choices=dataset_names())
    pack.set_defaults(handler=command_pack)
    arguments = parser.parse_args(argv)
    try:
        return arguments.handler(arguments) or 0
    except datasets.DatasetError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
