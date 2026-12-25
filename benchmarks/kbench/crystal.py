"""Crystal symmetry and symmetry mates of wwPDB entries, checked three ways.

Needs only the standard library and the Kekule observer. The observer
(`kekule-observe crystal`) reads each entry, the crystal its provenance
holds and the symmetry mates within a distance of the model. This module
judges each entry by itself:

- the space group the entry states is read;
- every link to a symmetry mate is placed, at the distance the entry states;
- the mates are the same on every thread count;
- no heavy atom of another copy is nearer than `CLOSE` to one of the model,
  except where the entry says why: a stated link, an atom of partial
  occupancy, or an atom beside its own image at a symmetry element. The rest
  are listed, each once though it is found from both of its atoms, and never
  failed: they are the entry's own.

and, where stored references of cctbx are given
(`kbench.references.crystal`), against them: the space group's number, its
operations as a set, and the number of pairs of a model atom and an atom of
another copy within the distance, for all atoms and for heavy atoms, with the
shortest heavy-atom distance.

The entries are the caller's: files or a list of files in PDB or mmCIF
format. Nothing is bundled.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

from .datasets import DatasetError, cache_root
from .perception import observer_binary, progress

# How far the distance of a placed link may be from the stated one, in
# ångström: PDB states it to two decimals and coordinates to three.
LINK_TOLERANCE = 0.01
# How far the shortest distances of Kekule and the reference may differ.
DISTANCE_TOLERANCE = 1.0e-6
# The heavy-atom distance under which the observer lists a pair, in ångström.
CLOSE = 2.2

FAILURES = (
    "read error",
    "space group unread",
    "link unplaced",
    "link distance",
    "threads differ",
    "reference missing",
    "space group number",
    "operations",
    "pairs",
    "heavy pairs",
    "closest",
)
CLOSE_CLASSES = ("link", "partial occupancy", "own image", "unexplained")


def close_class(pair: dict, links: list[dict]) -> str:
    """Why two heavy atoms of different copies are nearer than `CLOSE`."""
    atoms = {pair["atom"], pair["mate"]}
    for link in links:
        if set(link.get("atoms") or ()) == atoms and abs(link["distance"] - pair["distance"]) <= LINK_TOLERANCE:
            return "link"
    if min(pair["occupancies"]) < 1.0:
        return "partial occupancy"
    if pair["atom"] == pair["mate"]:
        return "own image"
    return "unexplained"


def judge(observation: dict, reference: dict | None = None, compare: bool = False) -> dict:
    """One entry's verdict: its kind, its failures, and its close pairs by class."""
    verdict = {"path": observation["path"], "kind": "crystal", "failures": [], "close": {}}
    failures = verdict["failures"]
    if observation["status"] != "ok":
        verdict["kind"] = "error"
        verdict["message"] = observation.get("message") or observation["status"]
        failures.append("read error")
        return verdict
    for link in observation["unplaced_links"]:
        failures.append("link unplaced")
    for link in observation["links"]:
        stated = link.get("stated")
        if stated is not None and abs(link["distance"] - stated) > LINK_TOLERANCE:
            failures.append("link distance")
    crystal = observation.get("crystal")
    if not crystal:
        verdict["kind"] = "no crystal"
        if observation.get("stated_space_group"):
            failures.append("space group unread")
        return verdict
    if len({run["digest"] for run in observation["runs"]}) > 1:
        failures.append("threads differ")
    mates = observation["mates"]
    for pair in mates["close"]:
        name = close_class(pair, observation["links"])
        verdict["close"][name] = verdict["close"].get(name, 0) + 1
    if not compare:
        return verdict
    if not reference or reference.get("status") != "ok" or "pairs" not in reference:
        failures.append("reference missing")
        return verdict
    if reference["number"] != crystal["number"]:
        failures.append("space group number")
    if not reference["same_operations"] or reference["order"] != len(crystal["operations"]):
        failures.append("operations")
    if reference["pairs"] != mates["pairs"]:
        failures.append("pairs")
    if reference["heavy_pairs"] != mates["heavy_pairs"]:
        failures.append("heavy pairs")
    ours, theirs = mates["closest"], reference["closest"]
    if (ours is None) != (theirs is None) or (ours is not None and abs(ours - theirs) > DISTANCE_TOLERANCE):
        failures.append("closest")
    return verdict


def summarize(observations: list[dict], references: dict[str, dict] | None = None) -> dict:
    """Counts over the entries, the failing entries, and the unexplained close pairs."""
    compare = references is not None
    kinds: Counter = Counter()
    failures: Counter = Counter()
    close: Counter = Counter()
    settings: Counter = Counter()
    issues: Counter = Counter()
    failing, unexplained, slowest = [], [], []
    totals = Counter()
    for observation in observations:
        reference = (references or {}).get(observation["path"])
        verdict = judge(observation, reference, compare)
        kinds[verdict["kind"]] += 1
        for failure in sorted(set(verdict["failures"])):
            failures[failure] += 1
        if verdict["failures"]:
            failing.append({"path": observation["path"], "failures": verdict["failures"],
                            "message": verdict.get("message")})
        if observation["status"] != "ok":
            continue
        totals["links"] += len(observation["links"])
        totals["links_with_stated_distance"] += sum(
            1 for link in observation["links"] if link.get("stated") is not None)
        for issue in observation["issues"]:
            issues[issue.split(".")[0]] += 1
        crystal = observation.get("crystal")
        if not crystal:
            continue
        close.update(verdict["close"])
        settings[crystal["name"] or "unnamed"] += 1
        mates = observation["mates"]
        totals["pairs"] += mates["pairs"]
        totals["mate_atoms"] += mates["atoms"]
        totals["special_position_atoms"] += len(mates["special"])
        totals["entries_with_special_positions"] += bool(mates["special"])
        totals["entries_with_close_pairs"] += bool(mates["close"])
        if compare and reference and reference.get("status") == "ok" and "pairs" in reference:
            totals["compared"] += 1
            totals["agreeing"] += not any(
                failure in verdict["failures"]
                for failure in ("space group number", "operations", "pairs", "heavy pairs", "closest"))
        # A pair is found from both of its atoms; it is listed once.
        seen = set()
        for pair in mates["close"]:
            key = (frozenset((pair["atom"], pair["mate"])), round(pair["distance"], 6))
            if close_class(pair, observation["links"]) == "unexplained" and key not in seen:
                seen.add(key)
                unexplained.append({"path": observation["path"], **pair})
        slowest.append({
            "path": observation["path"], "atoms": observation["atoms"], "mate_atoms": mates["atoms"],
            "seconds": {str(run["threads"]): run["seconds"] for run in observation["runs"]},
        })
    slowest.sort(key=lambda entry: -max(entry["seconds"].values(), default=0.0))
    unexplained.sort(key=lambda pair: pair["distance"])
    return {
        "entries": len(observations), "kinds": dict(kinds), "failures": dict(failures),
        "failed": len(failing), "failing": failing, "settings": dict(settings.most_common()),
        "issues": dict(issues.most_common()), "totals": dict(totals), "close": dict(close),
        "unexplained": unexplained, "slowest": slowest[:10], "compared": compare,
    }


def name(path: str) -> str:
    return Path(path).name


def markdown(summary: dict) -> str:
    kinds, totals = summary["kinds"], summary["totals"]
    lines = [
        "# Crystal symmetry", "",
        f"{summary['entries']} entries: {kinds.get('crystal', 0)} with a crystal, "
        f"{kinds.get('no crystal', 0)} without, {kinds.get('error', 0)} not read.", "",
        "| Check | Entries failing |", "| --- | ---: |",
    ]
    for failure in FAILURES:
        if failure in summary["failures"] or (failure in FAILURES[:5]):
            lines.append(f"| {failure} | {summary['failures'].get(failure, 0)} |")
    lines += ["", f"Links to symmetry mates: {totals.get('links', 0)} placed, "
                  f"{totals.get('links_with_stated_distance', 0)} with a stated distance."]
    if summary["compared"]:
        lines += ["", f"Against the reference: {totals.get('agreeing', 0)} of {totals.get('compared', 0)} "
                      f"crystals agree in space group, operations, pair counts and shortest distance; "
                      f"{totals.get('pairs', 0)} pairs in all."]
    lines += ["", f"Mate atoms: {totals.get('mate_atoms', 0)}. Atoms on special positions: "
                  f"{totals.get('special_position_atoms', 0)} in "
                  f"{totals.get('entries_with_special_positions', 0)} entries.", "",
              f"Heavy-atom pairs of different copies under {CLOSE} Å, in "
              f"{totals.get('entries_with_close_pairs', 0)} entries:", "",
              "| Class | Pairs |", "| --- | ---: |"]
    lines += [f"| {kind} | {summary['close'].get(kind, 0)} |" for kind in CLOSE_CLASSES]
    if summary["unexplained"]:
        lines += ["", "Shortest unexplained pairs:", "", "| Entry | Atom | Mate | Copy | Å |",
                  "| --- | --- | --- | --- | ---: |"]
        lines += [f"| {name(pair['path'])} | {pair['atom']} | {pair['mate']} | {pair['copy']} | "
                  f"{pair['distance']:.3f} |" for pair in summary["unexplained"][:20]]
    if summary["failing"]:
        lines += ["", "Failing entries:", ""]
        lines += [f"- {name(entry['path'])}: {', '.join(sorted(set(entry['failures'])))}"
                  + (f" ({entry['message']})" if entry.get("message") else "")
                  for entry in summary["failing"]]
    lines += ["", "Space group settings: "
              + ", ".join(f"{setting} ({count})" for setting, count in summary["settings"].items()) + "."]
    if summary["issues"]:
        lines += ["", "Crystal issues:", ""]
        lines += [f"- {count} × {issue}." for issue, count in summary["issues"].items()]
    if summary["slowest"]:
        lines += ["", "Slowest searches (seconds by threads):", "", "| Entry | Atoms | Mate atoms | Seconds |",
                  "| --- | ---: | ---: | --- |"]
        lines += [f"| {name(entry['path'])} | {entry['atoms']} | {entry['mate_atoms']} | "
                  + ", ".join(f"{threads}: {seconds:.4f}" for threads, seconds in entry["seconds"].items())
                  + " |" for entry in summary["slowest"]]
    return "\n".join(lines) + "\n"


def read_lines(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as handle:
        return [json.loads(line) for line in handle if line.strip()]


def read_references(path: Path) -> tuple[dict[str, dict], str]:
    references, tool = {}, "unknown"
    for value in read_lines(path):
        if "tool" in value:
            tool = value["tool"]
        else:
            references[value["path"]] = value
    return references, tool


def entry_paths(entries: list[str], listed: str | None) -> list[str]:
    paths = list(entries)
    if listed:
        with open(listed, encoding="utf-8") as handle:
            paths += [line.strip() for line in handle if line.strip()]
    if not paths:
        raise DatasetError("give entries or --list FILE: PDB or mmCIF files of wwPDB entries")
    missing = [path for path in paths if not Path(path).is_file()]
    if missing:
        raise DatasetError(f"no such entry file: {missing[0]}")
    return paths


def run(entries: list[str], listed: str | None, distance: float, threads: str, references: str | None,
        build: bool = True, observations: str | None = None) -> int:
    started = time.time()
    out = cache_root() / "reports" / f"crystal-{time.strftime('%Y%m%d-%H%M%S')}"
    out.mkdir(parents=True, exist_ok=True)
    if observations:
        # Development: the caller vouches that these lines came from these entries.
        lines = Path(observations)
    else:
        paths = entry_paths(entries, listed)
        lines = out / "observations.jsonl"
        (out / "entries.list").write_text("\n".join(paths) + "\n", encoding="utf-8", newline="\n")
        binary = observer_binary(build)
        progress(started, f"observing {len(paths)} entries")
        with open(lines, "wb") as handle:
            subprocess.run([str(binary), "crystal", "--sites", "--distance", str(distance), "--threads", threads,
                            "--list", str(out / "entries.list")], stdout=handle, check=True)
        progress(started, "observed")
    stored, tool = read_references(Path(references)) if references else (None, None)
    summary = summarize(read_lines(lines), stored)
    summary.update({"seconds": round(time.time() - started, 1), "reference_tool": tool,
                    "observations": str(lines)})
    (out / "report.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (out / "report.md").write_text(markdown(summary), encoding="utf-8", newline="\n")
    print(out / "report.md", file=sys.stderr)
    return 1 if summary["failed"] else 0
