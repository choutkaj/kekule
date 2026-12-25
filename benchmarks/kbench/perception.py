"""Bond orders perceived from coordinates, against the Chemical Component Dictionary.

Needs only the standard library and the Kekule observer. The observer
(`kekule-observe perception`) reads a dictionary file and reports, per
component, the dictionary's chemistry of its heavy atoms and what
`kekule::bond_orders` assigns in each mode. This module compares the two,
compares stored RDKit assignments (`bench.py reference perception`) the same
way, and applies the known-difference bounds.

An assignment reaches the strictest of these tiers whose rule holds. Each
tier contains the previous one. Charges, hydrogen counts and bond orders are
compared on atoms that are not metals; a metal takes part in graph
symmetries by its element alone.

- `exact`: every bond order and every formal charge is equal.
- `kekule`: every heavy atom has the same formal charge and hydrogen count.
- `kekule-symmetric`: the same up to a graph symmetry.
- `resonance`: every heavy atom has the same hydrogen count, the net charge
  is equal and no atom is unresolved.
- `resonance-symmetric`: the same up to a graph symmetry.
- `tautomer`: hydrogen counts are equal on atoms other than N, O, S, Se and
  P, and summed over those; the net charge is equal.
- `protonation`: as `tautomer`, but only the sum of the hydrogens on N, O,
  S, Se and P minus the net charge is equal.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

from . import known
from .datasets import Dataset, DatasetError, cache_root, sha256_file

ROOT = Path(__file__).resolve().parents[2]
KNOWN = Path(__file__).resolve().parents[1] / "perception-known-differences.toml"
DATASET = "perception"
CURATED_FILE = "ccd/components-sample.cif.gz"
FULL_FILE = "ccd/components.cif.gz"
CURATED_REFERENCES = "references-curated.jsonl.gz"

MODES = ("ideal+H", "ideal-H", "ideal-H+q", "model+H", "model-H", "model-H+q")
# Modes a reference toolkit that needs every hydrogen can be given.
REFERENCE_MODES = ("ideal+H", "model+H")
TIERS = ("exact", "kekule", "kekule-symmetric", "resonance", "resonance-symmetric", "tautomer", "protonation")
PASS_TIER = "resonance-symmetric"
PASS = TIERS.index(PASS_TIER)
# Elements whose hydrogens a tautomer or a protonation state moves.
MOBILE = frozenset({"N", "O", "S", "Se", "P"})
CLASSES = ("organic", "metal", "dictionary-valence")
FAILURES = ("tautomer", "protonation", "unresolved", "search-limit", "error", "other")
BUCKETS = ("<0.02", "<0.04", "<0.08", ">=0.08", "unknown")


# --- Comparison -----------------------------------------------------------

def same_up_to_symmetry(neighbours: list[list[int]], first: list, second: list) -> bool:
    """Whether two labelings of one graph have equal sorted Weisfeiler-Leman
    colours. Both are refined together, to the fixed point, so equal colours
    mean equal labelled neighbourhoods at every depth."""
    table: dict = {}
    a = [table.setdefault(label, len(table)) for label in first]
    b = [table.setdefault(label, len(table)) for label in second]
    if sorted(a) != sorted(b):
        return False
    classes = len(table)
    for _ in range(len(neighbours)):
        table = {}
        a = [table.setdefault((a[i], tuple(sorted(a[j] for j in near))), len(table))
             for i, near in enumerate(neighbours)]
        b = [table.setdefault((b[i], tuple(sorted(b[j] for j in near))), len(table))
             for i, near in enumerate(neighbours)]
        if sorted(a) != sorted(b):
            return False
        if len(table) == classes:
            break
        classes = len(table)
    return True


def compare(component: dict, facts: dict) -> dict:
    """The strictest tier an assignment reaches against the dictionary.

    `facts` holds `charges` and `hydrogens` per heavy atom, `orders` per bond
    between heavy atoms, and optionally `unresolved` atoms. Returns `tier`
    (an index into `TIERS`, or `None`); `more_charged`: whether the
    assignment has a larger sum of absolute formal charges; and
    `higher_valence`: whether some atom with the dictionary's charge and
    hydrogen count has a larger sum of bond orders, as a sulfur drawn with
    two double bonds where the dictionary draws none."""
    elements, metals = component["elements"], component["metals"]
    atoms = [i for i, metal in enumerate(metals) if not metal]
    truth_q, truth_h = component["charges"], component["hydrogens"]
    q, h = facts["charges"], facts["hydrogens"]
    same_q = all(q[i] == truth_q[i] for i in atoms)
    same_h = all(h[i] == truth_h[i] for i in atoms)
    more_charged = sum(abs(q[i]) for i in atoms) > sum(abs(truth_q[i]) for i in atoms)

    excess = [0] * len(elements)
    same_orders = True
    for k, (a, b, order) in enumerate(component["bonds"]):
        if not metals[a] and not metals[b] and facts["orders"][k] != order:
            same_orders = False
            excess[a] += facts["orders"][k] - order
            excess[b] += facts["orders"][k] - order
    higher_valence = any(excess[i] > 0 and q[i] == truth_q[i] and h[i] == truth_h[i] for i in atoms)

    def result(tier):
        return {"tier": tier, "more_charged": more_charged, "higher_valence": higher_valence}

    if same_q and same_h and same_orders:
        return result(0)
    if facts.get("unresolved"):
        return result(None)
    if same_q and same_h:
        return result(1)
    neighbours: list[list[int]] = [[] for _ in elements]
    for a, b, _ in component["bonds"]:
        neighbours[a].append(b)
        neighbours[b].append(a)

    def labels(hydrogens, charges, fixed_only=False):
        out = []
        for i, element in enumerate(elements):
            if metals[i]:
                out.append((element,))
            elif fixed_only and element in MOBILE:
                out.append((element, None))
            elif charges is None:
                out.append((element, hydrogens[i]))
            else:
                out.append((element, hydrogens[i], charges[i]))
        return out

    if same_up_to_symmetry(neighbours, labels(truth_h, truth_q), labels(h, q)):
        return result(2)
    same_net = sum(q[i] for i in atoms) == sum(truth_q[i] for i in atoms)
    if same_h and same_net:
        return result(3)
    if same_net and same_up_to_symmetry(neighbours, labels(truth_h, None), labels(h, None)):
        return result(4)
    mobile = [i for i in atoms if elements[i] in MOBILE]
    moved = sum(h[i] for i in mobile) - sum(truth_h[i] for i in mobile)
    charged = sum(q[i] for i in atoms) - sum(truth_q[i] for i in atoms)
    if moved != charged:
        return result(None)
    if not same_up_to_symmetry(neighbours, labels(truth_h, None, True), labels(h, None, True)):
        return result(None)
    return result(5 if moved == 0 else 6)


def component_class(component: dict) -> str:
    if component["has_metal"]:
        return "metal"
    return "organic" if component["valid"] else "dictionary-valence"


def bucket(quality) -> str:
    if quality is None:
        return "unknown"
    for bound, name in ((0.02, "<0.02"), (0.04, "<0.04"), (0.08, "<0.08")):
        if quality < bound:
            return name
    return ">=0.08"


def judge(component: dict, observation: dict) -> dict:
    """Tier and, below the pass tier, failure class of one observation."""
    if observation.get("limit"):
        return {"tier": None, "failure": "search-limit", "more_charged": False, "higher_valence": False}
    if "error" in observation or "failure" in observation:
        return {"tier": None, "failure": "error", "more_charged": False, "higher_valence": False}
    result = compare(component, observation)
    tier = result["tier"]
    if tier is not None and tier <= PASS:
        result["failure"] = None
    elif tier is not None:
        result["failure"] = TIERS[tier]
    else:
        result["failure"] = "unresolved" if observation.get("unresolved") else "other"
    return result


# --- Known differences ----------------------------------------------------

def triage(failing: list[dict], reached: dict[str, set], entries: list[known.Entry], tier: str) -> dict:
    """Match failing cases against the entries. `failing` cases carry `id`,
    `mode`, `class` and `failure`; `reached` maps a component to the modes
    that were compared. A case's signature is `class|failure` under the
    task `perception.<mode>`."""
    new = defaultdict(list)
    matched_examples = defaultdict(set)
    for case in failing:
        task, signature = f"perception.{case['mode']}", f"{case['class']}|{case['failure']}"
        applying = [entry for entry in entries if entry.applies(task, signature)]
        case["entries"] = [entry.id for entry in applying]
        if not applying:
            new[(task, signature)].append(case["id"])
        for entry in applying:
            entry.matched[tier] = entry.matched.get(tier, 0) + 1
            matched_examples[entry.id].add(case["id"])
    stale, violations = [], []
    for entry in entries:
        for example in entry.examples:
            modes = [mode for mode in reached.get(example, ()) if known.fnmatchcase(f"perception.{mode}", entry.task)]
            if modes and example not in matched_examples[entry.id]:
                stale.append(f"{entry.id}: example {example} no longer shows the difference")
        bound, count = entry.max_cases.get(tier), entry.matched.get(tier, 0)
        if bound is None:
            if count:
                violations.append(f"{entry.id}: no max_cases.{tier} bound ({count} cases)")
        elif count > bound:
            violations.append(f"{entry.id}: {count} cases exceed max_cases.{tier} = {bound}")
    return {
        "new": [{"task": task, "signature": signature, "cases": len(ids), "examples": sorted(ids)[:5]}
                for (task, signature), ids in sorted(new.items(), key=lambda item: (-len(item[1]), item[0]))],
        "known": {entry.id: {"verdict": entry.verdict, "cases": entry.matched.get(tier, 0),
                             "bound": entry.max_cases.get(tier)} for entry in entries},
        "stale": stale,
        "violations": violations,
        "failed": bool(new or stale or violations),
    }


# --- Inputs and observer --------------------------------------------------

def progress(started: float, message: str) -> None:
    print(f"[{time.time() - started:7.1f} s] {message}", file=sys.stderr, flush=True)


def observer_binary(build: bool) -> Path:
    """The release observer, built where cargo is told to build."""
    name = "kekule-observe.exe" if os.name == "nt" else "kekule-observe"
    if build:
        subprocess.run(["cargo", "build", "--release", "--locked", "-p", "kekule-bench"], cwd=ROOT, check=True)
    return ROOT / (os.environ.get("CARGO_TARGET_DIR") or "target") / "release" / name


def plain_text(path: Path) -> tuple[Path, str, str]:
    """A dictionary file as plain text, with the SHA-256 of the file as given
    and of its text. A gzip file is decompressed once into the cache."""
    given = sha256_file(path)
    if path.suffix != ".gz":
        return path, given, given
    target = cache_root() / "perception" / f"{given}.cif"
    if not target.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        partial = target.with_suffix(".part")
        with gzip.open(path, "rb") as source, open(partial, "wb") as out:
            while chunk := source.read(1 << 22):
                out.write(chunk)
        partial.replace(target)
    return target, given, sha256_file(target)


def resolve_input(tier: str, ccd: str | None) -> dict:
    """The dictionary file of a tier and what pins it."""
    dataset = Dataset(DATASET)
    if tier == "curated":
        if ccd:
            raise DatasetError("--ccd supplies the full tier; the curated tier is the committed sample")
        path = dataset.files("curated") / CURATED_FILE
        text, given, plain = plain_text(path)
        return {"dataset": dataset, "path": path, "text": text, "sha256": given, "sha256_text": plain,
                "pinned": True, "inputs": dataset.inputs_digest("curated")}
    if not ccd:
        raise DatasetError(
            "the full tier has no published snapshot yet: pass the dictionary with --ccd <components.cif[.gz]>")
    path = Path(ccd)
    if not path.is_file():
        raise DatasetError(f"{path} is not a file")
    text, given, plain = plain_text(path)
    record = dataset.records["ccd:dictionary"].files[0]
    pinned = given == record.sha256 or plain == dataset.lock["strata"]["dictionary"]["sha256_uncompressed"]
    return {"dataset": dataset, "path": path, "text": text, "sha256": given, "sha256_text": plain,
            "pinned": pinned, "inputs": plain}


def full_references_path(dataset: Dataset) -> Path:
    return cache_root() / "references" / f"{dataset.name}-v{dataset.version}.jsonl.gz"


def reference_fingerprint() -> dict[str, str]:
    """SHA-256 of the reference observer's source, normalized to LF line
    endings; importing it needs no reference toolkit."""
    source = Path(__file__).resolve().parent / "references" / "perception.py"
    return {"rdkit": hashlib.sha256(source.read_bytes().replace(b"\r\n", b"\n")).hexdigest()}


def load_references(path: Path, dataset: Dataset, inputs: str) -> tuple[dict, dict, str | None]:
    """Stored reference assignments keyed by `(id, mode)`, their header, and
    why they cannot be used, if so."""
    if not path.exists():
        return {}, {}, f"no stored references at {path}"
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = json.loads(handle.readline())
        if (header.get("dataset"), header.get("version")) != (dataset.name, dataset.version):
            return {}, header, f"{path} is for {header.get('dataset')} v{header.get('version')}"
        if header.get("inputs") != inputs:
            return {}, header, f"{path} describes other input bytes; regenerate the references"
        if header.get("observers") != reference_fingerprint():
            return {}, header, f"{path} was made by another reference observer; regenerate the references"
        values = {}
        for line in handle:
            value = json.loads(line)
            values[(value["id"], value["mode"])] = value
    return values, header, None


def observe(binary: Path, text: Path, out: Path, jobs: int, modes=MODES) -> None:
    """Run the observer over a dictionary file, writing its lines to `out`."""
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "wb") as handle:
        subprocess.run([str(binary), "perception", str(text), "--jobs", str(jobs), "--modes", ",".join(modes)],
                       stdout=handle, check=True)


def read_observations(path: Path):
    """Yield `(component, observations)` from the observer's lines, and
    `(None, skipped)` for a block that is not observed."""
    component, observations = None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            value = json.loads(line)
            if value["kind"] == "observation":
                observations.append(value)
                continue
            if component is not None:
                yield component, observations
            component, observations = None, []
            if value["kind"] == "component":
                component = value
            else:
                yield None, value
    if component is not None:
        yield component, observations


# --- Run ------------------------------------------------------------------

class Tally:
    """Counts of tiers reached, keyed by any tuple."""

    def __init__(self):
        self.n = Counter()
        self.reached = defaultdict(Counter)
        self.failures = defaultdict(Counter)

    def add(self, key, verdict: dict) -> None:
        self.n[key] += 1
        if verdict["tier"] is not None:
            self.reached[key][verdict["tier"]] += 1
        if verdict["failure"]:
            self.failures[key][verdict["failure"]] += 1

    def row(self, key) -> dict:
        """Cumulative counts: an assignment at a tier is also at every looser one."""
        total, counts = 0, {}
        for index, tier in enumerate(TIERS):
            total += self.reached[key][index]
            counts[tier] = total
        return {"n": self.n[key], "tiers": counts, "failures": dict(self.failures[key])}


def evaluate(lines: Path, references: dict, modes=MODES) -> dict:
    """Compare every observation and every stored reference assignment."""
    kekule, rdkit, paired, quality = Tally(), Tally(), Tally(), Tally()
    more_charged, completeness = Counter(), defaultdict(Counter)
    higher_valence, higher_examples = Counter(), defaultdict(list)
    reference_higher_valence = Counter()
    seconds, slowest = Counter(), {}
    reference_seconds, reference_failures = Counter(), defaultdict(Counter)
    skipped, classes = Counter(), Counter()
    failing, reached = [], defaultdict(set)
    absent = Counter()
    for component, observations in read_observations(lines):
        if component is None:
            skipped[observations["reason"]] += 1
            continue
        kind = component_class(component)
        classes[kind] += 1
        grade = bucket(component["quality"])
        seen = set()
        for observation in observations:
            mode = observation["mode"]
            if mode not in modes:
                continue
            seen.add(mode)
            verdict = judge(component, observation)
            reached[component["id"]].add(mode)
            kekule.add((mode, kind), verdict)
            if mode.startswith("model"):
                quality.add((mode, kind, grade), verdict)
            took = observation.get("seconds", 0.0)
            seconds[mode] += took
            if took > slowest.get(mode, ("", 0.0))[1]:
                slowest[mode] = (component["id"], took)
            if "completeness" in observation:
                completeness[mode][observation["completeness"]] += 1
            if verdict["tier"] is not None and verdict["tier"] <= TIERS.index("resonance") and verdict["more_charged"]:
                more_charged[(mode, kind)] += 1
            if verdict["tier"] is not None and verdict["tier"] <= PASS and verdict["higher_valence"]:
                higher_valence[(mode, kind)] += 1
                if len(higher_examples[(mode, kind)]) < 5:
                    higher_examples[(mode, kind)].append(component["id"])
            other = references.get((component["id"], mode))
            other_verdict = None
            if other is not None:
                other_verdict = judge(component, other)
                if (other_verdict["tier"] is not None and other_verdict["tier"] <= PASS
                        and other_verdict["higher_valence"]):
                    reference_higher_valence[(mode, kind)] += 1
                rdkit.add((mode, kind), other_verdict)
                paired.add((mode, kind), verdict)
                reference_seconds[mode] += other.get("seconds", 0.0)
                if "failure" in other:
                    reference_failures[mode][other["failure"]] += 1
            if verdict["failure"]:
                case = {"id": component["id"], "mode": mode, "class": kind, "failure": verdict["failure"],
                        "tier": None if verdict["tier"] is None else TIERS[verdict["tier"]],
                        "quality": grade if mode.startswith("model") else None}
                for key in ("error", "completeness", "unresolved", "alternatives", "charge_unreachable"):
                    if observation.get(key):
                        case[key] = observation[key]
                if other_verdict is not None:
                    case["rdkit"] = (TIERS[other_verdict["tier"]] if other_verdict["tier"] is not None
                                     else other.get("failure", "none"))
                failing.append(case)
        for mode in modes:
            if mode not in seen:
                absent[mode] += 1
    keys = sorted(kekule.n, key=lambda key: (MODES.index(key[0]), CLASSES.index(key[1])))
    return {
        "components": sum(classes.values()),
        "classes": dict(classes),
        "skipped": dict(skipped),
        "without_coordinates": {mode: absent[mode] for mode in MODES if absent[mode]},
        "kekule": [{"mode": m, "class": c, **kekule.row((m, c))} for m, c in keys],
        "quality": [{"mode": m, "class": c, "bucket": b, **quality.row((m, c, b))}
                    for m, c, b in sorted(quality.n, key=lambda k: (MODES.index(k[0]), CLASSES.index(k[1]),
                                                                    BUCKETS.index(k[2])))],
        "reference": [{"mode": m, "class": c, "kekule": paired.row((m, c)), "rdkit": rdkit.row((m, c))}
                      for m, c in keys if rdkit.n[(m, c)]],
        "reference_failures": {mode: dict(counts) for mode, counts in reference_failures.items()},
        "more_charged": [{"mode": m, "class": c, "cases": more_charged[(m, c)]} for m, c in keys],
        "higher_valence": [{"mode": m, "class": c, "cases": higher_valence[(m, c)],
                            "examples": higher_examples[(m, c)],
                            **({"rdkit": reference_higher_valence[(m, c)]} if rdkit.n[(m, c)] else {})}
                           for m, c in keys],
        "completeness": {mode: dict(sorted(counts.items())) for mode, counts in completeness.items()},
        "time": {mode: {"total": round(seconds[mode], 2), "slowest": slowest.get(mode, ("", 0.0))[0],
                           "slowest_seconds": round(slowest.get(mode, ("", 0.0))[1], 3),
                           **({"rdkit_total": round(reference_seconds[mode], 2)} if mode in reference_seconds else {})}
                    for mode in MODES if mode in seconds},
        "failing": failing,
        "reached": reached,
    }


def run(tier: str, ccd: str | None, jobs: int, build: bool = True, update_known: bool = False,
        modes: list[str] | None = None, observations: str | None = None) -> int:
    started = time.time()
    source = resolve_input(tier, ccd)
    dataset = source["dataset"]
    unknown = [mode for mode in modes or () if mode not in MODES]
    if unknown:
        raise DatasetError(f"unknown mode {unknown[0]!r}; the modes are {', '.join(MODES)}")
    modes = [mode for mode in MODES if not modes or mode in modes]
    stamp = time.strftime("%Y%m%d-%H%M%S")
    out = cache_root() / "reports" / f"{DATASET}-{tier}-{stamp}"
    out.mkdir(parents=True, exist_ok=True)
    observer_seconds = None
    if observations:
        # Development: the caller vouches that these lines came from this input.
        lines = Path(observations)
    else:
        lines = out / "observations.jsonl"
        binary = observer_binary(build)
        progress(started, f"observing {source['path'].name} in {len(modes)} modes with {jobs} workers")
        observed = time.time()
        observe(binary, source["text"], lines, jobs, modes)
        observer_seconds = round(time.time() - observed, 1)
        progress(started, "observed")
    reference_path = dataset.directory / CURATED_REFERENCES if tier == "curated" else full_references_path(dataset)
    references, header, problem = load_references(reference_path, dataset, source["inputs"])
    if problem and tier == "curated":
        raise DatasetError(problem)
    result = evaluate(lines, references, modes)
    progress(started, "compared")
    failing, reached = result.pop("failing"), result.pop("reached")
    tasks = [f"perception.{mode}" for mode in modes]
    entries = [entry for entry in known.load(KNOWN) if entry.covers(tasks)]
    summary = triage(failing, reached, entries, tier)
    if tier == "full" and not source["pinned"]:
        summary["note"] = ("the supplied dictionary is not the snapshot selection.lock.json pins; "
                           "the full-tier bounds were measured on that snapshot")
    if update_known and KNOWN.exists():
        summary["tightened"] = known.lower_bounds(KNOWN, tier, {e.id: e.matched.get(tier, 0) for e in entries})
    summary.update(result)
    summary.update({
        "dataset": DATASET, "tier": tier, "version": dataset.version, "seconds": round(time.time() - started, 1),
        "observer_seconds": observer_seconds, "jobs": jobs, "modes": modes,
        "input": {"file": source["path"].name, "sha256": source["sha256"], "sha256_text": source["sha256_text"],
                  "pinned": source["pinned"]},
        "tools": header.get("tools", {}) if not problem else {},
        "reference_options": header.get("options", {}) if not problem else {},
        "reference_problem": problem,
    })
    (out / "report.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    with open(out / "cases.jsonl", "w", encoding="utf-8", newline="\n") as handle:
        for case in failing:
            handle.write(json.dumps(case, ensure_ascii=False) + "\n")
    (out / "report.md").write_text(markdown(summary), encoding="utf-8", newline="\n")
    print(out / "report.md", file=sys.stderr)
    return 1 if summary["failed"] else 0


# --- Report ---------------------------------------------------------------

def share(count: int, total: int) -> str:
    return f"{100.0 * count / total:.2f}" if total else "-"


def tier_cells(row: dict) -> str:
    return " | ".join(share(row["tiers"][tier], row["n"]) for tier in TIERS)


def markdown(summary: dict) -> str:
    source = summary["input"]
    tools = ", ".join(f"{tool} {version}" for tool, version in summary["tools"].items())
    header = " | ".join(TIERS)
    rule = " | ".join("---:" for _ in TIERS)
    lines = [
        f"# Benchmark: perception v{summary['version']}, {summary['tier']} tier",
        "",
        f"**{'FAILED' if summary['failed'] else 'PASSED'}** in {summary['seconds']} s "
        + (f"(observer {summary['observer_seconds']} s with {summary['jobs']} workers)."
           if summary["observer_seconds"] is not None else "(stored observer output)."),
        "",
        f"Input `{source['file']}`, SHA-256 `{source['sha256']}`"
        + ("" if source["sha256"] == source["sha256_text"] else f" (text `{source['sha256_text']}`)")
        + (", the pinned snapshot." if source["pinned"] else ", **not** the pinned snapshot."),
        f"{summary['components']} components compared: "
        + ", ".join(f"{summary['classes'].get(kind, 0)} {kind}" for kind in CLASSES) + ". Not compared: "
        + (", ".join(f"{count} {reason}" for reason, count in sorted(summary["skipped"].items())) or "none") + ".",
        "Stored references: " + (summary["reference_problem"] or f"{tools}, options "
                                 f"`{json.dumps(summary['reference_options'], sort_keys=True)}`") + ".",
        "",
        "Percentages are cumulative: an assignment at a tier is also at every tier to its right. "
        f"The pass tier is `{PASS_TIER}`.",
        "",
        "## Kekule by mode and class",
        "",
        f"| Mode | Class | n | {header} |",
        f"| --- | --- | ---: | {rule} |",
    ]
    for row in summary["kekule"]:
        lines.append(f"| `{row['mode']}` | {row['class']} | {row['n']} | {tier_cells(row)} |")
    if summary["without_coordinates"]:
        lines += ["", "Components without complete coordinates for a mode: "
                  + ", ".join(f"`{mode}` {count}" for mode, count in summary["without_coordinates"].items()) + "."]
    if summary["quality"]:
        lines += ["", "## Model coordinates by quality", "",
                  "Root mean square difference of model and ideal lengths of the bonds between heavy atoms, in Å.", "",
                  f"| Mode | Class | Quality | n | {header} |", f"| --- | --- | --- | ---: | {rule} |"]
        for row in summary["quality"]:
            lines.append(f"| `{row['mode']}` | {row['class']} | {row['bucket']} | {row['n']} | {tier_cells(row)} |")
    lines += ["", "## Kekule and RDKit", ""]
    if summary["reference"]:
        lines += ["Components with a stored RDKit assignment; RDKit is given the net charge, Kekule is not. "
                  "Modes without hydrogens: n/a for RDKit.", "",
                  f"| Mode | Class | Tool | n | {header} | failed |", f"| --- | --- | --- | ---: | {rule} | ---: |"]
        for row in summary["reference"]:
            for tool in ("kekule", "rdkit"):
                value = row[tool]
                failed = value["failures"].get("error", 0) + value["failures"].get("search-limit", 0)
                lines.append(f"| `{row['mode']}` | {row['class']} | {tool} | {value['n']} | {tier_cells(value)} "
                             f"| {failed} |")
        for mode, counts in summary["reference_failures"].items():
            lines += ["", f"RDKit failures in `{mode}`: "
                      + ", ".join(f"{count} {kind}" for kind, count in sorted(counts.items())) + "."]
    else:
        lines.append("n/a: " + (summary["reference_problem"] or "no stored assignment for these components") + ".")
    lines += ["", "## Failures by class", "",
              "| Mode | Class | n | failing | " + " | ".join(FAILURES) + " |",
              "| --- | --- | ---: | ---: | " + " | ".join("---:" for _ in FAILURES) + " |"]
    for row in summary["kekule"]:
        failures = row["failures"]
        lines.append(f"| `{row['mode']}` | {row['class']} | {row['n']} | {sum(failures.values())} | "
                     + " | ".join(str(failures.get(kind, 0)) for kind in FAILURES) + " |")
    lines += ["", "## More charged than the dictionary", "",
              "Assignments within `resonance` whose sum of absolute formal charges exceeds the dictionary's: "
              + (", ".join(f"`{row['mode']}` {row['class']} {row['cases']}"
                           for row in summary["more_charged"] if row["cases"]) or "none") + "."]
    lines += ["", "## Higher valence than the dictionary", "",
              f"Assignments within `{PASS_TIER}` in which an atom with the dictionary's charge and hydrogen count "
              "has a larger sum of bond orders, as a sulfur with two double bonds where the dictionary draws none. "
              "They pass, and are counted here because the tiers do not tell them from a Kekulé structure.", "",
              "| Mode | Class | Kekule | RDKit | Examples |", "| --- | --- | ---: | ---: | --- |"]
    for row in summary["higher_valence"]:
        if row["cases"] or row.get("rdkit"):
            lines.append(f"| `{row['mode']}` | {row['class']} | {row['cases']} | {row.get('rdkit', 'n/a')} | "
                         + ", ".join(f"`{example}`" for example in row["examples"]) + " |")
    lines += ["", "## Hydrogen reading and time", "", "| Mode | Hydrogens read as | Kekule s | Slowest | RDKit s |",
              "| --- | --- | ---: | --- | ---: |"]
    for mode, value in summary["time"].items():
        read = ", ".join(f"{name} {count}" for name, count in summary["completeness"].get(mode, {}).items())
        lines.append(f"| `{mode}` | {read} | {value['total']} | `{value['slowest']}` {value['slowest_seconds']} s "
                     f"| {value.get('rdkit_total', 'n/a')} |")
    if summary["new"]:
        lines += ["", "## New differences", ""]
        for item in summary["new"]:
            lines.append(f"- **{item['cases']}** × `{item['task']}` `{item['signature']}`: "
                         + ", ".join(f"`{example}`" for example in item["examples"]))
    for title, key in (("Stale known differences", "stale"), ("Bound violations", "violations")):
        if summary[key]:
            lines += ["", f"## {title}", ""] + [f"- {item}" for item in summary[key]]
    if summary.get("note"):
        lines += ["", f"Note: {summary['note']}."]
    if summary["known"]:
        lines += ["", "## Known differences", "", "| Entry | Verdict | Cases | Bound |", "| --- | --- | ---: | ---: |"]
        for entry, value in summary["known"].items():
            lines.append(f"| `{entry}` | {value['verdict']} | {value['cases']} | {value['bound']} |")
    if summary.get("tightened"):
        lines += ["", "Tightened bounds: " + ", ".join(summary["tightened"])]
    return "\n".join(lines) + "\n"


# --- Reference generation (maintainers) -----------------------------------

def sampled(identifier: str, sample: int) -> bool:
    """Whether a component is in the deterministic one-in-`sample` subset."""
    return sample <= 1 or int(hashlib.sha256(identifier.encode()).hexdigest()[:8], 16) % sample == 0


def reference(ccd: str | None, jobs: int, timeout: float, sample: int, build: bool = True) -> Path:
    """Store RDKit's assignments: for the committed sample, or with `ccd` for
    a full dictionary (in the cache)."""
    from .references import perception as observer

    started = time.time()
    tier = "full" if ccd else "curated"
    source = resolve_input(tier, ccd)
    dataset = source["dataset"]
    if tier == "curated" and sample > 1:
        raise DatasetError("the curated references cover every sampled component")
    inputs = cache_root() / "perception" / f"inputs-{source['sha256_text'][:16]}.jsonl"
    inputs.parent.mkdir(parents=True, exist_ok=True)
    with open(inputs, "wb") as handle:
        subprocess.run([str(observer_binary(build)), "perception", str(source["text"]), "--jobs", str(jobs),
                        "--modes", "none", "--inputs"], stdout=handle, check=True)
    progress(started, "read the dictionary")

    def tasks():
        for component, _ in read_observations(inputs):
            if component is None or not sampled(component["id"], sample):
                continue
            given = component["inputs"]
            for mode in REFERENCE_MODES:
                points = given["ideal" if mode.startswith("ideal") else "model"]
                if any(point is None for point in points):
                    continue
                yield {"id": component["id"], "mode": mode, "symbols": given["symbols"], "points": points,
                       "bonds": given["bonds"], "heavy": given["heavy"], "charge": component["net_charge"]}

    progress(started, f"computing with {jobs} workers, {timeout:g} s for each assignment")
    values = observer.compute(tasks(), jobs, timeout, lambda message: progress(started, message))
    header = {"dataset": dataset.name, "version": dataset.version, "inputs": source["inputs"],
              "observers": reference_fingerprint(),
              "tools": {"rdkit": observer.TOOL},
              "options": {"timeout_seconds": timeout, "sample": sample, "function": observer.FUNCTION}}
    path = dataset.directory / CURATED_REFERENCES if tier == "curated" else full_references_path(dataset)
    path.parent.mkdir(parents=True, exist_ok=True)
    body = [json.dumps(header, sort_keys=True)]
    body += [json.dumps(value, sort_keys=True, separators=(",", ":"))
             for value in sorted(values, key=lambda value: (value["id"], MODES.index(value["mode"])))]
    path.write_bytes(gzip.compress(("\n".join(body) + "\n").encode("utf-8"), compresslevel=9, mtime=0))
    failures = Counter(value["failure"] for value in values if "failure" in value)
    progress(started, f"wrote {path}: {len(values)} assignments, failures {dict(failures)}")
    return path
