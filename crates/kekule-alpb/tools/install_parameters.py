#!/usr/bin/env python3
"""Install alpb-ff parameter sets as the bundled sets of kekule-alpb.

kekule-alpb bundles one parameter set per charge model and solvent, as
``data/parameters/<charges>/<solvent>.json`` with a licence notice
``<solvent>.json.license`` beside each (REUSE convention). ``<charges>`` is
``ash`` (charge model ``openff-gnn-am1bcc-1.0.0``) or ``gasteiger``
(``kekule.gasteiger``); ``<solvent>`` is an identifier of alpb-ff's
``spec/solvents.json``. The crate's code lists every pair, so a pair can be
replaced but not added here.

This script copies the sets of a directory in, byte for byte, checks that
each is a version 4 ``alpb-ff/parameters`` file for the solvent and charge
model of its place, and writes each licence notice from the data sources
named in the set's provenance. A source it does not know is an error: add
its attribution below before installing such a set.

The final sets of alpb-ff are installed with, from the kekule repository
root (``<alpb-ff>`` is the alpb-ff checkout)::

    python crates/kekule-alpb/tools/install_parameters.py <alpb-ff>/params --require-all

which reads ``params/<ash|gasteiger>/<solvent>.json``. Fit runs, which keep
each set as ``<charges>/<solvent>/params.json``, are installed with
``--layout runs``. ``--initial FILE`` installs FILE (alpb-ff's
``params/alpb-ff-initial.json``) as a clearly marked placeholder for every
water set that the source lacks. Pairs that the source lacks otherwise keep
their installed set; ``--require-all`` makes that an error. The provisional
sets were installed with::

    python crates/kekule-alpb/tools/install_parameters.py <alpb-ff>/runs/solvents/v3 --layout runs --initial <alpb-ff>/params/alpb-ff-initial.json --require-all

Installing into the crate also sets the crate's ``license`` in its
``Cargo.toml`` to the code's license and those of all installed sets.

Standard library only. Run ``cargo test -p kekule-alpb`` afterwards: the
crate's tests read every bundled set. Then update the descriptions of the
sets in the crate's MODEL.md, README.md and THIRD_PARTY.md.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

FORMAT = "alpb-ff/parameters"
VERSION = 4

# Directory name -> charge-model identifier (alpb-ff docs/MODEL.md 5.1).
CHARGE_MODELS = {
    "ash": "openff-gnn-am1bcc-1.0.0",
    "gasteiger": "kekule.gasteiger",
}

CRATE = Path(__file__).resolve().parent.parent
DEFAULT_DEST = CRATE / "data" / "parameters"
# The registry of bundled sets, whose entries name their files.
REGISTRY = CRATE / "src" / "parameters" / "bundled.rs"
MANIFEST = CRATE / "Cargo.toml"
CODE_LICENSE = "MIT OR Apache-2.0"

CC_BY = "CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)"
CC_BY_SA = "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/)"

# Attributions of the data sources of the fits (alpb-ff NOTICE.md and
# docs/DATA.md). Each is a list of paragraphs of one bullet.
SOLPROP = (
    "Solvation free energies in the solvent: SolProp v1.2, F. H. Vermeire, "
    "Y. Chung, W. H. Green, J. Am. Chem. Soc. 144, 10785 (2022), "
    "doi:10.1021/jacs.2c01768; F. H. Vermeire, W. H. Green, Chem. Eng. J. "
    "418, 129307 (2021), doi:10.1016/j.cej.2021.129307; data "
    f"doi:10.5281/zenodo.5970538; licensed {CC_BY}. Used: the experimental "
    "values of CombiSolv-Exp and the COSMO-RS values of CombiSolv-QM, "
    "converted from kcal/mol to kJ/mol, filtered and averaged per solute."
)
XTB = (
    "Solvation free energies in the solvent: GFN2-xTB/ALPB values computed "
    "for alpb-ff with tblite 0.7.0 (LGPL-3.0), linked at run time; methods: "
    "C. Bannwarth, S. Ehlert, S. Grimme, J. Chem. Theory Comput. 15, 1652 "
    "(2019); S. Ehlert, M. Stahn, S. Spicher, S. Grimme, J. Chem. Theory "
    "Comput. 17, 4250 (2021). No measured or COSMO-RS values exist for this "
    "solvent in SolProp, so the set is fitted to these computed values only. "
    "They are outputs of the program, used as targets; no code or parameter "
    "table of xtb or tblite was copied. The solutes are those of 1-octanol "
    f"in SolProp v1.2 (doi:10.5281/zenodo.5970538, {CC_BY}; Vermeire, Chung, "
    "Green 2022; Vermeire, Green 2021)."
)
FREESOLV = (
    "Hydration free energies: FreeSolv v0.52, D. L. Mobley and J. P. "
    "Guthrie, J. Comput. Aided Mol. Des. 28, 711 (2014); G. Duarte Ramos "
    "Matos et al., J. Chem. Eng. Data 62, 1559 (2017); Zenodo "
    f"doi:10.5281/zenodo.1161245; licensed {CC_BY}."
)
RINIKER = (
    "Mean solvent forces: P. Katzberger and S. Riniker, dataset in the ETH "
    "Zurich Research Collection, doi:10.3929/ethz-b-000667722, licensed "
    f"{CC_BY_SA}; paper: P. Katzberger, S. Riniker, Chem. Sci. (2024), "
    "doi:10.1039/D4SC02432J. Used with the partial charges replaced by those "
    "of the set's charge model."
)
IONSOLV = (
    "Ion solvation free energies: IonSolv-Aq v1.0, J. W. Zheng, W. H. Green, "
    "J. Phys. Chem. A 127, 10268 (2023); Zenodo doi:10.5281/zenodo.10081239; "
    f"licensed {CC_BY}. Values converted to one proton scale and to kJ/mol."
)
DISSOLVE = (
    "Ion solvation free energies: DISSOLVE v1, Nevolianis et al., Fluid "
    "Phase Equilib. (2023), doi:10.1016/j.fluid.2023.113801; RADAR4Chem "
    f"doi:10.22000/883; licensed {CC_BY}. Values converted to one proton "
    "scale and to kJ/mol."
)
D2A = (
    "Ion solvation free energies: DISSOLVE2-ANIONS data v2a, Nevolianis, "
    "Zheng et al., J. Am. Chem. Soc. 147, 30626 (2025); Zenodo "
    f"doi:10.5281/zenodo.15604045; licensed {CC_BY}. Values converted to one "
    "proton scale and to kJ/mol."
)

# Solvents whose ion data include DISSOLVE (alpb-ff docs/DATA.md 5); the
# ions of every other solvent but water come from DISSOLVE2-ANIONS alone.
DISSOLVE_SOLVENTS = {"water", "dmso", "acetonitrile", "methanol"}


class InstallError(Exception):
    """A set that cannot be installed."""


@dataclass
class Found:
    charges: str
    solvent: str
    path: Path


def find_sets(source: Path, layout: str) -> list[Found]:
    """Every set under `source`, by charge directory and solvent."""
    found = []
    for charges in CHARGE_MODELS:
        directory = source / charges
        if not directory.is_dir():
            continue
        if layout == "sets":
            paths = [(p.stem, p) for p in directory.glob("*.json")]
        else:
            paths = [(p.parent.name, p) for p in directory.glob("*/params.json")]
        found += [Found(charges, solvent, path) for solvent, path in sorted(paths)]
    return found


def read_set(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        raise InstallError(f"{path}: cannot read it as JSON: {error}") from error
    if not isinstance(data, dict):
        raise InstallError(f"{path}: not a JSON object")
    return data


def check_set(data: dict, charges: str, solvent: str, path: Path) -> None:
    """The header, solvent and charge model of a set for (charges, solvent)."""
    if data.get("format") != FORMAT or data.get("version") != VERSION:
        raise InstallError(
            f"{path}: format {data.get('format')!r} version {data.get('version')!r}, "
            f"not {FORMAT!r} version {VERSION}"
        )
    if data.get("solvent") != solvent:
        raise InstallError(f"{path}: solvent {data.get('solvent')!r}, not {solvent!r}")
    if data.get("charge_model") != CHARGE_MODELS[charges]:
        raise InstallError(
            f"{path}: charge model {data.get('charge_model')!r}, not {CHARGE_MODELS[charges]!r}"
        )
    for key in ("provenance", "globals", "elements"):
        if not isinstance(data.get(key), dict):
            raise InstallError(f"{path}: no {key!r} object")


def datasets(data: dict) -> list[str]:
    """The names of the datasets that the provenance says were fitted."""
    names = []
    for source in data["provenance"].get("sources", []):
        match = re.match(r"data: ([A-Za-z0-9_-]+)", source)
        if match:
            names.append(match.group(1))
    return names


def xtb_target(data: dict) -> bool:
    return any("xtb target True" in s for s in data["provenance"].get("sources", []))


def attributions(data: dict, solvent: str, path: Path) -> tuple[list[str], bool]:
    """The attribution of every data source of a fitted set, and whether one
    of them is ShareAlike."""
    names = datasets(data)
    if not names:
        raise InstallError(f"{path}: the provenance names no 'data:' source")
    items: list[str] = []
    share_alike = False
    for name in names:
        if name == f"solvents-{solvent}":
            items.append(XTB if xtb_target(data) else SOLPROP)
        elif name == "freesolv":
            items.append(FREESOLV)
        elif name == "riniker-train":
            items.append(RINIKER)
            share_alike = True
        elif name == "ions" and solvent == "water":
            items += [IONSOLV, DISSOLVE, D2A]
        elif name == f"ions-{solvent}":
            items += [DISSOLVE, D2A] if solvent in DISSOLVE_SOLVENTS else [D2A]
        else:
            raise InstallError(
                f"{path}: unknown data source {name!r}; add its attribution to "
                f"{Path(__file__).name}"
            )
    unique = list(dict.fromkeys(items))
    return unique, share_alike


def origin(path: Path) -> str:
    """Where a set comes from: its path in its git repository and the
    repository's commit, or its absolute path."""
    try:
        root = subprocess.run(
            ["git", "-C", str(path.parent), "rev-parse", "--show-toplevel", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.split()
    except (OSError, subprocess.CalledProcessError):
        return str(path)
    top, commit = Path(root[0]), root[1]
    relative = path.resolve().relative_to(top.resolve()).as_posix()
    tracked = subprocess.run(
        ["git", "-C", str(top), "ls-files", "--error-unmatch", relative],
        capture_output=True,
    ).returncode == 0
    if tracked:
        return f"{relative} of the {top.name} repository (commit {commit[:7]})"
    return f"{relative}, an uncommitted file in the {top.name} repository (at commit {commit[:7]})"


def wrap(text: str, indent: str = "", width: int = 76) -> str:
    lines, line = [], indent
    for word in text.split():
        if len(line) + len(word) + (line != indent) > width and line != indent:
            lines.append(line)
            line = indent
        line += ("" if line == indent else " ") + word
    lines.append(line)
    return "\n".join(lines)


def fitted_license(
    data: dict, relative: str, solvent: str, path: Path, provisional: bool
) -> str:
    items, share_alike = attributions(data, solvent, path)
    spdx = "CC-BY-SA-4.0" if share_alike else "CC-BY-4.0"
    name = CC_BY_SA if share_alike else CC_BY
    full = (
        "Creative Commons Attribution-ShareAlike 4.0 International License"
        if share_alike
        else "Creative Commons Attribution 4.0 International License"
    )
    why = (
        "because one of the data below is under that license (ShareAlike)"
        if share_alike
        else "the license of the data below"
    )
    paragraphs = [
        f"data/parameters/{relative} is licensed under the {full}, {name}, {why}. "
        "It is not covered by the MIT OR Apache-2.0 license of the crate's code. "
        f"It is a copy of {origin(path)}."
        + (" It is a provisional fit, to be replaced by the final set." if provisional else ""),
        f"The set is fitted for the solvent {solvent!r} and the charge model "
        f"{data['charge_model']!r}. It contains fitted model parameters only; it "
        "contains none of the data it was fitted to, which are:",
    ]
    text = "\n\n".join(wrap(p) for p in paragraphs) + "\n\n"
    for item in items:
        text += wrap(item, "  ").replace("  ", "- ", 1) + "\n"
    closing = (
        "The fit started from alpb-ff's params/alpb-ff-initial.json (literature "
        "values, MIT OR Apache-2.0). The provenance in the JSON file lists every "
        "source and the fit's settings. The licensors of the data above do not "
        "endorse this parameter set. It is provided as is, without warranties of "
        "any kind."
    )
    text += "\n" + wrap(closing) + "\n"
    header = f"SPDX-FileCopyrightText: 2026 Jan Choutka\nSPDX-License-Identifier: {spdx}\n\n"
    return header + text


def placeholder(initial: dict, charges: str) -> dict:
    """The initial set as the placeholder water set of a charge model."""
    data = dict(initial)
    data["name"] = f"placeholder-{charges}-water"
    data["charge_model"] = CHARGE_MODELS[charges]
    data["description"] = (
        "PLACEHOLDER, NOT FITTED: alpb-ff's starting set alpb-ff-initial (literature "
        "values for water) standing in for the fitted water set of this charge model, "
        f"with charge_model set to {CHARGE_MODELS[charges]!r}. "
        + initial.get("description", "")
    )
    return data


def placeholder_license(relative: str, path: Path) -> str:
    text = (
        f"data/parameters/{relative} is a placeholder, not a fitted set: alpb-ff's "
        f"starting set, {origin(path)}, with its name, description and charge_model "
        "changed. It holds literature values only (D3 van der Waals radii, HCT/OBC "
        "screening factors, the OpenMM GBSA surface tension; see its provenance) and "
        "is licensed MIT OR Apache-2.0, like the crate's code. The fitted water sets "
        "replace it."
    )
    header = (
        "SPDX-FileCopyrightText: 2026 Jan Choutka\n"
        "SPDX-License-Identifier: MIT OR Apache-2.0\n\n"
    )
    return header + wrap(text) + "\n"


def registered() -> set[tuple[str, str]]:
    """The (charges, solvent) pairs of the crate's registry of bundled sets."""
    text = REGISTRY.read_text(encoding="utf-8")
    pairs = set(re.findall(r'"(ash|gasteiger)/([a-z0-9_]+)\.json"', text))
    if not pairs:
        raise InstallError(f"{REGISTRY}: no bundled sets found")
    return pairs


def install(args: argparse.Namespace) -> int:
    dest: Path = args.dest
    known = registered()
    planned: dict[tuple[str, str], tuple[bytes, str]] = {}
    for found in find_sets(args.source, args.layout):
        key = (found.charges, found.solvent)
        if key not in known:
            raise InstallError(
                f"{found.path}: kekule-alpb has no bundled set for {found.charges}/"
                f"{found.solvent}; add it to src/parameters/bundled.rs first"
            )
        data = read_set(found.path)
        check_set(data, found.charges, found.solvent, found.path)
        relative = f"{found.charges}/{found.solvent}.json"
        notice = fitted_license(
            data, relative, found.solvent, found.path, args.layout == "runs"
        )
        planned[key] = (found.path.read_bytes(), notice)
    if args.initial is not None:
        initial = read_set(args.initial)
        for charges in CHARGE_MODELS:
            key = (charges, "water")
            if key in planned or key not in known:
                continue
            relative = f"{charges}/water.json"
            data = placeholder(initial, charges)
            check_set(data, charges, "water", args.initial)
            text = json.dumps(data, indent=2, ensure_ascii=False) + "\n"
            planned[key] = (text.encode("utf-8"), placeholder_license(relative, args.initial))
    missing = sorted(known - planned.keys())
    absent = [k for k in missing if not (dest / k[0] / f"{k[1]}.json").is_file()]
    if (args.require_all and missing) or absent:
        names = ", ".join(f"{c}/{s}" for c, s in (missing if args.require_all else absent))
        raise InstallError(f"the source has no set for {names}")
    for (charges, solvent), (content, notice) in sorted(planned.items()):
        target = dest / charges / f"{solvent}.json"
        print(f"install {charges}/{solvent}.json")
        if not args.dry_run:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
            target.with_name(target.name + ".license").write_text(
                notice, encoding="utf-8", newline="\n"
            )
    for charges, solvent in missing:
        print(f"keep    {charges}/{solvent}.json")
    print(f"{len(planned)} installed, {len(missing)} kept")
    if not args.dry_run and args.dest == DEFAULT_DEST:
        update_manifest(dest, known)
    return 0


def update_manifest(dest: Path, known: set[tuple[str, str]]) -> None:
    """Sets the crate's `license` to the code's license and every license
    of the installed sets."""
    licenses = set()
    for charges, solvent in known:
        notice = (dest / charges / f"{solvent}.json.license").read_text(encoding="utf-8")
        match = re.search(r"^SPDX-License-Identifier: (.+)$", notice, re.MULTILINE)
        if not match:
            raise InstallError(f"{charges}/{solvent}.json.license: no SPDX-License-Identifier")
        licenses.add(match.group(1).strip())
    licenses.discard(CODE_LICENSE)
    expression = " AND ".join([f"({CODE_LICENSE})", *sorted(licenses)])
    text = MANIFEST.read_text(encoding="utf-8")
    line = f'license = "{expression}"'
    updated, count = re.subn(r'^license = ".*"$', line, text, count=1, flags=re.MULTILINE)
    if count != 1:
        raise InstallError(f"{MANIFEST}: no license line")
    if updated != text:
        MANIFEST.write_text(updated, encoding="utf-8", newline="\n")
        print(f"Cargo.toml: {line}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("source", type=Path, help="directory with ash/ and gasteiger/")
    parser.add_argument(
        "--layout",
        choices=("sets", "runs"),
        default="sets",
        help="sets: <charges>/<solvent>.json (default); runs: <charges>/<solvent>/params.json",
    )
    parser.add_argument(
        "--initial",
        type=Path,
        help="alpb-ff-initial.json, installed as placeholder for missing water sets",
    )
    parser.add_argument("--dest", type=Path, default=DEFAULT_DEST, help=argparse.SUPPRESS)
    parser.add_argument("--require-all", action="store_true", help="fail if a pair is missing")
    parser.add_argument("--dry-run", action="store_true", help="only print what would change")
    args = parser.parse_args(argv)
    try:
        return install(args)
    except InstallError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
