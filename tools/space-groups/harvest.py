"""Collects the space-group names of the PDB archive and their operators.

Run from the repository root:

    python tools/space-groups/harvest.py --cache <directory>

For every distinct `symmetry.space_group_name_H_M` that RCSB's search
service lists, the script takes a few entries, downloads the header of each
PDB-format file, and reads the operators its `REMARK 290` records list, in
their order. That order is what `_struct_conn.ptnr2_symmetry` and the
symmetry fields of `LINK` records number. The result, `archive.lock.json`,
names the entries each list was read from. A name whose entries list
different operators is left out and printed. wwPDB archive data are available
under CC0 1.0.
"""
import argparse
import json
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOCK = HERE / "archive.lock.json"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
HEADER = "https://files.rcsb.org/header/{id}.pdb"
ATTRIBUTE = "symmetry.space_group_name_H_M"
ENTRIES_PER_NAME = 3
CANDIDATES_PER_NAME = 25
OPERATOR = re.compile(r"^REMARK 290\s+(\d+)555\s+(\S+)\s*$")


def post(body):
    request = urllib.request.Request(
        SEARCH, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        text = response.read().decode()
    return json.loads(text) if text else {}


def names():
    """Every space-group name of the archive with its number of entries."""
    body = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {"attribute": ATTRIBUTE, "operator": "exists"},
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 0},
            "facets": [
                {
                    "name": "names",
                    "aggregation_type": "terms",
                    "attribute": ATTRIBUTE,
                    "max_num_intervals": 65000,
                    "min_interval_population": 1,
                }
            ],
        },
    }
    buckets = post(body)["facets"][0]["buckets"]
    return {bucket["label"]: bucket["population"] for bucket in buckets}


def entries(name, direction):
    """Identifiers of entries with the space group `name`, by release date."""
    body = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {"attribute": ATTRIBUTE, "operator": "exact_match", "value": name},
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": CANDIDATES_PER_NAME},
            "sort": [
                {"sort_by": "rcsb_accession_info.initial_release_date", "direction": direction}
            ],
        },
    }
    return [found["identifier"] for found in post(body).get("result_set", [])]


def header(identifier, cache):
    """The header of an entry's PDB-format file, or `None` when it has none."""
    path = cache / f"{identifier.lower()}.pdb"
    if path.exists():
        return path.read_text(encoding="ascii", errors="replace")
    try:
        with urllib.request.urlopen(HEADER.format(id=identifier), timeout=60) as response:
            text = response.read().decode("ascii", errors="replace")
    except urllib.error.HTTPError as error:
        if error.code == 404:
            path.write_text("", encoding="ascii")
            return ""
        raise
    path.write_text(text, encoding="ascii")
    time.sleep(0.05)
    return text


def stated(text):
    """The space group of `CRYST1` and the operators of `REMARK 290`."""
    name = None
    operators = []
    for line in text.splitlines():
        if line.startswith("CRYST1"):
            name = line[55:66].strip()
        match = OPERATOR.match(line.rstrip())
        if match:
            if int(match.group(1)) != len(operators) + 1:
                return name, None
            operators.append(match.group(2).lower())
    return name, operators or None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="directory for downloaded headers")
    arguments = parser.parse_args()
    arguments.cache.mkdir(parents=True, exist_ok=True)
    groups = {}
    problems = []
    for name, population in sorted(names().items()):
        read = []
        # The newest entries first; the newest of all have no PDB-format file.
        for identifier in entries(name, "desc") + entries(name, "asc"):
            if any(identifier == known for known, _ in read):
                continue
            cryst1, operators = stated(header(identifier, arguments.cache) or "")
            if operators is None or cryst1 != name:
                continue
            read.append((identifier, operators))
            if len(read) == ENTRIES_PER_NAME:
                break
        lists = {tuple(operators) for _, operators in read}
        if len(lists) != 1:
            problems.append(f"{name}: {len(read)} entries, {len(lists)} operator lists")
            continue
        groups[name] = {
            "entries": [identifier for identifier, _ in read],
            "population": population,
            "operators": read[0][1],
        }
    lock = {
        "schema": 1,
        "source": "wwPDB archive: REMARK 290 of the PDB-format files of the entries named",
        "license": "CC0 1.0 (wwPDB archive data)",
        "names": SEARCH,
        "headers": HEADER,
        "groups": groups,
    }
    LOCK.write_text(json.dumps(lock, indent=1) + "\n", encoding="ascii", newline="\n")
    print(f"{len(groups)} names written")
    for problem in problems:
        print("problem:", problem)


if __name__ == "__main__":
    main()
