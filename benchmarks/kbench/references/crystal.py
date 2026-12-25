"""cctbx's crystal symmetry and neighbours, as the facts the crystal run compares.

Maintainers only: needs `cctbx-base`, which `environment.yml` does not hold
(`micromamba create -p ENV -c conda-forge python=3.12 cctbx-base`). cctbx is
used as a program: `iotbx.pdb` reads each entry's cell and space group,
`sgtbx` gives the operations, and `crystal.pair_asu_table` finds the pairs.

For every observation of the Kekule observer (`kekule-observe crystal
--sites`) this writes one JSON line: cctbx's space group for the entry, its
operations, whether Kekule's operations are the same set, and the number of
pairs of an atom of the model and an atom of another copy within the
distance, counted over the atoms Kekule read, so that both count the same
alternate locations.

Two settings make cctbx count what Kekule counts. cctbx moves a site within
`min_distance_sym_equiv` of a special position onto it and measures from
there; that distance is set to `SPECIAL_POSITION` so that sites are measured
where the entry puts them. And cctbx's table holds pairs up to a millionth
beyond the distance; pairs are counted to the distance. `listed_pairs` is
every pair of the table under an operation other than the identity; `pairs`
leaves out those beyond the distance and those whose second site is the
model's own atom: an image within `OWN_IMAGE` of the atom it is the image
of, which only atoms on or near special positions have.

    python -m kbench.references.crystal OBSERVATIONS.jsonl > REFERENCES.jsonl
"""
from __future__ import annotations

import json
import sys


# How near a special position cctbx takes a site to be on it, in ångström.
SPECIAL_POSITION = 1.0e-4
# How near its source atom an image is that atom, in ångström: Kekule's rule.
OWN_IMAGE = 0.5


def tool() -> str:
    import cctbx

    try:
        from libtbx.version import get_version

        return f"cctbx {get_version()}"
    except Exception:  # noqa: BLE001 - any cctbx without that module
        return f"cctbx {getattr(cctbx, '__version__', 'unknown')}"


def entry_symmetry(path: str):
    """The crystal symmetry iotbx reads from a PDB or mmCIF entry."""
    import iotbx.pdb

    return iotbx.pdb.input(file_name=path).crystal_symmetry()


def same_operations(group, operations: list[str]) -> bool:
    from cctbx import sgtbx

    ours = {str(sgtbx.rt_mx(text).mod_positive()) for text in operations}
    theirs = {str(operation.mod_positive()) for operation in group.all_ops()}
    return ours == theirs


def pairs(symmetry, sites: list, distance: float) -> dict:
    """The pairs of a site and a site of another copy within `distance`."""
    from cctbx import crystal
    from cctbx.array_family import flex

    settings = crystal.special_position_settings(
        symmetry, min_distance_sym_equiv=SPECIAL_POSITION, assert_min_distance_sym_equiv=False)
    cart = flex.vec3_double([tuple(site[2]) for site in sites])
    frac = symmetry.unit_cell().fractionalize(cart)
    table = settings.pair_asu_table(distance_cutoff=distance, sites_frac=frac)
    mappings = table.asu_mappings()
    hydrogen = [site[0].upper() in ("H", "D", "T") for site in sites]
    listed = count = heavy = 0
    closest = None
    unit_cell = symmetry.unit_cell()
    for i_seq, neighbours in enumerate(table.table()):
        inverse = mappings.get_rt_mx(i_seq, 0).inverse()
        site_i = frac[i_seq]
        for j_seq, groups in neighbours.items():
            for group in groups:
                for j_sym in group:
                    operation = inverse.multiply(mappings.get_rt_mx(j_seq, j_sym))
                    if operation.is_unit_mx():
                        continue
                    listed += 1
                    # A site on a special position is its own image under its
                    # site symmetry: such an image is the model's atom, not
                    # one of another copy, whichever operation names it.
                    image = operation * frac[j_seq]
                    if unit_cell.distance(image, frac[j_seq]) < OWN_IMAGE:
                        continue
                    separation = unit_cell.distance(site_i, image)
                    if separation > distance:
                        continue
                    count += 1
                    if hydrogen[i_seq] or hydrogen[j_seq]:
                        continue
                    heavy += 1
                    if closest is None or separation < closest:
                        closest = separation
    default = crystal.special_position_settings(symmetry, assert_min_distance_sym_equiv=False)
    special = sum(1 for i_seq in range(len(sites)) if default.site_symmetry(frac[i_seq]).n_matrices() > 1)
    return {"listed_pairs": listed, "pairs": count, "heavy_pairs": heavy, "closest": closest,
            "special_sites": special}


def observe(observation: dict) -> dict:
    result = {"path": observation["path"]}
    try:
        symmetry = entry_symmetry(observation["path"])
    except Exception as error:  # noqa: BLE001 - reported per entry
        return {**result, "status": "error", "message": f"{type(error).__name__}: {error}"}
    if symmetry is None or symmetry.unit_cell() is None or symmetry.space_group_info() is None:
        return {**result, "status": "no crystal"}
    info = symmetry.space_group_info()
    group = symmetry.space_group()
    result.update({
        "status": "ok",
        "symbol": str(info),
        "number": info.type().number(),
        "order": group.order_z(),
        "cell": list(symmetry.unit_cell().parameters()),
    })
    crystal = observation.get("crystal")
    if not crystal:
        return result
    result["same_operations"] = same_operations(group, crystal["operations"])
    sites = observation.get("sites")
    mates = observation.get("mates")
    if sites and mates:
        try:
            result.update(pairs(symmetry, sites, mates["distance"]))
        except Exception as error:  # noqa: BLE001 - reported per entry
            result["pairs_error"] = f"{type(error).__name__}: {error}"
    return result


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    print(json.dumps({"tool": tool()}))
    with open(argv[0], encoding="utf-8") as lines:
        for line in lines:
            if line.strip():
                print(json.dumps(observe(json.loads(line))), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
