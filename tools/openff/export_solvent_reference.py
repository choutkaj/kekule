"""Record OpenFF's assignment of Rosemary's water, ions and xenon.

Run in the environment from `environment.yml`:

    python tools/openff/export_solvent_reference.py

It writes `crates/kekule-mm/tests/fixtures/solvent.json`: for each molecule
the Toolkit's rule labels and Interchange's charges and parameters. No Kekule
code takes part. The audit fixture was recorded with 3.0.0-alpha2b, whose rules
for water and ions differ; for its other molecules this script checks that the
Toolkit still assigns the rules the audit holds.
"""
import gzip
import hashlib
import importlib.metadata
import json

from common import ROOT

SOURCE = ROOT / "crates/kekule-mm/data/rosemary.offxml"
FIXTURES = ROOT / "crates/kekule-mm/tests/fixtures"
NAGL_FIXTURES = ROOT / "crates/kekule-nagl/tests/fixtures"
MOLECULES = {
    "water": "[O:1]([H:2])[H:3]",
    "water-hydrogens-first": "[H:1][O:3][H:2]",
    "lithium": "[Li+:1]",
    "sodium": "[Na+:1]",
    "potassium": "[K+:1]",
    "rubidium": "[Rb+:1]",
    "cesium": "[Cs+:1]",
    "fluoride": "[F-:1]",
    "chloride": "[Cl-:1]",
    "bromide": "[Br-:1]",
    "iodide": "[I-:1]",
    "xenon": "[Xe:1]",
}
# Audit molecules whose rules 3.0.0-rc1 replaced: chloride, sodium and water.
REPLACED = {"cid_312", "cid_923", "cid_962"}
LABELS = ("Bonds", "Angles", "ProperTorsions", "ImproperTorsions", "Constraints", "vdW")


def labels(ff, molecule):
    """The rules the Toolkit assigns, their atoms as indices of the molecule."""
    assigned = ff.label_molecules(molecule.to_topology())[0]
    return {
        handler: [
            {"atoms": list(atoms), "id": p.id, "smirks": p.smirks}
            for atoms, p in assigned.get(handler, {}).items()
        ]
        for handler in (*LABELS, "LibraryCharges")
    }


def values(collection):
    """Every parameter of an Interchange collection, with its atom maps."""
    from openff.units import unit

    units = {
        "length": unit.nanometer, "distance": unit.nanometer, "angle": unit.radian,
        "sigma": unit.nanometer, "epsilon": unit.kilojoule_per_mole,
        "k": {"Bonds": unit.kilojoule_per_mole / unit.nanometer**2,
              "Angles": unit.kilojoule_per_mole / unit.radian**2}.get(collection.type),
    }
    return [
        {
            "maps": [i + 1 for i in key.atom_indices],
            "parameters": {
                name: float(value.m_as(units[name]))
                for name, value in collection.potentials[potential].parameters.items()
            },
        }
        for key, potential in collection.key_map.items()
    ]


def canonical(handler, atoms):
    """The atoms of a label in one order, however the molecule's are numbered."""
    if handler == "ImproperTorsions":
        a, center, b, c = atoms
        return (center, *sorted((a, b, c)))
    return min(tuple(atoms), tuple(reversed(atoms)))


def check_audit(ff):
    from openff.toolkit import Molecule

    audit = json.loads(gzip.decompress((NAGL_FIXTURES / "audit.json.gz").read_bytes()))
    changed = set()
    for record in audit["records"]:
        molecule = Molecule.from_mapped_smiles(record["mapped_smiles"], allow_undefined_stereo=True)
        observed = labels(ff, molecule)
        maps = record["charge_atom_maps"]
        for handler in LABELS:
            now = {(canonical(handler, p["atoms"]), p["id"], p["smirks"]) for p in observed[handler]}
            then = {
                (canonical(handler, [maps[i] - 1 for i in p["atoms"]]), p["id"], p["smirks"])
                for p in record["assigned_parameters"][handler]
            }
            if now != then:
                changed.add(record["input"]["id"])
    if changed != REPLACED:
        raise ValueError(f"The audit's rules differ for {sorted(changed)}, not {sorted(REPLACED)}.")
    return len(audit["records"]) - len(changed)


def freeze():
    from openff.toolkit import ForceField, Molecule
    from openff.units import unit

    ff = ForceField(str(SOURCE))
    print(check_audit(ff), "audit molecules keep their rules")
    records = []
    for name, smiles in MOLECULES.items():
        molecule = Molecule.from_mapped_smiles(smiles)
        system = ff.create_interchange(molecule.to_topology())
        charges = system.collections["Electrostatics"].charges
        records.append({
            "id": name,
            "mapped_smiles": smiles,
            "labels": labels(ff, molecule),
            "charges": [
                float(q.m_as(unit.elementary_charge))
                for _, q in sorted(charges.items(), key=lambda item: item[0].atom_indices)
            ],
            "parameters": {
                handler: values(system.collections[handler])
                for handler in ("Bonds", "Angles", "Constraints", "vdW")
                if handler in system.collections
            },
        })
    return {
        "schema": 1,
        "versions": {
            package: importlib.metadata.version(package)
            for package in ("openff-toolkit", "openff-interchange")
        },
        "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "records": records,
    }


if __name__ == "__main__":
    report = freeze()
    output = FIXTURES / "solvent.json"
    output.write_text(json.dumps(report, allow_nan=False, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(len(report["records"]), "molecules recorded")
