"""Compare RDKit's and Kekule's tautomers or standard forms.

usage: python -I compare.py REFERENCE.jsonl KEKULE.jsonl [EXAMPLES]

RDKit canonicalizes both sides, so a difference in spelling does not count.
Every molecule that differs is counted under one class; EXAMPLES of each are
printed, shortest first.
"""

import json
import sys
from collections import Counter, defaultdict
from functools import lru_cache

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize as standard
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

RDLogger.DisableLog("rdApp.*")


@lru_cache(100_000)
def canonical(smiles):
    molecule = Chem.MolFromSmiles(smiles)
    return Chem.CanonSmiles(Chem.MolToSmiles(molecule)) if molecule else "unreadable " + smiles


@lru_cache(100_000)
def flat(smiles):
    """The canonical SMILES without stereo."""
    molecule = Chem.MolFromSmiles(smiles)
    if not molecule:
        return smiles
    Chem.RemoveStereochemistry(molecule)
    return Chem.MolToSmiles(molecule)


@lru_cache(100_000)
def skeleton(smiles):
    """Formula and connections: equal when only protons and charges moved."""
    molecule = Chem.MolFromSmiles(smiles)
    if not molecule:
        return smiles
    formula = CalcMolFormula(molecule)
    bare = Chem.RWMol(molecule)
    Chem.RemoveStereochemistry(bare)
    for atom in bare.GetAtoms():
        atom.SetFormalCharge(0)
        atom.SetNumRadicalElectrons(0)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        atom.SetIsAromatic(False)
    for bond in bare.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    return formula + Chem.MolToSmiles(bare)


def score(smiles):
    molecule = Chem.MolFromSmiles(smiles)
    return standard.TautomerEnumerator.ScoreTautomer(molecule) if molecule else None


def compare_tautomers(reference, ours):
    ours = ours["forward"]
    yield "molecules", None
    if not (reference["complete"] and ours["complete"]):
        yield "a limit was reached", None
        return
    left = {canonical(s) for s in reference["tautomers"]}
    right = {canonical(s) for s in ours["tautomers"]}
    if left == right:
        yield "set: same", None
    else:
        a, b = ({flat(s) for s in side} for side in (left, right))
        kind = "stereo only" if a == b else "RDKit has more" if a > b else "Kekule has more" if a < b else "each has others"
        yield "set: " + kind, (sorted(left - right)[:3], sorted(right - left)[:3])
    a, b = canonical(reference["canonical"]), canonical(ours["canonical"])
    if a == b:
        yield "canonical: same", None
    elif flat(a) == flat(b):
        yield "canonical: stereo only", (a, b)
    elif score(a) == score(b):
        yield "canonical: other tie break", (a, b)
    else:
        yield "canonical: other score", (a, b)


def compare_forms(reference, ours):
    yield "molecules", None
    for step, a in reference.items():
        b = canonical(ours[step])
        if a.startswith("ERROR"):
            kind = "RDKit fails"
        elif canonical(a) == b:
            kind = "same"
        elif flat(a) == flat(b):
            kind = "stereo only"
        elif skeleton(a) == skeleton(b):
            kind = "protons or charges on other atoms"
        else:
            kind = "other"
        yield f"{step}: {kind}", None if kind == "same" else (a, b)


def main(reference_path, ours_path, examples="5"):
    counts, shown = Counter(), defaultdict(list)
    with open(reference_path, encoding="utf-8") as a, open(ours_path, encoding="utf-8") as b:
        for left, right in zip(a, b, strict=True):
            left, right = json.loads(left), json.loads(right)
            assert (left["id"], left["smiles"]) == (right["id"], right["smiles"])
            errors = [side["result"].get("error") for side in (left, right)]
            if errors[0]:
                found = [("RDKit fails: " + errors[0][:60], None)]
            elif errors[1]:
                found = [("Kekule fails or skips", errors[1])]
            elif "tautomers" in left["result"]:
                found = compare_tautomers(left["result"], right["result"])
            else:
                found = compare_forms(left["result"], right["result"])
            for name, detail in found:
                counts[name] += 1
                if detail is not None:
                    shown[name].append((left["id"], left["smiles"], detail))
    for name, count in sorted(counts.items()):
        print(f"{count:8d}  {name}")
    for name, cases in sorted(shown.items()):
        print(f"\n{name}")
        for case in sorted(cases, key=lambda case: len(case[1]))[: int(examples)]:
            print("  ", *case)


if __name__ == "__main__":
    main(*sys.argv[1:])
