"""Write RDKit's tautomers and standard forms of external molecules.

usage: python -I reference.py tautomers|standard-forms INPUT.tsv OUTPUT.jsonl PROCESSES
"""

import json
import sys
from multiprocessing import Pool

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize as standard

RDLogger.DisableLog("rdApp.*")
PARAMETERS = standard.CleanupParameters()


def written(molecule):
    text = Chem.MolToSmiles(molecule)
    read = Chem.MolFromSmiles(text)
    return Chem.MolToSmiles(read) if read else text


def tautomers(molecule):
    enumerator = standard.TautomerEnumerator()
    found = enumerator.Enumerate(molecule)
    return {
        "complete": str(found.status) == "Completed",
        "canonical": written(enumerator.Canonicalize(molecule)),
        "tautomers": list(found.smiles),
    }


def parent(molecule):
    """ChargeParent without the metal disconnection, which Kekule lacks."""
    molecule = standard.Reionize(standard.Normalize(molecule, PARAMETERS), PARAMETERS)
    molecule = standard.LargestFragmentChooser().choose(molecule)
    molecule = standard.Uncharger().uncharge(molecule)
    return standard.Reionize(standard.Normalize(molecule, PARAMETERS), PARAMETERS)


STEPS = {
    "normalize": lambda m: standard.Normalize(m, PARAMETERS),
    "reionize": lambda m: standard.Reionize(m, PARAMETERS),
    "neutralize": lambda m: standard.Uncharger().uncharge(m),
    "neutralize_all": lambda m: standard.Uncharger(True, True).uncharge(m),
    "salts": lambda m: standard.FragmentRemover().remove(m),
    "largest": lambda m: standard.LargestFragmentChooser().choose(m),
    "parent": parent,
}


def standard_forms(molecule):
    result = {}
    for name, step in STEPS.items():
        try:
            result[name] = written(step(molecule))
        except Exception as error:  # RDKit raises several unrelated types
            result[name] = "ERROR " + str(error).split("\n")[0]
    return result


def observe(job):
    mode, line = job
    identifier, smiles = line.split("\t")[:2]
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        result = {"error": "unreadable"}
    else:
        try:
            result = {"tautomers": tautomers, "standard-forms": standard_forms}[mode](molecule)
        except Exception as error:
            result = {"error": str(error)[:200]}
    return json.dumps({"id": identifier, "smiles": smiles, "result": result})


if __name__ == "__main__":
    mode, source, target, processes = sys.argv[1:]
    with open(source, encoding="utf-8") as file:
        jobs = [(mode, line.rstrip("\n")) for line in file if "\t" in line]
    with Pool(int(processes)) as pool, open(target, "w", encoding="utf-8", newline="\n") as file:
        for line in pool.imap(observe, jobs, chunksize=50):
            file.write(line + "\n")
