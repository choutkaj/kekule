"""Reference energies and gradients of OpenMM's OBC2 GBSA for kekule-solvation.

Run from the repository root:

    uv run --no-project --python 3.12 --with openmm==8.6.1 python tools/gbsa-reference/generate.py

It reads the molecules, geometries and Ash charges of
crates/kekule-solvation/tests/fixtures/golden.json and writes golden-gbsa.json beside it. Radii and
screening factors are OpenMM's own, except those of bromine and iodine, to which OpenMM gives a
default of 1.5 A: they get Bondi's radii, as in kekule. The energies are those of GBSAOBCForce on
the Reference platform, in double precision.
"""

import json
from pathlib import Path

import openmm
from openmm import unit
from openmm.app import Topology, element
from openmm.app.internal.customgbforces import GBSAOBC2Force

FIXTURES = Path(__file__).parents[2] / "crates" / "kekule-solvation" / "tests" / "fixtures"
#: Bondi, J. Phys. Chem. 68, 441 (1964), in nm.
BONDI = {35: 0.185, 53: 0.198}


def standard_parameters(molecule):
    topology = Topology()
    residue = topology.addResidue("X", topology.addChain())
    atoms = [topology.addAtom(f"A{i}", element.Element.getByAtomicNumber(z), residue)
             for i, z in enumerate(molecule["elements"])]
    for i, j, *_ in molecule["bonds"]:
        topology.addBond(atoms[i], atoms[j])
    parameters = GBSAOBC2Force.getStandardParameters(topology)
    return [(BONDI.get(z, radius), screening)
            for z, (radius, screening) in zip(molecule["elements"], parameters)]


def evaluate(molecule, polar, surface):
    system = openmm.System()
    force = openmm.GBSAOBCForce()
    force.setSolventDielectric(78.5)
    force.setSoluteDielectric(1.0)
    force.setNonbondedMethod(openmm.GBSAOBCForce.NoCutoff)
    if not surface:
        force.setSurfaceAreaEnergy(0.0)
    for charge, (radius, screening) in zip(molecule["charges"], standard_parameters(molecule)):
        system.addParticle(1.0)
        force.addParticle(charge if polar else 0.0, float(radius), float(screening))
    system.addForce(force)
    platform = openmm.Platform.getPlatformByName("Reference")
    context = openmm.Context(system, openmm.VerletIntegrator(0.001), platform)
    context.setPositions(molecule["positions_nm"])
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces().value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    return energy, [[-f.x, -f.y, -f.z] for f in forces]


def main():
    molecules = json.loads((FIXTURES / "golden.json").read_text(encoding="utf-8"))
    lines = []
    for molecule in molecules:
        _, gradient = evaluate(molecule, polar=True, surface=True)
        lines.append(json.dumps({
            "id": molecule["id"],
            "energies_kj_per_mol": {
                "generalized_born": evaluate(molecule, polar=True, surface=False)[0],
                "surface": evaluate(molecule, polar=False, surface=True)[0],
            },
            "gradient_kj_per_mol_nm": gradient,
        }, separators=(",", ":")))
    text = "[\n" + ",\n".join(lines) + "\n]\n"
    (FIXTURES / "golden-gbsa.json").write_text(text, encoding="utf-8", newline="\n")
    print(f"OpenMM {openmm.version.version}: {len(lines)} molecules")


if __name__ == "__main__":
    main()
