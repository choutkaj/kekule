"""RDKit's bond order determination, as the facts the perception run compares.

Maintainers only: needs RDKit from `environment.yml`. Each task gives the
atoms of a component with one set of coordinates, the dictionary's
connectivity, and the dictionary's net charge, which
`rdDetermineBonds.DetermineBondOrders` requires. Every task runs in a worker
process under a time limit; a task that exceeds it, or raises, is stored as
a failure, never skipped.
"""
from __future__ import annotations

import multiprocessing
import queue
import threading
import time

FUNCTION = "rdDetermineBonds.DetermineBondOrders(mol, charge, allowChargedFragments=True, embedChiral=False)"
ORDERS = {"SINGLE": 1, "DOUBLE": 2, "TRIPLE": 3, "QUADRUPLE": 4, "ZERO": 0, "DATIVE": 0}


def tool() -> str:
    from rdkit import rdBase

    return rdBase.rdkitVersion


def __getattr__(name: str):
    if name == "TOOL":
        return tool()
    raise AttributeError(name)


def determine(task: dict) -> dict:
    """Charges and hydrogen counts of the heavy atoms and the orders of the
    bonds between them, as RDKit assigns them."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    from rdkit.Geometry import Point3D

    mol = Chem.RWMol()
    for symbol in task["symbols"]:
        atom = Chem.Atom(symbol)
        atom.SetNoImplicit(True)
        mol.AddAtom(atom)
    for a, b in task["bonds"]:
        mol.AddBond(a, b, Chem.BondType.SINGLE)
    conformer = Chem.Conformer(len(task["symbols"]))
    for index, (x, y, z) in enumerate(task["points"]):
        conformer.SetAtomPosition(index, Point3D(x, y, z))
    mol.AddConformer(conformer)
    rdDetermineBonds.DetermineBondOrders(mol, charge=task["charge"], allowChargedFragments=True, embedChiral=False)
    heavy = set(task["heavy"])
    charges, hydrogens = [], []
    for index in task["heavy"]:
        atom = mol.GetAtomWithIdx(index)
        charges.append(atom.GetFormalCharge())
        hydrogens.append(sum(1 for near in atom.GetNeighbors() if near.GetAtomicNum() == 1))
    orders = []
    for a, b in task["bonds"]:
        if a in heavy and b in heavy:
            bond = mol.GetBondBetweenAtoms(a, b)
            orders.append(ORDERS.get(str(bond.GetBondType()), -1))
    return {"charges": charges, "hydrogens": hydrogens, "orders": orders}


def serve(connection) -> None:
    """Worker process: answer tasks until the pipe closes."""
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    while True:
        try:
            task = connection.recv()
        except EOFError:
            return
        if task is None:
            return
        started = time.perf_counter()
        try:
            value = determine(task)
        except Exception as error:  # any RDKit refusal is a recorded failure
            value = {"failure": "exception", "message": f"{type(error).__name__}: {error}"[:200]}
        value["seconds"] = round(time.perf_counter() - started, 4)
        connection.send(value)


class Worker:
    """One worker process that is replaced when a task exceeds its time limit."""

    def __init__(self, context):
        self.context = context
        self.process = None
        self.connection = None

    def start(self) -> None:
        self.connection, child = self.context.Pipe()
        self.process = self.context.Process(target=serve, args=(child,), daemon=True)
        self.process.start()
        child.close()

    def stop(self) -> None:
        if self.process is not None:
            self.process.terminate()
            self.process.join()
            self.connection.close()
            self.process = None

    def run(self, task: dict, timeout: float) -> dict:
        if self.process is None or not self.process.is_alive():
            self.stop()
            self.start()
        self.connection.send(task)
        if self.connection.poll(timeout):
            try:
                return self.connection.recv()
            except EOFError:
                self.stop()
                return {"failure": "crash", "seconds": 0.0}
        died = not self.process.is_alive()
        self.stop()
        return {"failure": "crash" if died else "timeout", "seconds": timeout}


def compute(tasks, workers: int, timeout: float, report=lambda message: None) -> list[dict]:
    """The assignment or failure of every task of an iterable, in no
    particular order. Tasks are drawn as workers become free."""
    pending: queue.Queue = queue.Queue(maxsize=4 * workers)
    context = multiprocessing.get_context("spawn")
    results: list[dict] = []
    lock = threading.Lock()

    def drive() -> None:
        worker = Worker(context)
        try:
            while (task := pending.get()) is not None:
                value = worker.run({key: task[key] for key in ("symbols", "points", "bonds", "heavy", "charge")},
                                   timeout)
                with lock:
                    results.append({"id": task["id"], "mode": task["mode"], **value})
                    if len(results) % 2000 == 0:
                        report(f"{len(results)} assignments")
        finally:
            worker.stop()

    threads = [threading.Thread(target=drive) for _ in range(max(1, workers))]
    for thread in threads:
        thread.start()
    for task in tasks:
        pending.put(task)
    for _ in threads:
        pending.put(None)
    for thread in threads:
        thread.join()
    return results
