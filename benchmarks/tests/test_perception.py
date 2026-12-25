"""Bond order perception: equivalence tiers, classes and bounds (stdlib only)."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from kbench import known, perception  # noqa: E402
from kbench.perception import TIERS, compare, judge, same_up_to_symmetry, triage  # noqa: E402


def component(elements, bonds, charges, hydrogens, **changes):
    value = {
        "id": "X", "elements": elements, "metals": [element in ("Fe", "Zn") for element in elements],
        "bonds": bonds, "charges": charges, "hydrogens": hydrogens, "has_metal": False, "valid": True,
        "quality": None,
    }
    value.update(changes)
    return value


def facts(charges, hydrogens, orders, **changes):
    value = {"charges": charges, "hydrogens": hydrogens, "orders": orders, "unresolved": []}
    value.update(changes)
    return value


def tier(component, facts):
    reached = compare(component, facts)["tier"]
    return None if reached is None else TIERS[reached]


# Acetate: CH3-C(=O)-O(-).
ACETATE = component(["C", "C", "O", "O"], [[0, 1, 1], [1, 2, 2], [1, 3, 1]], [0, 0, 0, -1], [3, 0, 0, 0])
# Acetamide: CH3-C(=O)-NH2.
ACETAMIDE = component(["C", "C", "O", "N"], [[0, 1, 1], [1, 2, 2], [1, 3, 1]], [0, 0, 0, 0], [3, 0, 0, 2])
# A carbanion beside a ketone and a carboxylic acid:
# CH3-C(=O)-CH(-)-C(=O)-OH, atoms C0 C1 O2 C3 C4 O5 O6.
ENOLATE = component(
    ["C", "C", "O", "C", "C", "O", "O"],
    [[0, 1, 1], [1, 2, 2], [1, 3, 1], [3, 4, 1], [4, 5, 2], [4, 6, 1]],
    [0, 0, 0, -1, 0, 0, 0], [3, 0, 0, 1, 0, 0, 1],
)


class Tiers(unittest.TestCase):
    def test_equal_orders_and_charges_are_exact(self):
        self.assertEqual(tier(ACETATE, facts([0, 0, 0, -1], [3, 0, 0, 0], [1, 2, 1])), "exact")

    def test_another_double_bond_placement_with_equal_atoms_is_kekule(self):
        ring = component(["C"] * 4, [[0, 1, 2], [1, 2, 1], [2, 3, 2], [3, 0, 1]], [0] * 4, [1] * 4)
        self.assertEqual(tier(ring, facts([0] * 4, [1] * 4, [1, 2, 1, 2])), "kekule")

    def test_charge_on_the_equivalent_oxygen_is_kekule_symmetric(self):
        self.assertEqual(tier(ACETATE, facts([0, 0, -1, 0], [3, 0, 0, 0], [1, 1, 2])), "kekule-symmetric")

    def test_charge_on_another_element_with_equal_hydrogens_is_resonance(self):
        # The enolate oxygen carries the charge the dictionary draws on carbon.
        observed = facts([0, 0, -1, 0, 0, 0, 0], [3, 0, 0, 1, 0, 0, 1], [1, 1, 2, 1, 2, 1])
        self.assertEqual(tier(ENOLATE, observed), "resonance")

    def test_resonance_with_the_hydrogen_on_the_equivalent_oxygen_is_resonance_symmetric(self):
        observed = facts([0, 0, -1, 0, 0, 0, 0], [3, 0, 0, 1, 0, 1, 0], [1, 1, 2, 1, 1, 2])
        self.assertEqual(tier(ENOLATE, observed), "resonance-symmetric")

    def test_a_hydrogen_moved_between_heteroatoms_is_a_tautomer(self):
        # The imidic acid CH3-C(OH)=NH.
        self.assertEqual(tier(ACETAMIDE, facts([0, 0, 0, 0], [3, 0, 1, 1], [1, 1, 2])), "tautomer")

    def test_a_hydrogen_added_with_its_charge_is_a_protonation_state(self):
        self.assertEqual(tier(ACETATE, facts([0, 0, 0, 0], [3, 0, 0, 1], [1, 2, 1])), "protonation")
        # A hydrogen without the charge is another species.
        self.assertIsNone(tier(ACETATE, facts([0, 0, 0, -1], [3, 0, 0, 1], [1, 2, 1])))

    def test_a_hydrogen_moved_to_carbon_is_no_tautomer(self):
        # The enol CH2=C(OH)-NH2 of acetamide changes a carbon's hydrogens.
        self.assertIsNone(tier(ACETAMIDE, facts([0, 0, 0, 0], [2, 0, 1, 2], [2, 1, 1])))

    def test_another_net_charge_with_equal_hydrogens_is_no_resonance(self):
        self.assertIsNone(tier(ACETATE, facts([0, 0, 0, 0], [3, 0, 0, 0], [1, 2, 2])))

    def test_an_unresolved_atom_reaches_no_tier_unless_exact(self):
        swapped = facts([0, 0, -1, 0], [3, 0, 0, 0], [1, 1, 2], unresolved=[1])
        self.assertIsNone(tier(ACETATE, swapped))
        self.assertEqual(judge(ACETATE, swapped)["failure"], "unresolved")
        self.assertEqual(tier(ACETATE, facts([0, 0, 0, -1], [3, 0, 0, 0], [1, 2, 1], unresolved=[1])), "exact")

    def test_metals_are_compared_by_element_alone(self):
        # Fe-O-C: the metal's charge and its bond are not compared.
        complex_ = component(["Fe", "O", "C"], [[0, 1, 1], [1, 2, 1]], [2, -1, 0], [0, 0, 3], has_metal=True)
        self.assertEqual(tier(complex_, facts([0, -1, 0], [0, 0, 3], [0, 1])), "exact")
        self.assertIsNone(tier(complex_, facts([0, 0, 0], [0, 0, 3], [0, 1])))

    def test_tiers_nest_in_the_cumulative_counts(self):
        tally = perception.Tally()
        for reached in (0, 2, 2, 5, None):
            tally.add("k", {"tier": reached, "failure": None if reached in (0, 2) else "other"})
        row = tally.row("k")
        self.assertEqual(row["n"], 5)
        self.assertEqual([row["tiers"][name] for name in TIERS], [1, 1, 3, 3, 3, 4, 4])
        self.assertEqual(row["failures"], {"other": 2})

    def test_more_charged_counts_absolute_charges(self):
        zwitterion = facts([0, 1, 0, -1], [3, 0, 0, 0], [1, 1, 1])
        neutral = component(["C", "C", "O", "O"], [[0, 1, 1], [1, 2, 2], [1, 3, 1]], [0, 0, 0, 0], [3, 0, 0, 0])
        self.assertTrue(compare(neutral, zwitterion)["more_charged"])
        self.assertFalse(compare(ACETATE, facts([0, 0, -1, 0], [3, 0, 0, 0], [1, 1, 2]))["more_charged"])


    def test_higher_valence_marks_more_bonds_at_an_atom_of_equal_charge(self):
        # Thiophene, and the same atoms with both double bonds at sulfur.
        thiophene = component(["S", "C", "C", "C", "C"], [[0, 1, 1], [1, 2, 2], [2, 3, 1], [3, 4, 2], [4, 0, 1]],
                              [0] * 5, [0, 1, 1, 1, 1])
        ylide = compare(thiophene, facts([0] * 5, [0, 1, 1, 1, 1], [2, 1, 2, 1, 2]))
        self.assertEqual((TIERS[ylide["tier"]], ylide["higher_valence"]), ("kekule", True))
        ring = component(["C"] * 4, [[0, 1, 2], [1, 2, 1], [2, 3, 2], [3, 0, 1]], [0] * 4, [1] * 4)
        self.assertFalse(compare(ring, facts([0] * 4, [1] * 4, [1, 2, 1, 2]))["higher_valence"])
        # A charge-separated form has fewer bonds, not more.
        self.assertFalse(compare(ACETATE, facts([0, 1, -1, -1], [3, 0, 0, 0], [1, 1, 1]))["higher_valence"])


class Symmetry(unittest.TestCase):
    def test_labels_agree_only_up_to_a_symmetry_of_the_graph(self):
        path = [[1], [0, 2], [1, 3], [2]]
        self.assertTrue(same_up_to_symmetry(path, ["a", "b", "c", "d"], ["d", "c", "b", "a"]))
        self.assertFalse(same_up_to_symmetry(path, ["a", "b", "c", "d"], ["b", "a", "c", "d"]))
        self.assertFalse(same_up_to_symmetry(path, ["a", "b", "c", "d"], ["a", "b", "c", "c"]))

    def test_refinement_runs_to_the_fixed_point(self):
        # A label at one end of a long chain is told from one at the middle.
        count = 60
        chain = [[j for j in (i - 1, i + 1) if 0 <= j < count] for i in range(count)]
        end = ["x"] + ["c"] * (count - 1)
        other_end = ["c"] * (count - 1) + ["x"]
        near_middle = ["c"] * 29 + ["x"] + ["c"] * 30
        next_to_it = ["c"] * 28 + ["x"] + ["c"] * 31
        self.assertTrue(same_up_to_symmetry(chain, end, other_end))
        self.assertTrue(same_up_to_symmetry(chain, near_middle, ["c"] * 30 + ["x"] + ["c"] * 29))
        self.assertFalse(same_up_to_symmetry(chain, near_middle, next_to_it))


class Classes(unittest.TestCase):
    def test_component_classes(self):
        self.assertEqual(perception.component_class(ACETATE), "organic")
        self.assertEqual(perception.component_class({**ACETATE, "valid": False}), "dictionary-valence")
        self.assertEqual(perception.component_class({**ACETATE, "valid": False, "has_metal": True}), "metal")

    def test_quality_buckets(self):
        self.assertEqual([perception.bucket(value) for value in (0.0, 0.0199, 0.02, 0.0399, 0.04, 0.08, 1.0, None)],
                         ["<0.02", "<0.02", "<0.04", "<0.04", "<0.08", ">=0.08", ">=0.08", "unknown"])

    def test_failure_classes(self):
        self.assertIsNone(judge(ACETATE, facts([0, 0, -1, 0], [3, 0, 0, 0], [1, 1, 2]))["failure"])
        self.assertEqual(judge(ACETATE, facts([0, 0, 0, 0], [3, 0, 0, 1], [1, 2, 1]))["failure"], "protonation")
        self.assertEqual(judge(ACETAMIDE, facts([0, 0, 0, 0], [3, 0, 1, 1], [1, 1, 2]))["failure"], "tautomer")
        self.assertEqual(judge(ACETATE, facts([0, 0, 0, 0], [3, 0, 0, 0], [1, 2, 2]))["failure"], "other")
        self.assertEqual(judge(ACETATE, {"limit": True})["failure"], "search-limit")
        self.assertEqual(judge(ACETATE, {"error": "assign: x"})["failure"], "error")
        # A reference toolkit's timeout or exception is a failure, not a skip.
        self.assertEqual(judge(ACETATE, {"failure": "timeout"})["failure"], "error")

    def test_sample_is_deterministic_and_about_one_in_n(self):
        ids = [f"{number:03X}" for number in range(4000)]
        chosen = [identifier for identifier in ids if perception.sampled(identifier, 10)]
        self.assertEqual(chosen, [identifier for identifier in ids if perception.sampled(identifier, 10)])
        self.assertTrue(300 < len(chosen) < 500)
        self.assertTrue(all(perception.sampled(identifier, 1) for identifier in ids[:20]))


KNOWN_TOML = """
[[known]]
id = "tautomers-without-hydrogens"
task = "perception.ideal-H*"
match = ["organic|tautomer"]
verdict = "intended-policy"
reason = "Hydrogen positions are not determined"
examples = ["AAA"]
max_cases = { curated = 2, full = 9 }

[[known]]
id = "metals"
task = "perception.*"
match = ["metal|*"]
verdict = "kekule-gap"
reason = "Metal centres"
examples = ["FEX"]
max_cases = { curated = 0 }
"""


def failing(identifier, mode, kind, failure):
    return {"id": identifier, "mode": mode, "class": kind, "failure": failure}


class Bounds(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.path = Path(self.temporary.name) / "known.toml"
        self.path.write_text(KNOWN_TOML, encoding="utf-8")

    def tearDown(self):
        self.temporary.cleanup()

    def triage(self, cases, reached, tier="curated"):
        return triage(cases, reached, known.load(self.path), tier)

    def test_known_cases_within_their_bound_pass(self):
        cases = [failing("AAA", "ideal-H", "organic", "tautomer"), failing("BBB", "ideal-H+q", "organic", "tautomer")]
        summary = self.triage(cases, {"AAA": {"ideal-H"}, "BBB": {"ideal-H+q"}})
        self.assertFalse(summary["failed"])
        self.assertEqual(summary["known"]["tautomers-without-hydrogens"], {
            "verdict": "intended-policy", "cases": 2, "bound": 2})
        self.assertEqual(cases[0]["entries"], ["tautomers-without-hydrogens"])

    def test_a_case_no_entry_matches_is_new(self):
        # The entry covers modes without hydrogens only.
        summary = self.triage([failing("AAA", "ideal-H", "organic", "tautomer"),
                               failing("CCC", "ideal+H", "organic", "tautomer")],
                              {"AAA": {"ideal-H"}, "CCC": {"ideal+H"}})
        self.assertTrue(summary["failed"])
        self.assertEqual(summary["new"], [{"task": "perception.ideal+H", "signature": "organic|tautomer",
                                           "cases": 1, "examples": ["CCC"]}])

    def test_a_count_over_its_bound_fails(self):
        cases = [failing(identifier, "ideal-H", "organic", "tautomer") for identifier in ("AAA", "BBB", "CCC")]
        summary = self.triage(cases, {identifier: {"ideal-H"} for identifier in ("AAA", "BBB", "CCC")})
        self.assertEqual(summary["violations"],
                         ["tautomers-without-hydrogens: 3 cases exceed max_cases.curated = 2"])
        self.assertTrue(summary["failed"])

    def test_a_tier_without_a_bound_admits_no_case(self):
        summary = self.triage([failing("FEX", "model+H", "metal", "other")], {"FEX": {"model+H"}}, tier="full")
        self.assertEqual(summary["violations"], ["metals: no max_cases.full bound (1 cases)"])

    def test_an_example_that_passes_makes_its_entry_stale(self):
        summary = self.triage([], {"AAA": {"ideal-H"}, "FEX": {"ideal+H"}})
        self.assertEqual(summary["stale"], [
            "tautomers-without-hydrogens: example AAA no longer shows the difference",
            "metals: example FEX no longer shows the difference"])
        # An example the run did not compare, or compared only in other modes, proves nothing.
        self.assertEqual(self.triage([], {"AAA": {"ideal+H"}})["stale"], [])

    def test_bounds_only_move_down(self):
        changed = known.lower_bounds(self.path, "curated", {"tautomers-without-hydrogens": 1, "metals": 4})
        self.assertEqual(changed, ["tautomers-without-hydrogens"])
        bounds = {entry.id: entry.max_cases for entry in known.load(self.path)}
        self.assertEqual(bounds["tautomers-without-hydrogens"], {"curated": 1, "full": 9})
        self.assertEqual(bounds["metals"], {"curated": 0})


class Committed(unittest.TestCase):
    def test_known_differences_name_real_modes_classes_and_both_tiers(self):
        entries = known.load(perception.KNOWN)
        self.assertTrue(entries)
        signatures = [f"{kind}|{failure}" for kind in perception.CLASSES for failure in perception.FAILURES]
        for entry in entries:
            with self.subTest(entry=entry.id):
                self.assertTrue(entry.covers([f"perception.{mode}" for mode in perception.MODES]))
                self.assertTrue(any(known.fnmatchcase(signature, pattern)
                                    for signature in signatures for pattern in entry.match))
                self.assertEqual(sorted(entry.max_cases), ["curated", "full"])
                self.assertTrue(entry.reason.strip())

    def test_each_failing_signature_has_at_most_one_entry(self):
        entries = known.load(perception.KNOWN)
        for mode in perception.MODES:
            for kind in perception.CLASSES:
                for failure in perception.FAILURES:
                    applying = [entry.id for entry in entries
                                if entry.applies(f"perception.{mode}", f"{kind}|{failure}")]
                    self.assertLessEqual(len(applying), 1, (mode, kind, failure, applying))


class Lines(unittest.TestCase):
    def test_observer_lines_group_by_component(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "lines.jsonl"
            rows = [
                {"kind": "skipped", "id": "S", "reason": "not released"},
                {"kind": "component", "id": "A"},
                {"kind": "observation", "id": "A", "mode": "ideal+H"},
                {"kind": "observation", "id": "A", "mode": "ideal-H"},
                {"kind": "component", "id": "B"},
                {"kind": "skipped", "id": "T", "reason": "not released"},
                {"kind": "component", "id": "C"},
                {"kind": "observation", "id": "C", "mode": "model+H"},
            ]
            path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
            groups = [(None if first is None else first["id"],
                       second["id"] if first is None else [value["mode"] for value in second])
                      for first, second in perception.read_observations(path)]
        self.assertEqual(groups, [(None, "S"), ("A", ["ideal+H", "ideal-H"]), ("B", []), (None, "T"),
                                  ("C", ["model+H"])])

    def test_evaluate_counts_tiers_failures_and_reference_assignments(self):
        exact = facts([0, 0, 0, -1], [3, 0, 0, 0], [1, 2, 1])
        acid = facts([0, 0, 0, 0], [3, 0, 0, 1], [1, 2, 1])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "lines.jsonl"
            rows = [
                {"kind": "component", **ACETATE, "id": "ACT", "quality": 0.03},
                {"kind": "observation", "id": "ACT", "mode": "ideal+H", **exact, "seconds": 0.5,
                 "completeness": "Complete"},
                {"kind": "observation", "id": "ACT", "mode": "model-H", **acid, "seconds": 0.25,
                 "completeness": "Missing"},
            ]
            path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
            references = {("ACT", "ideal+H"): {"id": "ACT", "mode": "ideal+H", "failure": "timeout", "seconds": 10.0}}
            result = perception.evaluate(path, references)
        self.assertEqual(result["classes"], {"organic": 1})
        by_mode = {row["mode"]: row for row in result["kekule"]}
        self.assertEqual(by_mode["ideal+H"]["tiers"]["exact"], 1)
        self.assertEqual(by_mode["model-H"]["tiers"]["tautomer"], 0)
        self.assertEqual(by_mode["model-H"]["tiers"]["protonation"], 1)
        self.assertEqual(by_mode["model-H"]["failures"], {"protonation": 1})
        self.assertEqual(result["quality"][0]["bucket"], "<0.04")
        self.assertEqual(result["reference"][0]["rdkit"]["failures"], {"error": 1})
        self.assertEqual(result["reference_failures"], {"ideal+H": {"timeout": 1}})
        self.assertEqual(result["without_coordinates"], {mode: 1 for mode in perception.MODES
                                                         if mode not in ("ideal+H", "model-H")})
        self.assertEqual([(case["id"], case["mode"], case["failure"]) for case in result["failing"]],
                         [("ACT", "model-H", "protonation")])
        self.assertEqual(result["reached"]["ACT"], {"ideal+H", "model-H"})
        text = perception.markdown({
            **{key: value for key, value in result.items() if key not in ("failing", "reached")},
            "new": [], "known": {}, "stale": [], "violations": [], "failed": False, "tier": "curated", "version": 1,
            "seconds": 1.0, "observer_seconds": None, "jobs": 1,
            "input": {"file": "x.cif", "sha256": "0" * 64, "sha256_text": "0" * 64, "pinned": True},
            "tools": {"rdkit": "0"}, "reference_options": {}, "reference_problem": None,
        })
        self.assertEqual(result["higher_valence"][0], {"mode": "ideal+H", "class": "organic", "cases": 0,
                                                       "examples": [], "rdkit": 0})
        self.assertIn("| `model-H` | organic | 1 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 100.00 |", text)
        self.assertIn("RDKit failures in `ideal+H`: 1 timeout.", text)


if __name__ == "__main__":
    unittest.main()
