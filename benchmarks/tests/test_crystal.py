"""Crystal symmetry: verdicts, close-pair classes and the report (stdlib only)."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from kbench.crystal import close_class, judge, markdown, summarize  # noqa: E402


def observation(**changes):
    value = {
        "path": "1abc.cif", "status": "ok", "atoms": 3, "issues": [], "links": [], "unplaced_links": [],
        "stated_space_group": "P 1 21 1",
        "crystal": {"name": "P 1 21 1", "number": 4, "operations": ["x,y,z", "-x,y+1/2,-z"]},
        "runs": [{"threads": 1, "seconds": 0.001, "digest": "a"}, {"threads": 2, "seconds": 0.002, "digest": "a"}],
        "mates": {"distance": 4.0, "atoms": 2, "pairs": 6, "heavy_pairs": 4, "closest": 2.7, "special": [],
                  "close": []},
    }
    value.update(changes)
    return value


def reference(**changes):
    value = {"path": "1abc.cif", "status": "ok", "number": 4, "order": 2, "same_operations": True, "pairs": 6,
             "heavy_pairs": 4, "closest": 2.7000000001}
    value.update(changes)
    return value


def pair(atom="A/SER 1/OG", mate="A/SER 9/OG", distance=1.9, occupancies=(1.0, 1.0)):
    return {"atom": atom, "mate": mate, "copy": "2_655", "distance": distance, "occupancies": list(occupancies)}


class Verdicts(unittest.TestCase):
    def test_an_entry_that_agrees_with_itself_and_the_reference_passes(self):
        self.assertEqual(judge(observation())["failures"], [])
        self.assertEqual(judge(observation(), reference(), compare=True)["failures"], [])

    def test_a_read_error_fails_and_is_no_crystal(self):
        verdict = judge({"path": "1abc.cif", "status": "error", "message": "The element symbol \"X\" is unknown."})
        self.assertEqual((verdict["kind"], verdict["failures"]), ("error", ["read error"]))
        self.assertEqual(verdict["message"], "The element symbol \"X\" is unknown.")

    def test_a_stated_space_group_without_a_crystal_fails(self):
        verdict = judge(observation(crystal=None))
        self.assertEqual((verdict["kind"], verdict["failures"]), ("no crystal", ["space group unread"]))
        verdict = judge(observation(crystal=None, stated_space_group=None))
        self.assertEqual((verdict["kind"], verdict["failures"]), ("no crystal", []))

    def test_links_are_placed_at_their_stated_distance(self):
        link = {"id": "metalc1", "atoms": ["A/HIS 1/NE2", "B/ZN 2/ZN"], "distance": 2.106, "stated": 2.11}
        self.assertEqual(judge(observation(links=[link]))["failures"], [])
        self.assertEqual(judge(observation(links=[{**link, "stated": 2.15}]))["failures"], ["link distance"])
        self.assertEqual(judge(observation(links=[{**link, "stated": None}]))["failures"], [])
        unplaced = observation(unplaced_links=[{"id": "metalc1", "symmetry": "9_555"}])
        self.assertEqual(judge(unplaced)["failures"], ["link unplaced"])

    def test_thread_counts_must_agree(self):
        runs = [{"threads": 1, "seconds": 0.001, "digest": "a"}, {"threads": 2, "seconds": 0.002, "digest": "b"}]
        self.assertEqual(judge(observation(runs=runs))["failures"], ["threads differ"])

    def test_every_compared_fact_has_its_failure(self):
        def failures(**changes):
            return judge(observation(), reference(**changes), compare=True)["failures"]

        self.assertEqual(failures(number=5), ["space group number"])
        self.assertEqual(failures(same_operations=False), ["operations"])
        self.assertEqual(failures(order=4), ["operations"])
        self.assertEqual(failures(pairs=8), ["pairs"])
        self.assertEqual(failures(heavy_pairs=2), ["heavy pairs"])
        self.assertEqual(failures(closest=2.71), ["closest"])
        self.assertEqual(failures(closest=None), ["closest"])
        self.assertEqual(judge(observation(), None, compare=True)["failures"], ["reference missing"])
        self.assertEqual(judge(observation(), reference(status="no crystal"), compare=True)["failures"],
                         ["reference missing"])


class ClosePairs(unittest.TestCase):
    def test_a_close_pair_takes_the_first_reason_that_explains_it(self):
        link = {"atoms": ["A/SER 9/OG", "A/SER 1/OG"], "distance": 1.9004}
        self.assertEqual(close_class(pair(), [link]), "link")
        self.assertEqual(close_class(pair(distance=1.7), [link]), "unexplained")
        self.assertEqual(close_class(pair(occupancies=(1.0, 0.5)), []), "partial occupancy")
        self.assertEqual(close_class(pair(mate="A/SER 1/OG"), []), "own image")
        self.assertEqual(close_class(pair(), []), "unexplained")

    def test_close_pairs_never_fail_an_entry(self):
        mates = {**observation()["mates"], "close": [pair(), pair(occupancies=(0.5, 0.5))]}
        verdict = judge(observation(mates=mates))
        self.assertEqual(verdict["failures"], [])
        self.assertEqual(verdict["close"], {"unexplained": 1, "partial occupancy": 1})


class Summary(unittest.TestCase):
    def test_a_summary_counts_entries_and_lists_what_fails(self):
        found_twice = [pair(), pair(atom="A/SER 9/OG", mate="A/SER 1/OG")]
        mates = {**observation()["mates"], "close": found_twice, "special": [["A/HOH 7/O", "2_555"]]}
        observations = [
            observation(mates=mates),
            observation(path="2abc.cif", crystal=None, stated_space_group=None),
            {"path": "3abc.cif", "status": "error", "message": "No complete alternate-location combination exists."},
            observation(path="4abc.cif"),
        ]
        references = {"1abc.cif": reference(), "4abc.cif": reference(path="4abc.cif", pairs=7)}
        summary = summarize(observations, references)
        self.assertEqual(summary["kinds"], {"crystal": 2, "no crystal": 1, "error": 1})
        self.assertEqual(summary["failures"], {"read error": 1, "pairs": 1})
        self.assertEqual(summary["failed"], 2)
        self.assertEqual((summary["totals"]["compared"], summary["totals"]["agreeing"]), (2, 1))
        self.assertEqual(summary["totals"]["special_position_atoms"], 1)
        self.assertEqual(summary["close"], {"unexplained": 2})
        self.assertEqual([found["path"] for found in summary["unexplained"]], ["1abc.cif"])
        report = markdown(summary)
        self.assertIn("4 entries: 2 with a crystal, 1 without, 1 not read.", report)
        self.assertIn("1 of 2 crystals agree", report)
        self.assertIn("- 4abc.cif: pairs", report)
        self.assertIn("| 1abc.cif | A/SER 1/OG | A/SER 9/OG | 2_655 | 1.900 |", report)

    def test_without_references_nothing_is_compared(self):
        summary = summarize([observation()])
        self.assertEqual((summary["failed"], summary["compared"]), (0, False))
        self.assertNotIn("Against the reference", markdown(summary))


if __name__ == "__main__":
    unittest.main()
