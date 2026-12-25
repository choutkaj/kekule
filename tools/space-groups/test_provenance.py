"""Offline checks that the bundled space-group table matches its locks."""
import hashlib
import json
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path: Path) -> str:
    """The SHA-256 of a text file as the repository stores it, with LF line ends."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def rows(path: Path) -> list[list[str]]:
    lines = path.read_text(encoding="ascii").splitlines()
    return [line.split("\t") for line in lines if line and not line.startswith("#")]


class SpaceGroupProvenance(unittest.TestCase):
    def setUp(self):
        self.lock = json.loads((HERE / "settings.lock.json").read_text(encoding="utf-8"))
        self.archive = json.loads((HERE / "archive.lock.json").read_text(encoding="utf-8"))
        self.table = rows(ROOT / self.lock["output"])

    def test_the_table_and_the_archive_list_match_their_lock(self):
        self.assertEqual(digest(ROOT / self.lock["output"]), self.lock["output_sha256"])
        self.assertEqual(digest(HERE / "archive.lock.json"), self.lock["archive_sha256"])

    def test_the_table_holds_every_group_and_the_locked_number_of_settings(self):
        self.assertEqual(len(self.table), self.lock["settings"])
        self.assertTrue(all(len(row) == 5 for row in self.table))
        self.assertEqual(sorted({int(row[0]) for row in self.table}), list(range(1, 231)))

    def test_every_archive_name_is_a_setting_with_the_archive_order(self):
        def compact(name: str) -> str:
            return "".join(name.split()).lower()

        settings = {}
        for _, name, _, others, operators in self.table:
            for spelling in [name.rstrip("*").strip(), *filter(None, others.split("|"))]:
                settings[compact(spelling)] = (name.endswith("*"), operators.split(";"))
        for name, stated in self.archive["groups"].items():
            self.assertIn(compact(name), settings, name)
            used, operators = settings[compact(name)]
            self.assertTrue(used, name)
            self.assertEqual(len(operators), len(stated["operators"]), name)
            # The table writes the archive's operators in its own notation;
            # the first is the identity in both.
            self.assertEqual(operators[0], "x,y,z", name)
            self.assertEqual(stated["operators"][0].replace(" ", "").lower(), "x,y,z", name)


if __name__ == "__main__":
    unittest.main()
