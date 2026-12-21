"""Tests of install_parameters.py.

Run from the repository root:

    python -m unittest discover -s crates/kekule-alpb/tools -p "test_*.py"
"""

import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import install_parameters as tool

INSTALLED = tool.DEFAULT_DEST


class InstallTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        self.dest = self.tmp / "dest"
        shutil.copytree(INSTALLED, self.dest)
        self.source = self.tmp / "source"

    def put(self, charges, solvent, change=lambda data: None, layout="sets"):
        data = json.loads((INSTALLED / "ash" / "acetone.json").read_text(encoding="utf-8"))
        data["solvent"] = solvent
        data["charge_model"] = tool.CHARGE_MODELS[charges]
        data["provenance"]["sources"] = [
            f"data: solvents-{solvent} (file)",
            "objective: ...; xtb target False",
        ]
        change(data)
        if layout == "sets":
            path = self.source / charges / f"{solvent}.json"
        else:
            path = self.source / charges / solvent / "params.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
        return path

    def run_tool(self, *extra):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = tool.main([str(self.source), "--dest", str(self.dest), *extra])
        return code, out.getvalue() + err.getvalue()

    def notice(self, charges, solvent):
        """The notice of a set, with every run of white space one space."""
        text = (self.dest / charges / f"{solvent}.json.license").read_text(encoding="utf-8")
        header, body = text.split("\n\n", 1)
        return header + "\n\n" + " ".join(body.split())

    def test_sets_are_copied_with_a_notice_of_their_data(self):
        path = self.put("gasteiger", "dmso", lambda d: d["provenance"]["sources"].append(
            "data: ions-dmso (file)"))
        code, output = self.run_tool()
        self.assertEqual(code, 0, output)
        self.assertEqual((self.dest / "gasteiger" / "dmso.json").read_bytes(), path.read_bytes())
        notice = self.notice("gasteiger", "dmso")
        self.assertIn("SPDX-License-Identifier: CC-BY-4.0\n\n", notice)
        for source in ("SolProp v1.2", "DISSOLVE v1", "DISSOLVE2-ANIONS"):
            self.assertIn(source, notice)
        self.assertIn("1 installed, 49 kept", output)

    def test_runs_and_computed_targets_are_named_as_such(self):
        self.put("ash", "furan", lambda d: d["provenance"]["sources"].__setitem__(
            1, "objective: ...; xtb target True"), layout="runs")
        code, output = self.run_tool("--layout", "runs")
        self.assertEqual(code, 0, output)
        notice = self.notice("ash", "furan")
        self.assertIn("GFN2-xTB/ALPB values", notice)
        self.assertIn("no code or parameter table of xtb or tblite was copied", notice)
        self.assertIn("provisional fit", notice)

    def test_share_alike_data_make_a_share_alike_set(self):
        def water(data):
            data["globals"]["solvent_dielectric"] = 78.5
            data["provenance"]["sources"] += ["data: riniker-train (file)", "data: ions (file)"]

        self.put("ash", "water", water)
        code, output = self.run_tool()
        self.assertEqual(code, 0, output)
        notice = self.notice("ash", "water")
        self.assertIn("SPDX-License-Identifier: CC-BY-SA-4.0\n\n", notice)
        for source in ("Katzberger", "IonSolv-Aq", "DISSOLVE v1", "DISSOLVE2-ANIONS"):
            self.assertIn(source, notice)

    def test_placeholders_stand_in_for_missing_water_sets(self):
        initial = self.tmp / "alpb-ff-initial.json"
        data = json.loads((INSTALLED / "ash" / "water.json").read_text(encoding="utf-8"))
        data["name"], data["description"] = "alpb-ff-initial", "Literature values."
        data["charge_model"] = tool.CHARGE_MODELS["ash"]
        initial.write_text(json.dumps(data), encoding="utf-8")
        self.source.mkdir()
        code, output = self.run_tool("--initial", str(initial))
        self.assertEqual(code, 0, output)
        placed = json.loads((self.dest / "gasteiger" / "water.json").read_text(encoding="utf-8"))
        self.assertEqual(placed["charge_model"], "kekule.gasteiger")
        self.assertTrue(placed["description"].startswith("PLACEHOLDER, NOT FITTED"))
        self.assertIn("MIT OR Apache-2.0", self.notice("gasteiger", "water"))

    def test_wrong_sets_are_refused_and_nothing_is_written(self):
        before = (self.dest / "ash" / "acetone.json").read_bytes()
        cases = [
            lambda d: d.__setitem__("version", 3),
            lambda d: d.__setitem__("solvent", "hexane"),
            lambda d: d.__setitem__("charge_model", "kekule.gasteiger"),
            lambda d: d["provenance"].__setitem__("sources", ["data: mystery (file)"]),
            lambda d: d["provenance"].__setitem__("sources", []),
        ]
        for change in cases:
            shutil.rmtree(self.source, ignore_errors=True)
            self.put("ash", "acetone", change)
            code, output = self.run_tool()
            self.assertEqual(code, 1, output)
            self.assertIn("error:", output)
            self.assertEqual((self.dest / "ash" / "acetone.json").read_bytes(), before)

    def test_unregistered_and_missing_pairs_are_errors(self):
        self.put("ash", "ammonia")
        code, output = self.run_tool()
        self.assertEqual(code, 1, output)
        self.assertIn("no bundled set", output)
        shutil.rmtree(self.source)
        self.put("ash", "acetone")
        code, output = self.run_tool("--require-all")
        self.assertEqual(code, 1, output)
        self.assertIn("the source has no set", output)


if __name__ == "__main__":
    unittest.main()
