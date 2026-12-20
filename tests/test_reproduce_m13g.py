"""Offline regression tests. Run with python -m unittest discover -s tests."""
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from scripts import reproduce_m13g as repro


class ReproductionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.run_dir = Path(tmp.name) / "run"
        repro.prepare(self.run_dir)

    def test_offline_curve_fit(self):
        repro.execute(repro.ROOT, "check_lightcurves.py")

    def test_no_fitted_outputs_in_inputs(self):
        files = {p.name for p in (self.run_dir / "evidence").iterdir()}
        self.assertEqual(files, set(repro.INPUTS))
        self.assertFalse(any("fit" in name or "decision" in name for name in files))
        with self.assertRaises(FileExistsError):
            repro.prepare(self.run_dir)

    def test_method_check_rejects_changes_but_accepts_windows_newlines(self):
        path = self.run_dir / "scripts/m13_reduce.py"
        path.write_bytes(path.read_bytes().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
        repro.verify_method(self.run_dir)
        path.write_bytes(path.read_bytes() + b"\n# changed\n")
        with self.assertRaisesRegex(ValueError, "m13_reduce"):
            repro.verify_method(self.run_dir)

    def test_comparison_rejects_changed_phase_and_failed_decision(self):
        folder = self.run_dir / "evidence"
        for name in ("m13_G_10_fit.json", "m13_G_11_fit.json",
                     "m13_nov_native_fit.json", "m13_nov_decision.json"):
            shutil.copyfile(repro.ROOT / "evidence" / name, folder / name)
        repro.compare(self.run_dir)
        path = folder / "m13_G_11_fit.json"
        fit = repro.read_json(path)
        fit["primary"]["phase"] += 0.01
        path.write_text(json.dumps(fit))
        with self.assertRaisesRegex(ValueError, "phase"):
            repro.compare(self.run_dir)
        path = folder / "m13_nov_decision.json"
        decision = repro.read_json(path)
        decision["checks"]["located"] = False
        path.write_text(json.dumps(decision))
        with self.assertRaisesRegex(ValueError, "decision"):
            repro.compare(self.run_dir)

    def test_documented_steps_are_executable_in_order(self):
        guide = (repro.ROOT / "REPRODUCE.md").read_text(encoding="utf-8")
        plan = "\n".join("python scripts/" + step for step in repro.STEPS)
        self.assertIn(plan, guide)
        for step in repro.STEPS:
            self.assertTrue((self.run_dir / "scripts" / step.split()[0]).is_file())


if __name__ == "__main__":
    unittest.main()
