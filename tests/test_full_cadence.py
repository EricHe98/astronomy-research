"""Lightweight checks of the expanded sample and the interpretation of timing."""
from collections import Counter
import csv
import json
from pathlib import Path
import unittest

E = Path(__file__).resolve().parents[1] / "evidence"


def records(name):
    with (E / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def evidence(name):
    return json.loads((E / (name + ".json")).read_text(encoding="utf-8"))


class FullCadenceTest(unittest.TestCase):
    def test_all_exposures_accounted_for(self):
        rows = records("m13_october_selection")
        self.assertEqual(len({r["dataset"] for r in rows}), 726)
        counts = Counter(r["decision"] for r in rows)
        self.assertEqual(counts, dict(fit=719, antenna_motion=1, registration=2,
                                      edge=2, other_detector=2))
        self.assertEqual(counts, evidence("m13_october_full")["counts"])
        self.assertEqual(sum(int(r["stride8"]) for r in rows), 91)
        self.assertEqual(sum(bool(r["planes_sha256"]) for r in rows), 724)

    def test_disjoint_pilot_and_complement(self):
        def ids(name):
            data = records(name)
            unique = {r["dataset"] for r in data}
            self.assertEqual(len(unique), len(data))
            return unique
        pilot = ids("m13_G_10_lightcurve")
        rest = ids("m13_october_complement")
        both = ids("m13_october_all")
        self.assertEqual((len(pilot), len(rest), len(both)), (90, 629, 719))
        self.assertTrue(pilot.isdisjoint(rest))
        self.assertEqual(pilot | rest, both)
        self.assertEqual(both, {r["dataset"] for r in records("m13_october_selection")
                                if r["decision"] == "fit"})
        self.assertEqual(ids("m13_G_11_lightcurve"), ids("m13_november_basis"))

    def test_systematics_and_model_reversal(self):
        s = evidence("m13_error_budget")
        f = evidence("m13_october_full")
        for month, blocks, reference in [("october", 10, f["full"]["primary"]),
                                          ("november", 8, f["november"])]:
            row = s[month]
            self.assertEqual(row["blocks"], blocks)
            self.assertEqual(sum(row["bin_counts"]), reference["n"])
            self.assertEqual(len(row["bin_half_widths"]), 10)
            self.assertGreaterEqual(min(row["bin_half_widths"]), row["bin_rms"])
            self.assertAlmostEqual(row["phase"], reference["phase"], places=7)
            self.assertGreater(row["amp_envelope"], row["amp_error_floor"])
        self.assertAlmostEqual(s["phase_difference_minutes"],
                               f["november_minus_full"]["minutes"], places=6)
        self.assertLess(s["phase_difference_minutes"], 0)
        self.assertGreater(s["two_harmonic_peak_difference_minutes"], 0)
        self.assertLess(abs(s["phase_difference_minutes"]), s["phase_envelope_minutes"])


if __name__ == "__main__":
    unittest.main()
