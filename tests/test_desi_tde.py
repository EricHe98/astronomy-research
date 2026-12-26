"""Offline checks for the DESI tidal-disruption negative result."""
import csv
import os
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "..", "negative-results", "desi-tde")
sys.path.insert(0, HERE)

import verify  # noqa: E402
from classify import fit  # noqa: E402
from exposures import build_controls, windows  # noqa: E402
from ledger import MANUAL  # noqa: E402
from spectra import measure  # noqa: E402


class DesiTdeTest(unittest.TestCase):
    def test_committed_tables_are_consistent(self):
        self.assertEqual(verify.check(), 0)

    def test_pixel_fluxes_cannot_overwrite_fastspecfit(self):
        wave = np.arange(3600.0, 9800.0, 0.8)
        flux = np.ones_like(wave)
        out = measure(wave, flux, np.ones_like(wave), 0.1,
                      np.zeros_like(wave, dtype=int))
        self.assertIn("halpha_pixel_flux", out)
        self.assertIn("hbeta_pixel_flux", out)
        self.assertNotIn("halpha_flux", out)
        self.assertNotIn("hbeta_flux", out)
        catalogue = {"halpha_flux": 10.0, "hbeta_flux": 5.0}
        self.assertEqual({**catalogue, **out}["halpha_flux"], 10.0)

    def test_template_scale_cannot_invert_a_supernova(self):
        template = np.linspace(-1.0, 1.0, 200)
        rms, scale = fit(-template, template)
        self.assertEqual(scale, 0.0)
        self.assertGreater(rms, 0.5)

    def test_missing_baseline_differs_from_no_near_observation(self):
        def curve(mjds):
            return pd.DataFrame({
                "mjd": mjds, "filtercode": "zg", "mag": 20.0,
                "magerr": 0.1, "sep": 0.5})

        distant = windows(curve(np.arange(58000.0, 58020.0)), 59600, 59600)
        self.assertEqual(distant["zg_status"], "no_near_observation")
        self.assertEqual(distant["zr_status"], "no_clean_source")

        near_only = windows(curve(np.arange(59595.0, 59605.0)), 59600, 59600)
        self.assertEqual(near_only["zg_status"], "missing_baseline")

    def test_manual_verdicts_are_keyed_by_target(self):
        with open(os.path.join(HERE, "archives.csv"), newline="") as f:
            archives = list(csv.DictReader(f))
        self.assertEqual(set(MANUAL), {int(r["targetid"]) for r in archives})
        # Ranks are small integers, so a rank-keyed table couldn't pass this.
        self.assertTrue(all(tid > 10**12 for tid in MANUAL))

    def test_controls_use_the_lead_window_code(self):
        measured = pd.DataFrame([{
            "targetid": 39628000000000001, "survey": "main", "z": 0.1,
            "target_ra": 10.0, "target_dec": 20.0,
            "min_mjd": 59600.0, "max_mjd": 59600.0}])
        mjds = list(np.arange(58000.0, 58020.0)) + [59599.0, 59601.0]
        curve = pd.DataFrame({
            "oid": 1, "mjd": mjds, "mag": [20.0] * 20 + [19.0, 19.0],
            "magerr": 0.05, "catflags": 0, "filtercode": "zg",
            "ra": 10.0, "dec": 20.0})
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "quiet-control-39628000000000001.csv")
            curve.to_csv(path, index=False)
            out = build_controls(measured, [path])
        self.assertEqual(len(out), 1)
        self.assertEqual(out.iloc[0].kind, "quiet-control")
        self.assertEqual(out.iloc[0].zg_status, "usable")
        self.assertAlmostEqual(out.iloc[0].zg_w30_excess, 1.0)


if __name__ == "__main__":
    unittest.main()
