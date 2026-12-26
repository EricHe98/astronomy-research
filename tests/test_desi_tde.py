"""Offline checks for the DESI tidal-disruption negative result."""
import os
import sys
import unittest

import numpy as np
import pandas as pd

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "..", "negative-results", "desi-tde")
sys.path.insert(0, HERE)

import verify  # noqa: E402
from classify import fit  # noqa: E402
from exposures import windows  # noqa: E402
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


if __name__ == "__main__":
    unittest.main()
