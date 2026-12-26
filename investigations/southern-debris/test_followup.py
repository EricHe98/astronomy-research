"""Focused checks for the southern debris review fixes."""
import importlib.util
import sys
import unittest
from pathlib import Path

INV = Path(__file__).resolve().parent
ROOT = INV.parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, INV / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(INV))
    spec.loader.exec_module(module)
    return module


class SouthernDebrisTest(unittest.TestCase):
    def test_tap_validator_accepts_single_column(self):
        search = load("search")
        self.assertEqual(search.validate_csv("source_id\n123\n", ["source_id"]),
                         "source_id\n123\n")
        with self.assertRaises(ValueError):
            search.validate_csv("<xml>error</xml>", ["source_id"])
        with self.assertRaises(ValueError):
            search.validate_csv("wrong\n123\n", ["source_id"])

    def test_cache_key_depends_on_query(self):
        search = load("search")
        self.assertNotEqual(search.cache_key("SELECT a"), search.cache_key("SELECT b"))
        self.assertEqual(search.cache_key("SELECT a"), search.cache_key("SELECT a"))

    def test_joint_xray_factor_is_not_product_of_marginals(self):
        sys.argv = ["followup.py", str(ROOT / "data" / "cache" / "test")]
        followup = load("followup")
        joint = followup.cv_factor([(0, 0.65, 28.0), (0, 0.43, 20.0)])
        separate = (followup.cv_factor([(0, 0.65, 28.0)])
                    * followup.cv_factor([(0, 0.43, 20.0)]))
        self.assertGreater(joint, separate)
        self.assertLess(joint, 1)

    def test_excess_scatter_grows_with_chi2(self):
        sys.argv = ["followup.py", str(ROOT / "data" / "cache" / "test")]
        followup = load("followup")
        quiet = followup.excess_rms(98.0, 104, 0.034)
        loud = followup.excess_rms(174.8, 120, 0.062)
        self.assertGreater(loud, quiet)
        # An ordering check alone passes the old inverted ppf(0.99) formula,
        # so pin the value the journal quotes for J0954.
        self.assertAlmostEqual(loud, 0.062, places=3)

    def test_post_csv_header_accepts_single_column_bytes(self):
        sys.argv = ["followup.py", str(ROOT / "data" / "cache" / "test")]
        followup = load("followup")
        self.assertTrue(followup.csv_header_ok(b"source_id\n123\n"))
        self.assertTrue(followup.csv_header_ok(b"source_id,ra\n1,2\n"))
        self.assertFalse(followup.csv_header_ok(b"<xml>error</xml>"))
        self.assertFalse(followup.csv_header_ok(b""))

    def test_accretion_efficiency_matches_rodriguez(self):
        sys.argv = ["followup.py", str(ROOT / "data" / "cache" / "test")]
        followup = load("followup")
        self.assertAlmostEqual(followup.MDOT_EFFICIENCY, 0.1 * 0.3 * 0.5 * 0.5)


if __name__ == "__main__":
    unittest.main()
