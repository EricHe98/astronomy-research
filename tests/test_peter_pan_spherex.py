"""Offline unit checks for the Peter Pan SPHEREx selection and analysis.

These cover the pure functions the headline leans on: the excess predicates
and mass cuts that build the sample, the byte-range and flag bookkeeping
that builds the SPHEREx table, and the tiers, stratified permutations, PAH
index and blackbody that turn the tables into a claim. Nothing here reads
the committed tables or touches the network, so the file runs in seconds.
``investigations/peter-pan-spherex/verify.py`` owns the slower job of
rerunning the whole analysis against ``evidence.json``.
"""
import importlib.util
import math
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from astropy.io import fits

INV = Path(__file__).resolve().parents[1] / "investigations" / "peter-pan-spherex"


def load(name):
    # A unique module name keeps this investigation's ``archive.py`` from
    # colliding with the other investigations' modules during discovery,
    # and importing any of the three downloads nothing.
    spec = importlib.util.spec_from_file_location(f"peter_pan_{name}", INV / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


sample = load("sample")
archive = load("archive")
analysis = load("analysis")


class SampleSelectionTest(unittest.TestCase):
    def test_mass_cuts_are_strict_and_distance_picks_the_floor(self):
        # Every comparison is strict, and a cluster at exactly 250 or
        # 400 pc gets the shallower floor.
        self.assertFalse(sample.mass_keep(2.0, 100))
        self.assertTrue(sample.mass_keep(1.99, 100))
        self.assertTrue(sample.mass_keep(0.1, 250))
        self.assertFalse(sample.mass_keep(0.4, 251))
        self.assertTrue(sample.mass_keep(0.41, 251))
        self.assertTrue(sample.mass_keep(0.41, 400))
        self.assertFalse(sample.mass_keep(0.45, 401))
        self.assertTrue(sample.mass_keep(0.46, 401))
        kept = sample.mass_keep(np.array([0.3, 0.44, 0.46, 2.5, np.nan]), 500)
        self.assertEqual(list(kept), [False, False, True, False, False])

    def test_temperature_bins_are_right_closed(self):
        self.assertEqual(sample.teff_bin(3200), 0)
        self.assertEqual(sample.teff_bin(3200.1), 1)
        self.assertEqual(sample.teff_bin(20000), 6)
        self.assertEqual(list(sample.teff_bin([0, -100, 20001, np.nan])), [-1] * 4)
        self.assertEqual(sample.photospheric_kw3(4000), 0.22)
        self.assertTrue(math.isnan(sample.photospheric_kw3(0)))

    def test_excess_chi_measures_flux_over_the_model(self):
        self.assertEqual(sample.excess_chi(10.0, 0.1, 10.0), 0.0)
        # Twice the model flux: the excess equals the model flux, while the
        # denominator comes from the observed (doubled) flux, as documented.
        brighter = 10.0 - 2.5 * math.log10(2)
        expected = 1.0 / (2.0 * math.log(10) / 2.5 * 0.1)
        self.assertAlmostEqual(sample.excess_chi(brighter, 0.1, 10.0), expected)
        self.assertLess(sample.excess_chi(10.5, 0.1, 10.0), 0)

    def test_class_ii_wedge_and_its_brightness_limit(self):
        # H-K = 0.5 against W1-W2 = 1.0 sits inside the wedge.
        self.assertTrue(sample.class_ii(11.5, 11.0, 12.0, 11.0))
        self.assertTrue(sample.class_ii(11.5, 11.0, 13.0, 12.0))  # W1 limit is inclusive
        self.assertFalse(sample.class_ii(11.5, 11.0, 13.01, 12.01))
        self.assertFalse(sample.class_ii(11.0, 11.0, 12.0, 11.0))  # H-K of zero
        self.assertFalse(sample.class_ii(11.5, 11.0, 12.0, 11.8))  # barely red in W1-W2
        self.assertFalse(sample.class_ii(13.7, 11.0, 12.0, 11.0))  # above the wedge
        self.assertFalse(sample.class_ii(11.01, 11.0, 12.0, 11.5))  # below it
        self.assertFalse(sample.class_ii(np.nan, 11.0, 12.0, 11.0))

    def test_w3_excess_needs_every_leg(self):
        # At 4000 K the photospheric K-W3 is 0.22, so K = 10 puts the
        # photosphere at W3 = 9.78 and W3 = 8 is a large, red excess.
        self.assertTrue(sample.w3_excess(12.0, 10.0, 8.0, 0.05, 4000))
        self.assertFalse(sample.w3_excess(12.0, 10.0, 9.7, 0.05, 4000))  # not 5 sigma
        self.assertFalse(sample.w3_excess(10.9, 10.0, 8.0, 0.05, 4000))  # J-W3 under 3
        self.assertFalse(sample.w3_excess(12.0, 10.0, 8.0, 0.2, 4000))  # error cut is strict
        self.assertFalse(sample.w3_excess(12.0, 10.0, np.nan, 0.05, 4000))

    def test_w4_excess_needs_every_leg(self):
        self.assertTrue(sample.w4_excess(10.0, 6.0, 0.05, 4000))
        self.assertFalse(sample.w4_excess(10.0, 6.46, 0.05, 4000))  # K-W4 under 3.55
        self.assertFalse(sample.w4_excess(10.0, 6.0, 0.2, 4000))
        self.assertFalse(sample.w4_excess(10.0, 9.66, 0.05, 4000))  # plain photosphere
        self.assertFalse(sample.w4_excess(10.0, np.nan, 0.05, 4000))

    def test_ben_clusters_carry_ages_in_myr(self):
        clusters = sample.ben_clusters()
        self.assertEqual(len(clusters), 32)
        self.assertEqual(clusters.cg_name.nunique(), 32)
        ic348 = clusters.set_index("cg_name").loc["IC_348"]
        self.assertAlmostEqual(ic348.age_myr, 10 ** (6.43 - 6))


class ArchiveBookkeepingTest(unittest.TestCase):
    def test_flag_mask_rejects_listed_bits_but_never_the_stars(self):
        self.assertFalse(archive.flag_mask(0))
        for bit in archive.MASK_BITS:
            self.assertTrue(archive.flag_mask(1 << bit), bit)
        self.assertTrue(archive.flag_mask((1 << 12) | (1 << 21)))
        # OVERFLOW and SOURCE alone do not reject a pixel. SOURCE marks
        # pixels mapped to a known source, so masking it would remove the
        # stars the fit exists to measure.
        for bit in (1, 21):
            self.assertFalse(archive.flag_mask(1 << bit), bit)
        self.assertTrue(archive.flag_mask((1 << 21) | (1 << 10)))  # SOURCE plus HOT
        self.assertEqual(list(archive.flag_mask([0, 1 << 21, 1 << 29])),
                         [False, False, True])

    def test_spherex_export_preserves_bit_words_and_subday_times(self):
        import tempfile
        d = pd.DataFrame(dict(core_flags=[2**21, 2**21+2**12, np.nan],
                              mjd=[60800.123456, 60800.125671, 60800.16]))
        with tempfile.TemporaryDirectory() as folder:
            path = archive._write_gzip(d, Path(folder) / "test.csv.gz")
            replay = pd.read_csv(path, dtype={"core_flags":"Int64"})
        self.assertEqual(list(replay.core_flags.iloc[:2]), [2**21, 2**21+2**12])
        np.testing.assert_allclose(replay.mjd, d.mjd, rtol=0., atol=1.e-10)

    def test_propagation_applies_cos_dec_and_tolerates_missing_motion(self):
        anchor = 57388.5  # MJD of 2016.0 in this module's convention
        self.assertEqual(archive.mjd_to_year(anchor), 2016.0)
        self.assertEqual(archive.propagate(100.0, 60.0, 3600, -1800, 2016.0, anchor),
                         (100.0, 60.0))
        # One year on, 3600 mas/yr of pmra* is 0.001 degrees on the sky and
        # twice that in right ascension at dec = 60, while dec moves plainly.
        ra, dec = archive.propagate(100.0, 60.0, 3600, -1800, 2016.0, anchor + 365.25)
        self.assertAlmostEqual(ra, 100.002)
        self.assertAlmostEqual(dec, 59.9995)
        for missing in (None, np.nan, np.inf):
            self.assertEqual(
                archive.propagate(100.0, 60.0, missing, missing, 2016.0, anchor + 3652.5),
                (100.0, 60.0))

    def test_merge_spans_merges_contiguous_and_keeps_original_indices(self):
        spans = [(20, 30), (0, 10), (10, 20), (40, 45), (5, 8)]
        merged, members = archive.merge_spans(spans)
        # (10, 20) only touches its neighbours, and (5, 8) nests inside the
        # first span; the member lists are what let a caller slice the
        # fetched bytes back into the order it originally asked for.
        self.assertEqual(merged, [(0, 30), (40, 45)])
        self.assertEqual(members, [[1, 4, 2, 0], [3]])
        self.assertEqual(sorted(i for group in members for i in group), list(range(5)))
        for (a, b), group in zip(merged, members):
            for i in group:
                self.assertTrue(a <= spans[i][0] and spans[i][1] <= b)
        self.assertEqual(archive.merge_spans([]), ([], []))
        self.assertEqual(archive.merge_spans([(7, 9)]), ([(7, 9)], [[0]]))

    def test_stamp_spans_cover_one_run_per_detector_row(self):
        spans = archive.stamp_spans(1000, 10, 14, 2, 5, naxis1=100, bpp=4)
        self.assertEqual(spans, [(1000 + (y * 100 + 10) * 4, 1000 + (y * 100 + 14) * 4)
                                 for y in (2, 3, 4)])
        self.assertTrue(all(b - a == 16 for a, b in spans))

    def test_parse_header_reports_the_padded_length_at_an_offset(self):
        header = fits.Header()
        header.update(XTENSION="IMAGE", BITPIX=-32, NAXIS=2, NAXIS1=2040,
                      NAXIS2=2040)
        header["MJD-AVG"] = 61000.5
        blob = b"x" * 2880 + header.tostring().encode() + b"pixel bytes"
        parsed, length = archive.parse_header(blob, 2880)
        self.assertEqual(length, 2880)
        self.assertEqual(parsed["MJD-AVG"], 61000.5)
        self.assertEqual(parsed["NAXIS1"], 2040)
        # The padded length is what locates the data unit, so a header with
        # too many cards for one block has to report two.
        long_header = fits.Header({f"KEY{i:03d}": i for i in range(50)})
        parsed, length = archive.parse_header(long_header.tostring().encode())
        self.assertEqual((length, parsed["KEY049"]), (5760, 49))
        with self.assertRaisesRegex(ValueError, "END"):
            archive.parse_header(b"SIMPLE  =                    T".ljust(80))

    def test_hdu_size_counts_pixels_and_the_binary_table_heap(self):
        image = fits.Header(dict(XTENSION="IMAGE", BITPIX=-32, NAXIS=2,
                                 NAXIS1=2040, NAXIS2=2040))
        self.assertEqual(archive.hdu_size(image), 4 * 2040 * 2040)
        # FLAGS tiles live in the heap, so leaving PCOUNT out would put
        # every following extension at the wrong offset.
        table = fits.Header(dict(XTENSION="BINTABLE", BITPIX=8, NAXIS=2,
                                 NAXIS1=16, NAXIS2=2040, PCOUNT=12345, GCOUNT=1))
        self.assertEqual(archive.hdu_size(table), 16 * 2040 + 12345)
        self.assertEqual(archive.hdu_size(fits.Header(dict(NAXIS=0))), 0)


def comparison(effect, p=0.001, ratio=5.0, n_a=15, n_b=39):
    return dict(effect_median_a_minus_b=effect, permutation_p_stratified=p,
                effect_over_control_sigma=ratio, n_a=n_a, n_b=n_b)


class TierTest(unittest.TestCase):
    def test_established_needs_every_registered_check(self):
        head = comparison(0.4)
        strong = comparison(0.3)
        self.assertEqual(analysis.tier_for(head, 0.2, strong, strong)["tier"],
                         "Established")
        # Exactly half the headline effect still survives a sensitivity,
        # and the tier doesn't care whether the effect is positive.
        self.assertEqual(
            analysis.tier_for(head, 0.2, comparison(0.2), comparison(0.2))["tier"],
            "Established")
        self.assertEqual(
            analysis.tier_for(comparison(-0.4), -0.2,
                              comparison(-0.3), comparison(-0.3))["tier"],
            "Established")
        for name, args in (
                ("p at the boundary", (comparison(0.4, p=0.01), 0.2, strong, strong)),
                ("only 3 control sigma",
                 (comparison(0.4, ratio=3.0), 0.2, strong, strong)),
                ("pair disagrees", (head, -0.2, strong, strong)),
                ("mass check shrinks", (head, 0.2, comparison(0.19), strong)),
                ("blending check shrinks", (head, 0.2, strong, comparison(0.19))),
                ("sensitivity too small", (head, 0.2, comparison(0.3, n_a=2), strong))):
            self.assertNotEqual(analysis.tier_for(*args)["tier"], "Established", name)

    def test_lower_tiers_follow_p_and_the_agreeing_checks(self):
        head = comparison(0.4, p=0.001)
        # Tiny p alone isn't Established when the sensitivities shrink;
        # that's the shape of the committed Test A result.
        out = analysis.tier_for(head, 0.2, comparison(0.1), comparison(0.1))
        self.assertEqual((out["tier"], out["checks_agreeing"]), ("Probable", 3))
        self.assertFalse(out["checks"]["mass_survives"])
        self.assertEqual(
            analysis.tier_for(comparison(0.4, p=0.04), 0.2,
                              comparison(0.1), comparison(-0.1))["tier"],
            "Probable")
        self.assertEqual(
            analysis.tier_for(comparison(0.4, p=0.05), 0.2,
                              comparison(0.1), comparison(-0.1))["tier"],
            "Suggestive")
        self.assertEqual(
            analysis.tier_for(comparison(0.4, p=0.001), -0.2,
                              comparison(-0.1), comparison(0.1))["tier"],
            "Inconclusive")

    def test_no_effect_or_too_few_stars_is_inconclusive(self):
        strong = comparison(0.3)
        for head in (comparison(0.0), comparison(None), comparison(np.nan),
                     comparison(0.4, p=None), comparison(0.4, n_a=2),
                     comparison(0.4, n_b=2)):
            self.assertEqual(analysis.tier_for(head, 0.2, strong, strong)["tier"],
                             "Inconclusive", head)


class ReviewTest(unittest.TestCase):
    def test_held_cluster_never_enters_the_template(self):
        stars = pd.DataFrame(dict(id=list("abc"), cluster=list("xxz"),
                                  group=["old", "diskless", "diskless"],
                                  mass=[1.]*3, bp_rp=[1.]*3))
        flux = np.ones((3,len(analysis.CENT)))
        _, _, info = analysis.template_shapes(stars, flux, hold_cluster=True)
        self.assertEqual(info[0]["template_ids"], "c")
        self.assertEqual(info[1]["template_ids"], "c")
        self.assertEqual(info[2]["template_ids"], "b")

    def test_clusters_are_the_units(self):
        x = pd.DataFrame(dict(age=[15, 15, 20, 30, 35], cluster=list("aabcd"),
                              value=[4, 4, 3, 1, 0]))
        got = analysis.cluster_contrast(x, "value")
        self.assertEqual((got["total"], got["extreme"]), (6, 2))
        self.assertEqual(got, analysis.cluster_contrast(x.iloc[1:], "value"))

    def test_pair_uses_declared_matches_and_cluster_deletions(self):
        a = pd.DataFrame(dict(id=list("abc"), cluster=list("xxz"), mass=[1]*3,
                              f46=[.4, .5, -.1], rim_detected=[True, True, False],
                              template_ids=["u;w", "w", "v"]))
        b = pd.DataFrame(dict(id=list("uvw"), cluster=list("xxz"), mass=[1]*3,
                              f46=[0., .3, .3], rim_detected=[False, True, True],
                              matched_to=list("abc")))
        r = analysis.paired_control(a, b.iloc[::-1])
        self.assertEqual([r["n"], r["clusters"], r["original_shared_templates"]], [3, 2, 1])
        self.assertEqual([r["candidate_only"], r["control_only"]], [1, 1])
        self.assertAlmostEqual(r["median_difference"], .2)
        self.assertAlmostEqual(r["delete_cluster_sigma"], .35)
        with self.assertRaises(ValueError):
            analysis.paired_control(a, b.assign(cluster="x"))


class PermutationTest(unittest.TestCase):
    def test_stratification_refuses_a_pure_mass_gradient(self):
        # The measured value is the mass stratum and nothing else, while
        # the groups mostly sit at opposite ends of the mass range. The
        # median difference is the largest the values allow, so an
        # unstratified test calls it overwhelming. Shuffling labels only
        # inside a tertile can't move any value, which is exactly the
        # protection the pre-registration asked for.
        a, b, mass_a, mass_b = [], [], [], []
        for stratum, (low, n_a, n_b) in enumerate(((0.10, 2, 10), (0.40, 6, 6),
                                                    (0.70, 10, 2))):
            masses = np.linspace(low, low + 0.22, 12)
            mass_a += list(masses[:n_a]); mass_b += list(masses[n_a:])
            a += [float(stratum)] * n_a; b += [float(stratum)] * n_b
        stratified = analysis.permutation_test(a, b, mass_a, mass_b, n=2000, seed=7)
        plain = analysis.permutation_test(a, b, n=2000, seed=7)
        self.assertEqual(stratified["effect"], 2.0)
        self.assertEqual(stratified["p"], 1.0)
        self.assertEqual([(s["n_a"], s["n_b"]) for s in stratified["strata"]],
                         [(2, 10), (6, 6), (10, 2)])
        self.assertLess(plain["p"], 0.01)

    def test_stratification_still_sees_a_shift_inside_every_tertile(self):
        rng = np.random.default_rng(0)
        a, b, mass_a, mass_b = [], [], [], []
        for stratum, low in enumerate((0.10, 0.40, 0.70)):
            masses = np.linspace(low, low + 0.22, 16)
            mass_a += list(masses[::2]); mass_b += list(masses[1::2])
            b += list(stratum + rng.normal(0, 0.05, 8))
            a += list(stratum + 1.0 + rng.normal(0, 0.05, 8))
        out = analysis.permutation_test(a, b, mass_a, mass_b, n=2000, seed=7)
        self.assertAlmostEqual(out["effect"], 1.0, delta=0.1)
        self.assertLess(out["p"], 0.01)

    def test_missing_masses_and_tiny_groups_dont_invent_a_p_value(self):
        out = analysis.permutation_test([1, 2], [0, 0, 0], n=100)
        self.assertIsNone(out["p"])
        self.assertEqual(out["n_permutations"], 0)
        labels, edges = analysis._tertiles([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, np.nan])
        self.assertEqual(labels[-1], len(edges) + 1)
        self.assertEqual(len(set(labels[:-1])), 3)


class SpectrumTest(unittest.TestCase):
    def test_pah_index_is_zero_on_a_continuum_and_reads_the_bump(self):
        wave = analysis.CENT
        # A slope matters here, because the index interpolates a line
        # between the side bands rather than comparing flat levels.
        continuum = 100.0 + 10.0 * wave
        self.assertAlmostEqual(analysis.pah_index(continuum), 0.0)
        self.assertAlmostEqual(analysis.pah_index(np.full(len(wave), 50.0)), 0.0)
        bumped = continuum.copy()
        feature = (wave >= 3.22) & (wave <= 3.38)
        self.assertEqual(feature.sum(), 1)  # one 0.02-dex bin carries 3.3 um
        bumped[feature] *= 1.20
        self.assertAlmostEqual(analysis.pah_index(bumped), 0.20)
        bumped[feature] = continuum[feature] * 0.9
        self.assertAlmostEqual(analysis.pah_index(bumped), -0.10)
        holed = continuum.copy()
        holed[(wave >= 3.00) & (wave <= 3.15)] = np.nan
        self.assertTrue(math.isnan(analysis.pah_index(holed)))

    def test_blackbody_peaks_and_reddens_like_one(self):
        wave = np.linspace(0.5, 20.0, 20000)
        # The F_nu peak sits at hc / (2.82144 k T), which isn't Wien's
        # F_lambda wavelength, so mixing the two would move the rims.
        peak = wave[np.argmax(analysis.bb_nu(wave, 1000.0))]
        self.assertAlmostEqual(peak, 14387.77 / (2.821439372 * 1000.0), delta=0.01)
        self.assertLess(wave[np.argmax(analysis.bb_nu(wave, 2000.0))], peak)
        # Far down the Rayleigh-Jeans tail F_nu goes as wavelength^-2.
        self.assertAlmostEqual(analysis.bb_nu(2000.0, 1000.0)
                               / analysis.bb_nu(1000.0, 1000.0), 0.25, delta=0.002)

    def test_rim_fit_recovers_an_injected_blackbody(self):
        wave = analysis.CENT
        photosphere = 1000.0 * wave ** -2
        for temperature, amplitude in ((600.0, 150.0), (900.0, 300.0),
                                       (1400.0, 500.0)):
            flux = photosphere + amplitude * analysis.bb_nu(wave, temperature) \
                / analysis.bb_nu(4.7, temperature)
            fit = analysis.rim_fit(flux, photosphere, np.full(len(wave), 1.0),
                                   np.full(len(wave), 0.02))
            self.assertEqual(fit["rim_T"], temperature)
            self.assertAlmostEqual(fit["rim_amp_uJy"], amplitude)
            self.assertLessEqual(fit["rim_T_lo"], temperature)
            self.assertGreaterEqual(fit["rim_T_hi"], temperature)
            self.assertAlmostEqual(fit["rim_chi2"], 0.0, places=6)
        # A bare photosphere gets no rim amplitude, and a spectrum with
        # too few usable bins gets no temperature at all.
        bare = analysis.rim_fit(photosphere, photosphere, np.ones(len(wave)),
                                np.full(len(wave), 0.02))
        self.assertEqual(bare["rim_amp_uJy"], 0.0)
        sparse = np.full(len(wave), np.nan)
        sparse[:5] = photosphere[:5]
        self.assertTrue(math.isnan(analysis.rim_fit(
            sparse, photosphere, np.ones(len(wave)),
            np.full(len(wave), 0.02))["rim_T"]))

    def test_template_scale_never_looks_where_a_disk_would_show(self):
        wave = analysis.CENT
        shape = 100.0 * wave ** -2
        flux = 2.0 * shape
        flux[wave > 1.60] *= 5.0  # a huge red excess mustn't move the scale
        template, scale, scatter, n_bins = analysis.scale_template(flux, shape)
        self.assertEqual((scale, scatter), (2.0, 0.0))
        self.assertTrue(np.allclose(template, 2.0 * shape))
        self.assertEqual(n_bins, int(analysis.SCALE_BINS.sum()))

    def test_band_excess_uses_the_registered_bin_centres(self):
        wave = analysis.CENT
        template = np.full(len(wave), 100.0)
        flux = template.copy()
        flux[(wave >= 4.4) & (wave <= 5.0)] = 150.0
        flux[wave > 5.0] = 10000.0  # the 5.003 um centre stays outside f46
        self.assertEqual(analysis.band_excess(flux, template, 4.4, 5.0), 0.5)
        self.assertEqual(analysis.band_excess(template, template, 3.2, 3.8), 0.0)

    def test_synthetic_band_flux_leaves_a_flat_spectrum_alone(self):
        wave = np.linspace(2.8, 5.2, 100)
        curve = (wave, np.exp(-0.5 * ((wave - 4.0) / 0.3) ** 2))
        flat = np.full(len(analysis.CENT), 123.0)
        self.assertAlmostEqual(analysis.synthetic_band_flux(flat, curve), 123.0)


class GroupAssignmentTest(unittest.TestCase):
    def test_age_boundaries_and_test_c_exclusions(self):
        def row(**changes):
            base = dict(group="old", age=25.0, figure_status="exact",
                        in_recon=True, severely_blended=False,
                        deblended_away=False, f35=0.1, f46=0.2)
            return {**base, **changes}

        frame = pd.DataFrame([
            row(),                                   # 25 Myr is in the younger bin
            row(age=25.0001),
            row(age=10.0),
            row(figure_status="probable"),
            row(severely_blended=True),
            row(deblended_away=True),
            row(group="young", age=5.0),
            row(group="confirmed", age=45.0),
            row(group="diskless", age=45.0),
        ])
        out = analysis.assign_groups(frame)
        self.assertEqual(list(out.analysis_group),
                         ["old_10_25", "old_25plus", "old_10_25",
                          "old_reconstruction", "old_10_25", "old_10_25",
                          "young", "confirmed", "diskless"])
        # A probable match keeps its own label, while Test C removes a
        # headline star from the headline without erasing its group or
        # the reason.
        self.assertEqual(list(out.in_headline),
                         [True, True, True, False, False, False, True,
                          False, False])
        self.assertIn("severely blended", out.exclusion_reason[4])
        self.assertIn("deblended-away", out.exclusion_reason[5])


if __name__ == "__main__":
    unittest.main()
