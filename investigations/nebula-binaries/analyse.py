"""Offline analysis of the committed tables. No network, no cache.

Gaia's pipeline extracted the catalogue orbits. What happens here is the
validation: blind refits from raw transits, alias and degeneracy tests,
photocentre masses that carry the flux ratio, the nebula alignment
comparison, and the short-period nominations with their independent tests.
"""

import gzip
import json

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from models import (AlongScan, alignment, axis_angle, bootstrap, folded,
                    companion_mass, groups, harmonics, kepler_xy, mass_bounds,
                    prepare, profile_period,
                    signed_axis_angle, summarise_draws, template_test, waveform)

HERE = __import__("pathlib").Path(__file__).resolve().parent
WD_3132 = "5420219732237743104"

# Spectroscopic benchmark periods. LoTr 1 has no measured one: Tyndall et
# al. (2013) expected 1-3 years, Martinez et al. (2022) measured an
# 11.28+-0.95 yr magnetic cycle, and Bhattacharjee et al. (2025) speculated
# that the same modulation might be the orbital period.
BENCHMARKS = {
    "LoTr 5": dict(period=2689.0, error=52.0, eccentricity=0.249, k=4.630,
                   ref="Aller et al. 2018, arXiv:1801.06032; Jones et al. 2017, arXiv:1703.05096"),
    "MPA J1508-6455": dict(period=2024.0, error=22.0, eccentricity=0.38, k=17.5,
                           k_cool=8.1,
                           ref="Mousley et al. 2026, arXiv:2611.23019"),
    "LoTr 1": dict(period=None,
                   ref="Tyndall et al. 2013; Martinez et al. 2022 11.28+-0.95 yr cycle; "
                        "Bhattacharjee et al. 2025 suggest it might be orbital"),
}

# Nebula symmetry axis: theta is the acute angle to the line of sight in
# every paper below, so alignment predicts folded orbital i = theta with no
# complement. pa_axis is the projected polar axis, modulo 180 degrees.
NEBULAE = {
    "WeBo 1": dict(theta=(69.0, 78.0), pa_axis=83.0, in_test=True,
                   note="Smith et al. 2007: axis inclined by 75+-3 deg to the line of "
                        "sight; Bond et al. 2003 deprojection gives 69 deg. Slits in "
                        "Tyndall et al. 2013 put the polar axis near 83 deg, but their "
                        "slit caption and overlay disagree, so the approaching side "
                        "isn't reliably known."),
    "LoTr 5": dict(theta=(17.0, 17.0), pa_axis=55.0, pa_receding=55.0, in_test=True,
                   note="Graham et al. 2004 XSHAPE: polar axis at PA 55 deg, inclined "
                        "17 deg to the line of sight, no uncertainty, not unique. The "
                        "southwest lobe points toward us, so the receding axis is at "
                        "55 deg. Jones et al. 2017 showed 17 deg forces a "
                        "super-Chandrasekhar companion."),
    "MPA J1508-6455": dict(theta=(85.0, 90.0), pa_axis=33.0, in_test=True,
                           note="Mousley et al. 2026 SHAPE cylinder at 85-90 deg, where "
                                "90 deg is edge-on by their own mass argument. UVES slits "
                                "at 123 and 33 deg followed major and minor axes."),
    "NGC 3132": dict(theta=(15.0, 45.0), pa_axis=60.0, pa_receding=60.0, in_test=False,
                     note="Kastner et al. 2024 SMA: symmetry axis 15-45 deg to the line "
                          "of sight for the main ring, minor axis at 60 deg. De Marco "
                          "et al. 2022 give about 30 deg. The DR4 orbit circles the "
                          "wide A star, not the ionizing star, so it stays out of the "
                          "alignment test and serves as a bystander comparison."),
    "LoTr 1": dict(theta=None, pa_axis=None, in_test=False,
                   note="Tyndall et al. 2013 decline to quote an inclination; the outer "
                        "shell is almost circular, so near pole-on is qualitative only."),
}

# Identity of the moving Gaia source, primary mass range for the mass
# arithmetic, and prior status. m1 is the star that owns most of the G light
# where that is known, because the photocentre formula needs a reference.
IDENTITY = {
    "WeBo 1": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(1.0, 1.5), prior="known binary, new period",
                   note="K0 III:p Ba5 giant plus a hot star seen only in the ultraviolet "
                        "(Bond et al. 2003; Siegel et al. 2012). The 4.7 d signal is "
                        "spot rotation. No ground-based velocity study exists; Gaia RVS does."),
    "LoTr 1": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(1.0, 1.5), prior="known binary, new period",
                   note="K1 III giant plus a DAO white dwarf above 100 kK (Tyndall et "
                        "al. 2013). No barium enhancement. The 6.4 d signal is rotation."),
    "LoTr 5": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(0.9, 1.3), prior="known binary, known period",
                   note="Rapidly rotating G giant plus a hot ionizing star. Spectroscopy "
                        "covered two cycles (Aller et al. 2018)."),
    "Pa 27": dict(kind="unresolved blend, cool giant owns the optical light",
                  m1=(1.0, 1.5), prior="known binary, new period",
                  note="K0 III giant with a roughly 50 kK companion from a GALEX excess "
                       "(Bond & Zeimann 2024). DR3 already showed a 47.5 km/s velocity "
                       "range, so motion was known and the period wasn't. "
                       "Integrating Bond & Zeimann's two SED components over G gives "
                       "a hot-to-cool flux ratio near 0.14+-0.04."),
    "MPA J1508-6455": dict(kind="unresolved blend, both stars contribute",
                           m1=(0.48, 0.64), prior="known binary, known period",
                           note="sdO at 46,600 K plus a K giant supplying about half the "
                                "RVS-window flux (Mousley et al. 2026). m1 is the sdO's "
                                "Kiel mass. Mousley state a 1.2 solar-mass dynamical "
                                "value, although their own elements give about 0.88, "
                                "so the Kiel tension is nearer 2.4 sigma than three."),
    "NGC 3132": dict(kind="resolved companion, the bright A star HD 87892",
                     m1=(2.25, 2.55), prior="known wide binary, new inner period",
                     note="The catalogue entry is HD 87892, an A2V star of 2.40+-0.15 "
                          "solar masses 1.7 arcsec from the ionizing white dwarf. "
                          "De Marco et al. 2022 already inferred at least a quartet "
                          "around the white dwarf, and Sahai et al. 2023 gave the A "
                          "star a possible Kozai role, so a 992 d companion to the "
                          "bystander makes the hierarchy deeper rather than adding a "
                          "simple third body. DR4's orbital parallax also moves the "
                          "distance anchor from 754 pc to about 850 pc."),
    "Hen 2-187": dict(kind="probable ionizing star",
                      m1=(0.53, 0.66), prior="no prior binary evidence found",
                      note="O(H)7-9 ((f)) spectrum, no companion search, no velocities "
                           "(Weidmann et al. 2020). The Zanstra temperature contradicts "
                           "the spectral type and isn't used."),
    "M 3-4": dict(kind="unresolved blend or reddened ionizing star",
                  m1=(0.53, 0.66), prior="variable, no period claimed",
                  note="Continuous spectrum in Weidmann et al., highly excited bipolar "
                       "double shell (Sabin et al. 2016). The red Gaia colour may be "
                       "nebular light in RP rather than a cool star."),
    "PHRJ0755-3346": dict(kind="unresolved blend, association doubtful",
                          m1=(1.0, 1.5), prior="earlier candidate note, new period",
                          note="A 20.1 d irradiated-binary announcement never reached a "
                               "refereed paper, and Zijlstra's review omitted it because "
                               "the star may not belong to the nebula."),
    "Fr 2-2": dict(kind="resolved bright A star, nebula status unsettled",
                   m1=(1.8, 2.2), prior="no prior binary evidence found",
                   note="HD 16686, an A0 star that can't ionize a planetary nebula "
                        "alone. Frew et al. 2006 listed the nebula type as unknown."),
    "Fr 2-15": dict(kind="probable ionizing star, nebula status unsettled",
                    m1=(0.53, 0.66), prior="binary in unrefereed AS-026",
                    note="Frew et al. 2006 listed it as HII?, and the central-star "
                         "choice is disputed in unrefereed imaging. An unrefereed "
                         "DR4 anomaly list AS-026 (doi:10.5281/zenodo.24930975, "
                         "7 Dec 2026, corrected 9 Dec) already classified it as a "
                         "binary at the catalogue period."),
    "FP J1912-0331": dict(kind="probable ionizing star, very nearby",
                          m1=(0.53, 0.66), prior="no prior binary evidence found",
                          note="Intensely blue central star of a possible nebula. The "
                               "8 mas parallax puts it near 125 pc, where a 17 d "
                               "astrometric orbit is a white-dwarf binary claim that "
                               "needs velocities, not another resampling."),
    "SuWt 2": dict(kind="field binary, not the central star",
                   m1=(5.4, 5.4), prior="known binary, known period",
                   note="NSV 19992 is two A1 V stars in a 4.9 d eclipsing orbit. Jones "
                        "& Boffin 2017 showed its systemic velocity doesn't match the "
                        "nebula, so the real central star is still unidentified. The "
                        "poorly constrained outer solution describes a field system."),
    "Me 1-1": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(1.0, 1.5), prior="known composite, new period",
                   note="K bright giant sitting off the nebula centre, probably a yellow "
                        "symbiotic system (Pereira et al. 2008)."),
    "Hen 3-1312": dict(kind="unresolved blend, F supergiant spectrum",
                       m1=(1.0, 1.5), prior="known composite, new period",
                       note="F(6-7) I spectrum with emission lines that need a hot source "
                            "(Pereira 2004). DR3 already carried a roughly 15 d SB1, "
                            "so DR4's long solution replaces a short one."),
}

ACCELERATION_NOTES = {
    "Lo 8": "O(H)3 Vz central star with no binary claim. The acceleration is the "
            "strongest in the sample and the source is uncrowded.",
    "Sh 2-216": "DAO white dwarf at 95 kK in the nearest large nebula. TESS found no "
                "significant variability, and our raw fit is weak.",
    "We 1-6": "O(H)-type central star, no binary claim, weak raw fit.",
    "K 1-6": "No longer a planetary nebula: Merc et al. 2026 show interstellar gas "
             "ionized by a hot white dwarf in a hierarchical triple. The 21.3 d "
             "signal is spots on the K dwarf.",
    "Pa 161": "Composite energy distribution and contested status.",
    "BRAN 229": "Cool-companion evidence was reported but never published; the "
                "association itself is unclear.",
    "StDr Objet 2": "Possible nebula with no central-star literature at all.",
}

# Skydex PR #1641 (15 Dec 2026) overlaps 14 of our 25 nominations by Gaia
# DR4 source id: five claimed and nine in unclaimed tables. Its follow-up
# PR #1647, with amendment4_tess_test.csv, adds M 1-23, Mul 13, Th 4-10 and
# NGC 6439, for 18 across both. M 1-23 is not PM 1-23. PTB 19 was tested
# there in TESS sectors 80/91/92 and in Pan-STARRS (p=0.0045); it failed a
# stricter per-sector rule despite small phase offsets.
SKYDEX_CLAIMED = {"PHR J1007-5304", "Hen 2-112", "PTB 31", "Pa 50", "SaSt 3-166"}
SKYDEX_UNCLAIMED = {"Wray 17-59", "MPA J1240-5347", "PTB 19", "MPA J0913-5445",
                    "Hen 2-262", "SuWt 3", "M 2-42", "Terz N 7", "M 1-22"}
SKYDEX_FOLLOWUP = {"M 1-23", "Mul 13", "Th 4-10", "NGC 6439"}



def load():
    sample = pd.read_csv(HERE / "sample.csv.gz", dtype={"source_id": str, "edr3": str})
    cat = json.loads(gzip.decompress((HERE / "catalogue.json.gz").read_bytes()))
    transits = pd.read_csv(HERE / "transits.csv.gz", dtype={"source_id": str})
    velocities = pd.read_csv(HERE / "velocities.csv.gz", dtype={"source_id": str})
    return sample, cat, transits, velocities


def _rows(transits, sid):
    g = transits[transits.source_id == sid].sort_values("t")
    return g[["t", "scan_deg", "parallax_factor", "along_mas", "sigma_mas"]].to_numpy(float)


def _clean(obj):
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def rv_test(velocities, sid, period, fit=None):
    """Blind velocity peak, plus the signed Keplerian test when an orbit exists.

    The template fixes period, eccentricity and phase from astrometry, so
    only a signed amplitude and a mean are free. Its sign chooses the
    ascending node, on the q>l branch where the photocentre moves with the
    primary. Errors are rescaled by the fit chi-squared, because Gaia's
    formal velocity errors don't include giant-star jitter.
    """
    g = velocities[velocities.source_id == sid].sort_values("t")
    if len(g) < 8 or not period:
        return dict(n=len(g))
    t, y, e = g.t.to_numpy(float), g.rv.to_numpy(float), g.rv_error.to_numpy(float)
    ls = LombScargle(t, y, e)
    f, p = ls.autopower(minimum_frequency=1 / 4000, maximum_frequency=0.5,
                        samples_per_peak=10)
    out = dict(n=len(g), span=float(np.ptp(t)), blind_period=float(1 / f[np.argmax(p)]),
               blind_power=float(np.max(p)))
    if fit is None:
        beta, chi2, resid = harmonics(t, y, e, period, n_harm=1)
        out.update(k_sinusoid=float(np.hypot(beta[1], beta[2])), gamma=float(beta[0]),
                   chi2=chi2)
        return out
    x, yy = kepler_xy(t, fit["period"], fit["eccentricity"], fit["m0"], fit["t0"])
    nu = np.arctan2(yy, x)
    w = np.radians(fit["omega"])
    shape = np.cos(nu + w) + fit["eccentricity"] * np.cos(w)
    design = np.column_stack([np.ones(len(t)), shape])
    weights = 1 / e**2
    cov = np.linalg.inv((design.T * weights) @ design)
    beta = cov @ ((design.T * weights) @ y)
    resid = y - design @ beta
    chi2 = float(np.sum((resid / e) ** 2))
    chi0 = float(np.sum(((y - np.average(y, weights=weights)) / e) ** 2))
    sigma = float(np.sqrt(cov[1, 1] * max(chi2 / max(len(t) - 2, 1), 1.0)))
    flip = beta[1] < 0
    out.update(
        k_signed=float(beta[1]), k_sigma=sigma, z=float(beta[1] / sigma),
        gamma=float(beta[0]), chi0=chi0, chi2=chi2,
        resid_mad=float(1.4826 * np.median(np.abs(resid - np.median(resid)))),
        ascending_node=float((fit["node"] + (180 if flip else 0)) % 360),
        omega_primary=float((fit["omega"] + (180 if flip else 0)) % 360),
        branch_resolved=bool(abs(beta[1] / sigma) >= 3))
    return out


def predicted_k(fit):
    """Photocentre velocity semi-amplitude, km/s. A scale, not a prediction
    for either star, since light from both shrinks the wobble."""
    return float(2 * np.pi * (fit["semi_major_mas"] / fit["parallax"])
                 * np.sin(np.radians(fit["inclination"]))
                 / (fit["period"] / 365.25) * 4.74047
                 / np.sqrt(max(1 - fit["eccentricity"] ** 2, 1e-6)))


def orbits(sample, cat, transits, velocities, draws=200):
    names = sample.dropna(subset=["source_id"]).drop_duplicates("source_id")
    info = names.set_index("source_id")
    out = []
    for row in cat["dr4"]["nss_two_body_orbit"]:
        if row["solution_type"] not in ("Orbital", "OrbitalPoorlyConstrained"):
            continue
        sid, name = row["source_id"], info.loc[row["source_id"], "name"]
        rows = _rows(transits, sid)
        m = AlongScan(rows)
        p, chi = m.scan()
        best, rival = m.peaks(p, chi, np.ptp(m.t))
        blind, seeded = m.kepler(best[0]), m.kepler(row["period"])
        resampled = bootstrap(rows, blind, draws=draws, seed=7)
        same = [x for x in resampled if abs(x["period"] / blind["period"] - 1) < 0.25]
        ident = IDENTITY.get(name, {})
        # Chi-squared at the scanning-law scales, from the same periodogram.
        alias = {str(q): float(chi[np.argmin(np.abs(p - q))])
                 for q in (63.0, 182.6, 365.25, 730.5)}
        out.append(dict(
            name=name, source_id=sid, catalogue=row, blind=blind, seeded=seeded,
            scan=dict(best_period=best[0], best_chi2=best[1], rival_period=rival[0],
                      rival_chi2=rival[1], five=m.five(), alias_chi2=alias,
                      span=float(np.ptp(m.t))),
            parallax_zero=m.kepler(row["period"], fixed_parallax=0.0),
            parallax_catalogue=m.kepler(row["period"], fixed_parallax=row["parallax"]),
            draws=summarise_draws(resampled, blind),
            masses=mass_bounds(same, m1_range=ident.get("m1", (0.53, 0.66)),
                               flux_ratios=(0.0, 0.05, 0.1, 0.3, 1.0)),
            m1_range=list(ident.get("m1", (0.53, 0.66))),
            identity={k: ident.get(k) for k in ("kind", "prior", "note")},
            rv=rv_test(velocities, sid, blind["period"], blind),
            profile=profile_period(m, blind), _draws=same,
            k_photocentre=predicted_k(blind),
            source={k: info.loc[sid, k] for k in
                    ("phot_g_mean_mag", "bp_rp", "ruwe_single", "ipd_harm_single",
                     "ipd_multi_single", "pn_rad_arcsec", "pn_stat", "rel")},
            neighbours=cat["neighbours"].get(sid, []),
        ))
    return out


def accelerations(sample, cat, transits):
    info = sample.dropna(subset=["source_id"]).drop_duplicates("source_id").set_index("source_id")
    out = []
    for row in cat["dr4"]["nss_acceleration_astro"]:
        sid, name = row["source_id"], info.loc[row["source_id"], "name"]
        m = AlongScan(_rows(transits, sid))
        dt = (m.t - m.t0) / 365.25
        x = np.column_stack([m.base, dt**2 * m.s / 2, dt**2 * m.c / 2,
                             dt**3 * m.s / 6, dt**3 * m.c / 6])
        beta, *_ = np.linalg.lstsq(x / m.e[:, None], m.y / m.e, rcond=None)
        resid = m.y - x @ beta
        p, chi = m.scan()
        best, _ = m.peaks(p, chi, np.ptp(m.t))
        kep = m.kepler(best[0])
        out.append(dict(name=name, source_id=sid, catalogue=row, five=m.five(),
                        jerk_chi2=float(np.sum((resid / m.e) ** 2)),
                        acceleration=[float(beta[5]), float(beta[6])],
                        blind_kepler={k: kep[k] for k in ("period", "chi2", "score")},
                        note=ACCELERATION_NOTES.get(name, "")))
    return out


def spectroscopic(sample, cat, velocities):
    info = sample.dropna(subset=["source_id"]).drop_duplicates("source_id").set_index("source_id")
    out = []
    for row in cat["dr4"]["nss_two_body_orbit"]:
        if row["solution_type"] in ("Orbital", "OrbitalPoorlyConstrained"):
            continue
        name = info.loc[row["source_id"], "name"]
        out.append(dict(name=name, source_id=row["source_id"], catalogue=row,
                        identity={k: IDENTITY.get(name, {}).get(k)
                                  for k in ("kind", "prior", "note")},
                        rv=rv_test(velocities, row["source_id"], row.get("period"))))
    return out


def alignment_test(orbit_rows):
    by_name = {r["name"]: r for r in orbit_rows}
    pairs, detail = [], []
    rng = np.random.default_rng(3132)
    for name, neb in NEBULAE.items():
        r = by_name.get(name)
        if r is None or neb["theta"] is None:
            detail.append(dict(name=name, note=neb["note"], usable=False))
            continue
        fit, draws = r["blind"], r["draws"]
        theta_lo, theta_hi = neb["theta"]
        theta = (theta_lo + theta_hi) / 2
        # Bootstrap draws carry the orbit; the nebula range is sampled as a
        # range and its position angle gets a 5-degree sensitivity error,
        # since the papers quote no PA uncertainty.
        sampled = [[], []]
        for d in r.get("_draws", []):
            th = rng.uniform(theta_lo, theta_hi) if theta_hi > theta_lo else theta
            pa = neb["pa_axis"] + rng.normal(0, 5)
            got = axis_angle(d["inclination"], d["node"], th, pa)
            sampled[0].append(got[0]); sampled[1].append(got[1])
        branches = []
        for k, value in enumerate(axis_angle(fit["inclination"], fit["node"],
                                             theta, neb["pa_axis"])):
            v = np.array(sampled[k])
            branches.append(dict(angle=float(value),
                                 lo=float(np.percentile(v, 16)) if len(v) else None,
                                 hi=float(np.percentile(v, 84)) if len(v) else None))
        resolved = None
        if neb.get("pa_receding") is not None and r["rv"].get("branch_resolved"):
            resolved = dict(
                angle=signed_axis_angle(fit["inclination"], r["rv"]["ascending_node"],
                                        theta, neb["pa_receding"]),
                ascending_node=r["rv"]["ascending_node"], rv_z=r["rv"]["z"])
        detail.append(dict(
            name=name, usable=neb["in_test"], note=neb["note"],
            orbital_i=fit["inclination"], folded_i=float(folded(fit["inclination"])),
            node=fit["node"], theta=[theta_lo, theta_hi], pa_axis=neb["pa_axis"],
            branches=branches, resolved=resolved,
            favored=(dict(angle=signed_axis_angle(
                        fit["inclination"], r["rv"]["ascending_node"], theta,
                        neb["pa_receding"]),
                        ascending_node=r["rv"]["ascending_node"], rv_z=r["rv"]["z"])
                     if neb.get("pa_receding") is not None
                     and abs(r["rv"].get("z", 0)) >= 2 else None),
            lower_bound=float(abs(float(folded(fit["inclination"])) - theta)),
            inclination_diff=float(abs(folded(fit["inclination"]) - theta))))
        if neb["in_test"]:
            pairs.append((fit["inclination"], draws.get("inclination_lo", fit["inclination"] - 5),
                          draws.get("inclination_hi", fit["inclination"] + 5),
                          theta_lo, theta_hi))
    return dict(pairs=detail, statistic=alignment(pairs) if pairs else None)


def ngc3132(cat, transits, orbit_rows=()):
    row = next((r for r in orbit_rows if r["name"] == "NGC 3132"), None)
    wide = None
    if row:
        distance = 1000 / row["blind"]["parallax"]
        separation = 1.696 * distance  # arcsec at pc gives AU
        # A sky-plane separation isn't a semimajor axis, so this is a scale
        # for a total mass near 3.4 solar masses, not a fitted period.
        wide = dict(distance_pc=float(distance), separation_au=float(separation),
                    period_years_scale=float(np.sqrt(separation**3 / 3.4)),
                    dr3_distance_pc=754.0)
    rows = _rows(transits, WD_3132)
    m = AlongScan(rows)
    return dict(source=cat["ngc3132_wd_source"], tables={k: len(v) for k, v in cat["ngc3132_wd"].items()},
                five=m.five(), n=len(rows), span=float(np.ptp(m.t)),
                median_sigma=float(np.median(rows[:, 4])), wide=wide,
                classifier=cat["ngc3132_wd"].get("vari_classifier_feature"))


def part_a(draws=200):
    sample, cat, transits, velocities = load()
    orbit_rows = orbits(sample, cat, transits, velocities, draws=draws)
    bench = {}
    for name, ref in BENCHMARKS.items():
        r = next((x for x in orbit_rows if x["name"] == name), None)
        if r is None or ref["period"] is None:
            bench[name] = dict(ref, recovered=None,
                               catalogue_period=r["catalogue"]["period"] if r else None,
                               blind_period=r["blind"]["period"] if r else None)
        else:
            bench[name] = dict(
                ref, catalogue_period=r["catalogue"]["period"],
                blind_period=r["blind"]["period"],
                catalogue_ratio=r["catalogue"]["period"] / ref["period"],
                blind_ratio=r["blind"]["period"] / ref["period"],
                recovered=bool(abs(r["catalogue"]["period"] / ref["period"] - 1) < 0.10
                               or abs(r["blind"]["period"] / ref["period"] - 1) < 0.10))
    aligned = alignment_test(orbit_rows)
    for r in orbit_rows:
        r.pop("_draws", None)
        pr = r["profile"]
        ref = None
        if r["name"] == "MPA J1508-6455":
            model = AlongScan(_rows(transits, r["source_id"]))
            at = profile_period(model, r["blind"], [2024 / r["blind"]["period"]])
            ref = dict(dchi2=at["chi2_min"] - pr["chi2_min"], inclination=at["inclinations"][0])
        r["profile"] = {k: v for k, v in pr.items()
                        if k not in ("periods", "chi2", "inclinations")} | dict(at_2024=ref)
    return _clean(dict(
        counts=cat["counts"], jones=cat["jones"],
        census=dict(dr4={k: len(v) for k, v in cat["dr4"].items()},
                    dr3={k: len(v) for k, v in cat["dr3"].items()},
                    sensitivity={k: len(v) for k, v in cat["sensitivity"].items()}),
        benchmarks=bench, orbits=orbit_rows,
        accelerations=accelerations(sample, cat, transits),
        spectroscopic=spectroscopic(sample, cat, velocities),
        rvs_orbits=cat["dr4"].get("rvs_two_body_orbit", []),
        masses_catalogue=[r for r in cat["dr4"]["nss_masses"]
                          if r["source_id"] in {x["source_id"] for x in orbit_rows}],
        multiplicity=[r for r in cat["dr4"].get("nss_multiplicity", [])
                      if r["source_id"] in {x["source_id"] for x in orbit_rows}],
        ngc3132_wd=ngc3132(cat, transits, orbit_rows),
        alignment=aligned,
    ))


def injections():
    from models import astrometric, photometric
    sample, cat, transits, _ = load()
    cadences = [_rows(transits, sid) for sid in sorted(transits.source_id.unique())]
    astro, null = astrometric(cadences)
    visits = pd.read_csv(HERE / "visits.csv.gz", dtype={"source_id": str})
    ids = sorted(visits.source_id.unique())[::120]
    series = [prepare(visits[visits.source_id == sid][["t", "flux", "flux_error", "mag"]]
                      .to_numpy(float)) for sid in ids]
    return dict(astrometric=astro, astrometric_null=null,
                photometric=photometric(series))



# --- part B ---


def tables():
    sample = pd.read_csv(HERE / "sample.csv.gz", dtype={"source_id": str, "edr3": str})
    screen = pd.read_csv(HERE / "screen.csv.gz", dtype={"source_id": str})
    cat = json.loads(gzip.decompress((HERE / "catalogue.json.gz").read_bytes()))
    d = screen.merge(sample.dropna(subset=["source_id"]), on="source_id",
                     how="left", validate="m:1", suffixes=("", "_s"))
    eb4 = {r["source_id"] for r in cat["dr4"]["vari_eclipsing_binary"]}
    eb3 = {r["source_id"] for r in cat["dr3"]["vari_eclipsing_binary"]}
    d["in_eb4"] = d.source_id.isin(eb4)
    d["in_eb3"] = d.edr3.isin(eb3)
    d["discovery"] = ~d.in_eb4 & ~d.in_eb3 & ~d.in_jones.fillna(False).astype(bool)
    feat = {r["source_id"]: r for r in cat["dr4"]["vari_classifier_feature"]}

    def gaia_period(sid):
        r = feat.get(sid)
        if not r:
            return None
        out = {}
        for k in ("ls_frequency", "hybrid_frequency", "model_frequency"):
            if r.get(k):
                out[k] = 1 / r[k]
        return out

    d["gaia_classifier"] = d.source_id.map(gaia_period)

    def classifier_match(r):
        if not r.gaia_classifier:
            return False
        return any(abs(r.period / (p * q) - 1) < 0.01
                   for p in r.gaia_classifier.values() for q in (0.5, 1, 2))

    d["classifier_match"] = d.apply(classifier_match, axis=1)
    return d, cat


def nominations(d=None):
    if d is None:
        d, _ = tables()
    n = d[d.discovery & (d.power >= 0.20) & (d.flip_ge == 0)].copy()
    n = n.sort_values(["power", "source_id"], ascending=[False, True]).head(25)
    return n.reset_index(drop=True)


def benchmark_recovery(d, cat):
    """Did the same search recover catalogued eclipsing periods?"""
    rows = []
    eb = {r["source_id"]: 1 / r["frequency"]
          for r in cat["dr4"]["vari_eclipsing_binary"]}
    for sid, period in eb.items():
        hit = d[d.source_id == sid]
        if not len(hit):
            rows.append(dict(source_id=sid, catalogue_period=period, searched=False))
            continue
        r = hit.iloc[0]
        rows.append(dict(source_id=sid, name=r["name"], catalogue_period=period,
                         searched=True, period=float(r.period), power=float(r.power),
                         ratio=float(r.period / period),
                         recovered=bool(any(abs(r.period / (period * q) - 1) < 0.01
                                            for q in (0.5, 1, 2))),
                         exact=bool(abs(r.period / period - 1) < 0.01)))
    return rows


def _beta(r):
    return [r[f"beta{i}"] for i in range(5)]


def part_b():
    d, cat = tables()
    n = nominations(d)
    bench = benchmark_recovery(d, cat)
    external = []
    path = HERE / "external_tests.csv"
    series = pd.read_csv(path, dtype={"source_id": str, "object": str}) if path.exists() else pd.DataFrame()
    centroids = pd.read_csv(HERE / "tess_centroids.csv", dtype={"source_id": str}) if (HERE / "tess_centroids.csv").exists() else pd.DataFrame()
    crowding = pd.read_csv(HERE / "crowding.csv", dtype={"source_id": str, "target_id": str}) if (HERE / "crowding.csv").exists() else pd.DataFrame()
    visits = pd.read_csv(HERE / "visits.csv.gz", dtype={"source_id": str})
    meta = json.loads((HERE / "external.json").read_text()) if (HERE / "external.json").exists() else {}
    tess = pd.read_csv(HERE / "tess.csv.gz", dtype={"source_id": str}) if (HERE / "tess.csv.gz").exists() else pd.DataFrame()
    for _, r in n.iterrows():
        tests = []
        if len(series):
            tests = series[series.source_id == r.source_id].drop(
                columns=["source_id"]).to_dict("records")
            tests = [{k: (None if isinstance(v, float) and not np.isfinite(v) else v)
                      for k, v in x.items()} for x in tests]
        tess_result = None
        if len(tess):
            frame = tess[tess.source_id == r.source_id]
            if len(frame):
                tess_result = dict(target=tess_test(frame, r.period, _beta(r)),
                                   controls=[tess_test(frame, r.period, _beta(r), c)
                                             for c in ("control1", "control2")])
        target = [t for t in tests if t.get('target') and t.get('z') is not None]
        controls = [t for t in tests if not t.get('target') and t.get('z') is not None]
        best = max(target, key=lambda t: t["z"], default=None)
        external.append(dict(
            source_id=r.source_id, name=r["name"], png=r.png, period=float(r.period),
            power=float(r.power), flip_max=float(r.flip_max), n_visits=int(r.n),
            amp1=float(r.amp1), amp2=float(r.amp2), resid_mad=float(r.resid_mad),
            g=float(r.phot_g_mean_mag) if np.isfinite(r.phot_g_mean_mag) else None,
            bp_rp=float(r.bp_rp) if np.isfinite(r.bp_rp) else None,
            pn_stat=r.pn_stat if isinstance(r.pn_stat, str) else None,
            classifier_match=bool(r.classifier_match),
            gaia_classifier=r.gaia_classifier,
            beta=_beta(r), tests=tests,
            best_target=best,
            max_control_z=float(max((t["z"] for t in controls), default=np.nan))
            if controls else None,
            tess=tess_result,
            centroids=(centroids[centroids.source_id == r.source_id]
                       .drop(columns=["source_id"]).to_dict("records")
                       if len(centroids) else []),
            crowding=(lambda v: dict(
                n_brighter_63=int(((v.sep_arcsec > 1) & (v.phot_rp_mean_mag < 17.5)).sum()),
                nearest=(v[v.sep_arcsec > 1].nsmallest(1, "sep_arcsec")
                         .to_dict("records") or [None])[0]) if len(v) else None)(
                crowding[crowding.target_id == r.source_id] if len(crowding) else crowding),
            double_period=double_period(visits, r),
            skydex=("claimed" if r["name"] in SKYDEX_CLAIMED else
                    "unclaimed table" if r["name"] in SKYDEX_UNCLAIMED else
                    "follow-up #1647" if r["name"] in SKYDEX_FOLLOWUP else "not listed"),
            promoted=bool(
                (best and best["z"] >= 4 and best["alpha"] > 0
                 and (not controls or best["z"] > max(t["z"] for t in controls)))
                or (tess_result and tess_result["target"].get("z", 0) >= 4
                    and tess_result["target"].get("alpha", 0) > 0
                    and all(tess_result["target"]["z"] > c.get("z", -99)
                            for c in tess_result["controls"]))),
        ))
    return dict(
        screened=int(len(d)), discovery=int(d.discovery.sum()),
        excluded=dict(eb4=int(d.in_eb4.sum()), eb3=int(d.in_eb3.sum()),
                      jones=int(d.in_jones.fillna(False).sum())),
        nominated_total=int((d.discovery & (d.power >= 0.20) & (d.flip_ge == 0)).sum()),
        power_over=int((d.discovery & (d.power >= 0.20)).sum()),
        benchmarks=bench,
        benchmark_summary=dict(
            searched=sum(b["searched"] for b in bench),
            recovered=sum(b.get("recovered", False) for b in bench),
            exact=sum(b.get("exact", False) for b in bench)),
        nominations=external, external_meta=meta,
    )


def double_period(visits, r):
    """Irradiation at P against ellipsoidal motion at 2P, in Gaia G."""
    g = visits[visits.source_id == r.source_id]
    t, y, e = prepare(g[["t", "flux", "flux_error", "mag"]].to_numpy(float))
    _, chi_p, _ = harmonics(t, y, e, r.period, n_harm=2)
    _, chi_2p, _ = harmonics(t, y, e, 2 * r.period, n_harm=4)
    return dict(chi2_p=float(chi_p), chi2_2p=float(chi_2p), n=int(len(t)))


def tess_test(frame, period, beta, column="flux", odd_only=False):
    """Fixed Gaia waveform in TESS, with sector trends projected out first.

    Errors come from two-day blocks inside each sector, with the usual
    sqrt(N/(N-1)) correction. Three sectors alone can't calibrate an error
    bar, and pretending cadences are independent invents significance.
    """
    xs, ys, blocks, sectors_seen = [], [], [], []
    per_sector = []
    for sector, g in frame.groupby("sector"):
        g = g.sort_values("t_tcb")
        if len(g) < 40:
            continue
        t = g.t_tcb.to_numpy(float)
        y = g[column].to_numpy(float)
        z = np.column_stack([np.ones(len(t)), (t - t.mean()) / 10,
                             g[["c1", "c2", "c3"]].to_numpy(float)])
        if odd_only:
            u = np.pi * t / period
            template = sum(beta[2*k-1] * np.cos(k*u) + beta[2*k] * np.sin(k*u)
                           for k in (1, 3))
            z = np.c_[z, np.cos(2*u), np.sin(2*u), np.cos(4*u), np.sin(4*u)]
        else:
            template = waveform(t, period, beta)
        a = np.column_stack([template, y])
        a = a - z @ np.linalg.lstsq(z, a, rcond=None)[0]
        xs.append(a[:, 0]); ys.append(a[:, 1])
        blocks += [(sector, int(q)) for q in np.floor(t / 2)]
        sectors_seen += [sector] * len(t)
    if not xs:
        return dict(n=0)
    x, y = np.concatenate(xs), np.concatenate(ys)
    _, blocks = np.unique(np.asarray(blocks), axis=0, return_inverse=True)
    sectors_seen = np.array(sectors_seen)
    if np.std(x) == 0:
        return dict(n=len(y), status="flat template after detrending")
    def fit(xx, yy, bb):
        alpha = float(xx @ yy / (xx @ xx))
        resid = yy - alpha * xx
        scores = np.array([xx[bb == s] @ resid[bb == s] for s in np.unique(bb)])
        n = len(scores)
        grouped = float(np.sqrt(np.sum(scores**2) * n / max(n - 1, 1)) / (xx @ xx))
        formal = float(np.sqrt(np.sum(resid**2) / max(len(yy) - 1, 1) / (xx @ xx)))
        return alpha, max(formal, grouped), n
    alpha, sigma, n_blocks = fit(x, y, blocks)
    for sector in np.unique(sectors_seen):
        k = sectors_seen == sector
        a_s, s_s, _ = fit(x[k], y[k], blocks[k])
        per_sector.append(dict(sector=int(sector), alpha=a_s, sigma=s_s,
                               z=float(a_s / s_s) if s_s else 0.0, n=int(k.sum())))
    return dict(n=int(len(y)), sectors=int(len(np.unique(sectors_seen))),
                blocks=int(n_blocks), alpha=alpha, sigma=sigma,
                z=float(alpha / sigma) if sigma else 0.0, per_sector=per_sector)


def rv_stress(r, velocities, rotation=None):
    """Additive RV jitter, conditional on the original astrometric phase.

    The extra variance is re-estimated after dropping each observing group.
    A rotation term is a sensitivity check, not a refit of the orbit.
    """
    from scipy.optimize import minimize_scalar
    d = velocities[velocities.source_id == r["source_id"]].sort_values("t")
    t, y, e = d[["t", "rv", "rv_error"]].to_numpy(float).T
    f = r["blind"]
    x, v = kepler_xy(t, f["period"], f["eccentricity"], f["m0"], f["t0"])
    w = np.radians(f["omega"])
    shape = np.cos(np.arctan2(v, x) + w) + f["eccentricity"] * np.cos(w)
    design = np.column_stack([np.ones(len(t)), shape])
    block = groups(t)

    def fit(mask, matrix):
        X, Y, S = matrix[mask], y[mask], e[mask]
        labels, index = np.unique(block[mask], return_inverse=True)
        n = len(labels)
        if n < 2:
            raise ValueError("At least two RV groups needed")

        def solve(jitter):
            weight = 1 / (S**2 + jitter**2)
            cov = np.linalg.inv((X.T * weight) @ X)
            beta = cov @ (X.T @ (weight * Y))
            resid = Y - X @ beta
            return np.sum(resid**2 * weight - np.log(weight)), cov, beta, resid, weight

        opt = minimize_scalar(lambda j: solve(j)[0], bounds=(0, 200), method="bounded")
        if not opt.success or opt.x > 199.99:
            raise RuntimeError("RV jitter fit did not converge inside the search range")
        _, cov, beta, resid, weight = solve(opt.x)
        influence = np.bincount(index, weights=(X @ cov[:, 1]) * resid * weight)
        sigma = np.sqrt(max(cov[1, 1], n / (n-1) * (influence @ influence)))
        return dict(k=beta[1], sigma=sigma, z=beta[1] / sigma, jitter=opt.x, groups=n)

    keep = np.ones(len(t), bool)
    check = fit(keep, design)
    check["min_abs_z_delete_group"] = min(
        abs(fit(block != k, design)["z"]) for k in np.unique(block))
    if rotation:
        angle = 2 * np.pi * t / rotation
        check["rotation_days"] = rotation
        check["with_rotation"] = fit(keep, np.c_[design, np.cos(angle), np.sin(angle)])
    return check


def mass_envelope(r, light, branch="q>l"):
    """Envelope over both primary endpoints and the central 68% f range.

    On the low branch the mass decreases as f increases. The corner values
    only define a full envelope if both roots exist across the whole grid.
    """
    lower, _, upper = r["masses"]["f_m"]
    masses = [companion_mass(f, m1, light, branch)
              for m1 in r["m1_range"] for f in (lower, upper)]
    if not np.all(np.isfinite(masses)):
        raise ValueError("A mass branch ends inside the quoted range")
    return [min(masses), max(masses)]


def rv_consistency(r, light):
    """At the point fit only, test whether one giant can explain both signals."""
    f = r["blind"]
    a = f["semi_major_mas"] / f["parallax"]
    p = f["period"] / 365.25
    k = abs(r["rv"]["k_signed"])
    k_phot = predicted_k(f)
    a1 = a * k / k_phot
    out = []
    for m1 in r["m1_range"]:
        # On q>l, the luminous star and photocentre move in the same direction.
        m2 = companion_mass(a1**3 / p**2, m1)
        beta = m2 / (m1 + m2) - a / ((m1 + m2) * p**2)**(1/3)
        assumed = companion_mass(a**3 / p**2, m1, light)
        b = assumed / (m1 + assumed)
        out.append(dict(m1=m1, m2_if_rv_literal=m2, implied_light=beta / (1-beta),
                        trial_light=light, k_trial=k_phot * b / (b - light / (1 + light))))
    return out


# Sample coordinates for PTB 19 and Gaia 4148581620758372992 (5.58 arcsec).
PTB_POS = dict(target=(269.608498622, -14.4232459971),
               neighbor=(269.60845387, -14.4247965496))


def ps1_test(ptb):
    """Retrospective localization with the same PS1 photons Skydex tested."""
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    q = pd.read_csv(HERE / "ptb19-ps1.csv")
    sky = SkyCoord(*PTB_POS["target"], unit="deg")
    site = EarthLocation.from_geodetic(-156.257*u.deg, 20.707*u.deg, 3055*u.m)
    with iers.conf.set_temp("auto_download", False):
        t = Time(q.obsTime.to_numpy(), scale="tai", format="mjd", location=site)
        q["t"] = (t.tdb + t.light_travel_time(sky)).tcb.jd - 2455197.5
    q["x"] = waveform(q.t.to_numpy(), ptb["period"], ptb["beta"])
    q["night"] = np.floor(q.obsTime)
    for name, pos in PTB_POS.items():
        m = q.star == name
        r = SkyCoord(q.ra[m].to_numpy(), q.dec[m].to_numpy(), unit="deg")
        q.loc[m, "sep"] = r.separation(SkyCoord(*pos, unit="deg")).arcsec

    def score(d):
        # Refit the band normalizations even in the leave-one-night trials.
        x = d.x - d.groupby("filterID").x.transform("mean")
        y = d.psfFlux / d.groupby("filterID").psfFlux.transform("mean") - 1
        return float((x @ y) / (x @ x))

    def block_fit(d):
        nights = d.night.unique()
        if len(nights) < 5:
            return dict(n=len(d), nights=len(nights))
        jk = [score(d[d.night != k]) for k in nights]
        return dict(n=len(d), nights=len(nights), scale=score(d),
                    sigma=np.sqrt(len(jk)-1) * np.std(jk))

    broad = (q.psfFlux > 0) & (q.sep < 1)
    clean = (broad & (q.psfQfPerfect > .9) & (q.psfFluxErr > 0)
             & (q.sep < .5) & (q.psfMajorFWHM < 2.5))
    strict = (clean & (q.psfQfPerfect > .95) & (q.psfChiSq.between(0, 3))
              & (q.sep < .3) & (q.psfMajorFWHM < 2))
    runs = {}
    for key, keep in [("positive", broad), ("clean", clean), ("strict", strict)]:
        target, neighbor = [q[keep & (q.star == star)] for star in PTB_POS]
        both = target.merge(neighbor, on=["imageID", "filterID", "obsTime"],
                            suffixes=("", "_neighbor"), validate="one_to_one")
        both["psfFlux"] /= both.psfFlux_neighbor
        runs[key] = dict(target=block_fit(target), neighbor=block_fit(neighbor),
                         differential=block_fit(both))
    return runs


def review(orbits, velocities, visits, tess, noms):
    """Retrospective sensitivities. Do not change registration or promotion."""
    by = {r["name"]: r for r in orbits}
    envelopes = {name: {str(l): mass_envelope(by[name], l) for l in (0.0, 0.1, 0.3)}
                 for name in ("WeBo 1", "LoTr 1", "LoTr 5", "Pa 27", "NGC 3132",
                              "Hen 2-187", "FP J1912-0331")}
    envelopes["Pa 27"].update({"0.14": mass_envelope(by["Pa 27"], 0.14),
                               "0.14_low": mass_envelope(by["Pa 27"], 0.14, "q<l")})
    rotation = {"WeBo 1": 4.7, "Pa 27": 7.36, "LoTr 5": 5.95,
                "NGC 3132": None, "PHRJ0755-3346": None}
    velocities_check = {n: rv_stress(by[n], velocities, rot) for n, rot in rotation.items()}
    consistency = {n: rv_consistency(by[n], 0.14) for n in ("WeBo 1", "Pa 27")}

    # At 2P, even harmonics repeat every P. Predict only the alternation
    # using Gaia and let TESS have an arbitrary P and P/2 waveform per sector.
    ptb = next(r for r in noms if r["name"] == "PTB 19")
    g = visits[visits.source_id == ptb["source_id"]]
    t, y, e = prepare(g[["t", "flux", "flux_error", "mag"]].to_numpy(float))
    beta, _, _ = harmonics(t, y, e, 2 * ptb["period"], n_harm=4)
    frames = dict(tuple(tess.groupby("source_id")))
    odd = tess_test(frames[ptb["source_id"]], ptb["period"], beta, odd_only=True)
    scores = [tess_test(frames[r["source_id"]], other["period"], other["beta"])["z"]
              for r in noms if r["source_id"] in frames
              for other in noms if r["source_id"] != other["source_id"]]
    return _clean(dict(mass_envelopes=envelopes, jitter=velocities_check,
                       velocity_closure=consistency, ptb19_alternation=odd,
                       ptb19_ps1=ps1_test(ptb),
                       other_templates=dict(n=len(scores), max_z=max(scores),
                                            count_ge4=sum(s >= 4 for s in scores))))


def assemble():
    a, b = part_a(), part_b()
    return dict(part_a=a, part_b=b, injections=injections(), retrospective=review_from_files(a, b))


def review_from_files(a, b):
    def read(file):
        return pd.read_csv(HERE / file, dtype={"source_id": str})
    return review(a["orbits"], read("velocities.csv.gz"), read("visits.csv.gz"),
                  read("tess.csv.gz"), b["nominations"])


if __name__ == "__main__":
    evidence = assemble()
    (HERE / "evidence.json").write_text(
        json.dumps(_clean(evidence), allow_nan=False, indent=1, sort_keys=True) + "\n")
    print("evidence.json written")
