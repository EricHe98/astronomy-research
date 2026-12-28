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

from literature import ACCELERATION_NOTES, BENCHMARKS, IDENTITY, NEBULAE
from orbit import AlongScan, bootstrap, summarise_draws
from phot import harmonics, prepare, template_test
from physical import alignment, axis_angle, folded, mass_bounds

HERE = __import__("pathlib").Path(__file__).resolve().parent
WD_3132 = "5420219732237743104"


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


def rv_test(velocities, sid, period):
    g = velocities[velocities.source_id == sid].sort_values("t")
    if len(g) < 8 or not period:
        return dict(n=len(g))
    t, y, e = g.t.to_numpy(float), g.rv.to_numpy(float), g.rv_error.to_numpy(float)
    ls = LombScargle(t, y, e)
    f, p = ls.autopower(minimum_frequency=1 / 4000, maximum_frequency=0.5,
                        samples_per_peak=10)
    beta, chi2, resid = harmonics(t, y, e, period, n_harm=1)
    chi0 = float(np.sum(((y - np.average(y, weights=1 / e**2)) / e) ** 2))
    return dict(n=len(g), span=float(np.ptp(t)), blind_period=float(1 / f[np.argmax(p)]),
                blind_power=float(np.max(p)), k_sinusoid=float(np.hypot(beta[1], beta[2])),
                gamma=float(beta[0]), chi0=chi0, chi2=chi2,
                resid_mad=float(1.4826 * np.median(np.abs(resid - np.median(resid)))))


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
            rv=rv_test(velocities, sid, blind["period"]),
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
    for name, neb in NEBULAE.items():
        r = by_name.get(name)
        if r is None or neb["theta"] is None:
            detail.append(dict(name=name, note=neb["note"], usable=False))
            continue
        fit, draws = r["blind"], r["draws"]
        theta_lo, theta_hi = neb["theta"]
        detail.append(dict(
            name=name, usable=neb["in_test"], note=neb["note"],
            orbital_i=fit["inclination"], folded_i=float(folded(fit["inclination"])),
            node=fit["node"] % 180, theta=[theta_lo, theta_hi], pa_axis=neb["pa_axis"],
            axis_angle=[axis_angle(fit["inclination"], fit["node"], t, neb["pa_axis"])
                        for t in (theta_lo, (theta_lo + theta_hi) / 2, theta_hi)],
            inclination_diff=float(abs(folded(fit["inclination"])
                                       - (theta_lo + theta_hi) / 2))))
        if neb["in_test"]:
            pairs.append((fit["inclination"], draws.get("inclination_lo", fit["inclination"] - 5),
                          draws.get("inclination_hi", fit["inclination"] + 5),
                          theta_lo, theta_hi))
    return dict(pairs=detail, statistic=alignment(pairs) if pairs else None)


def ngc3132(cat, transits):
    rows = _rows(transits, WD_3132)
    m = AlongScan(rows)
    return dict(source=cat["ngc3132_wd_source"], tables={k: len(v) for k, v in cat["ngc3132_wd"].items()},
                five=m.five(), n=len(rows), span=float(np.ptp(m.t)),
                median_sigma=float(np.median(rows[:, 4])))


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
    return _clean(dict(
        counts=cat["counts"], jones=cat["jones"],
        census=dict(dr4={k: len(v) for k, v in cat["dr4"].items()},
                    dr3={k: len(v) for k, v in cat["dr3"].items()},
                    sensitivity={k: len(v) for k, v in cat["sensitivity"].items()}),
        benchmarks=bench, orbits=orbit_rows,
        accelerations=accelerations(sample, cat, transits),
        spectroscopic=spectroscopic(sample, cat, velocities),
        eclipsing=cat["dr4"]["vari_eclipsing_binary"],
        resolved_pairs=cat["dr4"]["nss_resolved_pair"],
        masses_catalogue=cat["dr4"]["nss_masses"],
        ngc3132_wd=ngc3132(cat, transits),
        alignment=alignment_test(orbit_rows),
    ))


def injections():
    from calibrate import astrometric, photometric
    sample, cat, transits, _ = load()
    cadences = [_rows(transits, sid) for sid in sorted(transits.source_id.unique())]
    astro, null = astrometric(cadences)
    visits = pd.read_csv(HERE / "visits.csv.gz", dtype={"source_id": str})
    ids = sorted(visits.source_id.unique())[::120]
    series = [prepare(visits[visits.source_id == sid][["t", "flux", "flux_error", "mag"]]
                      .to_numpy(float)) for sid in ids]
    return dict(astrometric=astro, astrometric_null=null,
                photometric=photometric(series))


if __name__ == "__main__":
    from partb import part_b
    evidence = dict(part_a=part_a(), part_b=part_b(), injections=injections())
    (HERE / "evidence.json").write_text(
        json.dumps(_clean(evidence), allow_nan=False, indent=1, sort_keys=True) + "\n")
    print("evidence.json written")
