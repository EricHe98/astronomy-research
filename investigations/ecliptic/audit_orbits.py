"""Test explicit states against independent JPL positions and finite coadd durations."""
import csv
import hashlib
import io
import json

import numpy as np
from astropy.time import Time
import requests
from scipy.interpolate import CubicHermiteSpline

from orbit_test import (AU, OUT, T0, SUN, VSUN, AS, observer, norm, download,
                        basis_and_offsets, independent, days, predict)


def horizons(sample):
    endpoint = "https://ssd.jpl.nasa.gov/api/horizons.api"
    path = OUT / "roman_horizons.json"
    if path.exists():
        cache = json.loads(path.read_text())
        if not np.allclose(cache["tdb_jd"], sample.tdb.jd, rtol=0, atol=1e-8):
            raise ValueError("Wrong ephemeris epochs")
        return np.asarray(cache["states"])
    params = dict(format="json", COMMAND="'-211'", CENTER="'500@0'", EPHEM_TYPE="VECTORS",
                  REF_PLANE="FRAME", OUT_UNITS="KM-S", VEC_TABLE="2", CSV_FORMAT="YES",
                  TLIST="'" + ", ".join(f"{jd:.10f}" for jd in sample.tdb.jd) + "'")
    r = requests.get(endpoint, params=params, timeout=90)
    r.raise_for_status()
    doc = r.json()["result"]
    if "Nancy Grace Roman" not in doc or "$$SOE" not in doc:
        raise ValueError(doc[:300])
    rows = list(csv.reader(io.StringIO(doc.split("$$SOE")[1].split("$$EOE")[0].strip())))
    if len(rows) != len(sample) or max(abs(float(x[0])-jd) for x, jd in zip(rows, sample.tdb.jd)) > 1e-8:
        raise ValueError("Unexpected JPL times")
    states = np.array([row[2:8] for row in rows], dtype=float)
    data = dict(url=r.url, sha256=hashlib.sha256(doc.encode()).hexdigest(),
                tdb_jd=sample.tdb.jd.tolist(), states=states.tolist())
    path.write_text(json.dumps(data, indent=2) + "\n")
    return states


def windows(times):
    # These symmetric subsets reproduce each reported time to the published precision.
    # Unknown stack weights are a source of systematic error.
    groups = [(0,12), (12,24), (24,45), (51,72), (72,93), (99,120), (72,120)]
    return {round(float(np.mean(times.mjd[i:j])), 7): days(times.mjd[i:j]) for i, j in groups}


def audit_example(entry, obs, basis, frame, offsets, slices, limit, translation):
    rho = entry["rho_au"]
    position = np.array(entry["xyz_au"])
    velocity = np.array(entry["velocity_au_day"])
    utc = frame.mjd.to_numpy()
    axis_errors = frame[["ra_err_arcsec","dec_err_arcsec"]].to_numpy()
    raw = independent(obs, basis, days(utc), position, velocity, rho)
    # Preserve the fitted line of sight and range at the reference epoch when
    # substituting the new observer, rather than shifting all model directions.
    position = position + translation
    pred = independent(obs, basis, days(utc), position, velocity, rho)
    # A simulated uniform stack, including exposure integration by Simpson's rule.
    avg = []
    for mjd in utc:
        t = slices[round(mjd, 7)]
        grid = t[:, None] + np.array([-1., 0., 1.])*294.10974 / 172800
        sky = predict(obs, basis, grid.ravel(), position[None], velocity[None], np.array([rho]))
        avg.append(np.average(sky.reshape(-1, 3, 2), axis=1, weights=[1,4,1]).mean(axis=0))
    avg = np.asarray(avg)
    def check(p, sigma):
        z = (p-offsets) / sigma
        return dict(chi2=float(np.sum(z*z)), max_abs_z=float(np.max(abs(z))),
                    passes=bool(np.sum(z*z) < limit and np.max(abs(z)) < 3))
    return dict(jpl_unshifted=check(raw, axis_errors), jpl_mid=check(pred, axis_errors),
                uniform_stack=check(avg, axis_errors),
                floor_10mas=check(avg, np.hypot(axis_errors, .010)),
                tighter_10pct=check(avg, .90*axis_errors),
                max_stack_shift_mas=float(np.max(norm(pred-avg))*1000))


def main():
    astrometry, eph = download()
    obs, times = observer()
    # Sample directly from JPL throughout the run, including all stack epochs.
    sample = Time(np.unique(np.r_[times.mjd[::6], times.mjd[-1], eph.mjd.to_numpy()]),
                  format="mjd", scale="utc")
    t = (sample.tdb - T0).to_value("day")
    states = horizons(sample)
    pos = states[:, :3] / AU - SUN - t[:, None]*VSUN
    vel = states[:, 3:] * 86400 / AU - VSUN
    obs_jpl = CubicHermiteSpline(t, pos, vel, extrapolate=True)
    if min(t) < obs.x[0]-1e-8 or max(t) > obs.x[-1]+1e-8:
        raise ValueError("Extrapolation beyond available headers")
    diff = pos - obs(np.clip(t, obs.x[0], obs.x[-1]))
    translation = obs_jpl(0.) - obs(0.)
    excursion = norm(diff - translation)*AU
    result = dict(max_position_delta_km=float(norm(diff).max()*AU),
                  shift_km=(translation*AU).tolist(),
                  max_differential_delta_km=float(excursion.max()), tracks={})
    print("Observer offset and variation (km)", result["shift_km"], excursion.max())
    if not np.isfinite(excursion).all() or excursion.max() > 1:
        raise ValueError("Investigate differential ephemeris discrepancy")
    slices = windows(times)
    grid = json.loads((OUT / "orbit_compatibility.json").read_text())
    for name, df in astrometry.groupby("designation"):
        basis, data = basis_and_offsets(df)
        rec = grid["tracks"][name]
        tested = {kind: audit_example(state, obs_jpl, basis, df, data, slices, rec["chi2_limit"], translation)
                  for kind, state in rec["solutions"].items()}
        result["tracks"][name] = tested
        print(name, "JPL and uniform-stack chi2", {k: [round(v[m]["chi2"], 2)
              for m in ("jpl_mid","uniform_stack")] for k,v in tested.items() if k in ("inside", "outside")})
    (OUT / "orbit_audit.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
