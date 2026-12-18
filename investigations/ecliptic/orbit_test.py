"""Test short-arc compatibility under bound, non-circular two-body motion.

Units are au, TDB days and ICRS Cartesian components. The fitted range and
range rate are topocentric at reception. The body state is heliocentric at
emission. Output gives explicit solutions, not posterior probabilities.
"""
import argparse
import hashlib
import json
from pathlib import Path

from astropy import constants as const, units as u
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time
import numpy as np
import pandas as pd
import requests
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
OUT = HERE / "evidence"
CACHE = HERE.parents[1] / "data/cache/ecliptic"
VERSION = "c43dc3a92f723a60b6e118a5328cca742ecb4a58"
SOURCE = f"https://raw.githubusercontent.com/Belzedar94/roman-day1-13-ultrafaint-tnos/{VERSION}/data/"
AU = u.au.to(u.km)
C = const.c.to_value(u.au / u.day)
MU = const.GM_sun.to_value(u.au**3 / u.day**2)
AS = u.rad.to(u.arcsec)
T0 = Time(61313.96, format="mjd", scale="utc").tdb
SUN, VSUN = get_body_barycentric_posvel("sun", T0)
SUN = SUN.xyz.to_value(u.au)
VSUN = VSUN.xyz.to_value(u.au / u.day)


def download():
    CACHE.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name in ["roman_13_novel_astrometry.csv", "roman_l2_ephemeris_icrf_km.csv"]:
        path = CACHE / name
        if not path.exists():
            resp = requests.get(SOURCE + name, timeout=60)
            resp.raise_for_status()
            path.write_bytes(resp.content)
        manifest[name] = dict(url=SOURCE + name, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    stamp = OUT / "astrometry_sources.json"
    if stamp.exists() and json.loads(stamp.read_text()) != manifest:
        raise ValueError("Changed source data")
    stamp.write_text(json.dumps(manifest, indent=2) + "\n")
    return [pd.read_csv(CACHE / name) for name in manifest]


def norm(x):
    return np.linalg.norm(x, axis=-1)


def days(mjd):
    return (Time(mjd, format="mjd", scale="utc").tdb - T0).to_value(u.day)


def observer():
    frames = json.loads((OUT / "wfi01_headers.json").read_text())
    times = Time([r["mid_utc"] for r in frames], scale="utc")
    pos = np.array([r["roman_bary_km"] for r in frames]) / AU
    vel = np.array([r["roman_bary_km_s"] for r in frames]) * 86400 / AU
    t = (times.tdb - T0).to_value(u.day)
    # Straight-line motion of the Sun in the barycentric frame for this 14 h arc.
    obs = CubicHermiteSpline(t, pos - SUN - t[:, None] * VSUN, vel - VSUN, extrapolate=False)
    return obs, times


def basis_and_offsets(df):
    ra, dec = np.deg2rad([df.ra_deg.to_numpy(), df.dec_deg.to_numpy()])
    a, d = ra[0], dec[0]
    east = np.array([-np.sin(a), np.cos(a), 0.])
    north = np.array([-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)])
    center = np.cross(east, north)
    basis = np.stack((east, north, center))
    vec = np.column_stack((np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)))
    proj = vec @ basis.T
    return basis, AS * proj[:, :2] / proj[:, 2:]


def initial_state(obs, basis, angle, rate, rho, drho):
    # Normalize tangent-plane positions and differentiate the unit vector.
    raw = basis[2] + angle @ basis[:2] / AS
    los = raw / norm(raw)[:, None]
    slope = rate @ basis[:2] / AS
    dlos = (slope - los * np.sum(los*slope, axis=1)[:, None]) / norm(raw)[:, None]
    r = obs(0.) + rho[:, None] * (los + VSUN / C)
    v = ((obs(0., 1) + drho[:, None] * (los + VSUN / C) + rho[:, None]*dlos)
         / (1 - drho[:, None] / C))
    return r, v


def predict(obs, basis, t, r, v, rho):
    """Third-order solar orbit expansion with differential light time."""
    radius = norm(r)[:, None]
    acc = -MU * r / radius**3
    jerk = -MU * (v - 3*r*np.sum(r*v, axis=1)[:, None]/radius**2) / radius**3
    tau = t[None, :, None]
    delay0 = rho[:, None, None] / C
    xyz = obs(t)[None, :, :]
    for _ in range(4):
        obj = r[:, None, :] + tau * (v[:, None, :] + tau *
                (acc[:, None, :] / 2 + tau * jerk[:, None, :] / 6))
        topo = obj - xyz + (tau - delay0 - t[None, :, None]) * VSUN
        tau = t[None, :, None] + delay0 - norm(topo)[:, :, None] / C
    x = topo @ basis.T
    return AS * x[:, :, :2] / x[:, :, 2:]


def independent(obs, basis, t, r, v, rho):
    """Integrate the Cartesian equations independently at retarded times."""
    def rhs(_, y):
        return np.r_[y[3:], -MU * y[:3] / norm(y[:3])**3]
    sol = {s: solve_ivp(rhs, (0, s*0.5), np.r_[r, v], method="DOP853",
                        dense_output=True, rtol=1e-12, atol=1e-14).sol for s in (-1, 1)}
    values = []
    for day in t:
        light = rho / C
        for _ in range(5):
            dt = day - light + rho / C
            relative = sol[1 if dt >= 0 else -1](dt)[:3] - obs(day) - light * VSUN
            light = norm(relative) / C
        x = basis @ relative
        values.append(x[:2] * AS / x[2])
    return np.array(values)


def fit(df, obs, spacing=0.025, wide_gap=False, *, return_states=False):
    t = days(df.mjd.to_numpy())
    basis, data = basis_and_offsets(df)
    errors = df[["ra_err_arcsec", "dec_err_arcsec"]].to_numpy()
    mat = np.column_stack((np.ones_like(t), t))
    pinv = [np.linalg.pinv(mat / e[:, None]) / e for e in errors.T]
    initial = np.array([pinv[k] @ data[:, k] for k in range(2)]).T
    # Cover the full radial component of the object velocity up to escape.
    radius = np.arange(3., 85. + 0.1*spacing, spacing)
    rho, radial = (a.ravel() for a in np.meshgrid(radius, np.linspace(-1., 1., 21)))
    esc = np.sqrt(2*MU / norm(obs(0.) + rho[:, None]*basis[2]))
    drho = (radial*esc - obs(0., 1) @ basis[2]) / (1 + (VSUN @ basis[2] - radial*esc) / C)
    terms = np.tile(initial, (len(rho), 1, 1))
    for _ in range(3):
        r, v = initial_state(obs, basis, terms[:, 0], terms[:, 1], rho, drho)
        pred = predict(obs, basis, t, r, v, rho)
        residual = data[None, :, :] - pred
        for k in (0, 1):
            terms[:, :, k] += residual[:, :, k] @ pinv[k].T
    wr = residual / errors
    sq = np.sum(wr**2, axis=(1, 2))
    R = norm(r)
    a = 1 / (2/R - norm(v)**2 / MU)
    ecc = norm(np.cross(v, np.cross(r, v))/MU - r/R[:, None])
    threshold = float(chi2.ppf(.95, 2*len(t)-4))
    good = (sq < threshold) & (np.max(np.abs(wr), axis=(1, 2)) < 3.)
    if return_states:
        # Expose the original full passing grid for independent-epoch footprint checks.
        selected = good & (a > 0)
        return r[selected], v[selected], rho[selected]
    masks = {"bound": a > 0, "inner_a": (a > 0) & (a <= 29.9),
             "inner_r": (a > 0) & (R <= 29.9), "outer_a": a > 30,
             "inside": (a > 0) & (a*(1+ecc) < 29.9) & (a*(1-ecc) > 5.2),
             "outside": (a > 0) & (a*(1-ecc) > 30.1) & (a < 100),
             "moderate": (a > 0) & (a <= 27) & (ecc < 0.5) & (R < 29.9),
             "near8": (a > 0) & (R >= 7) & (R <= 9)}
    if wide_gap:
        # Separate, exploratory stress test. Preserve the original example file.
        masks = {"inner_Q27": (a > 0) & (a*(1+ecc) < 27) & (a*(1-ecc) > 5.2),
                 "outer_q33": (a > 0) & (a*(1-ecc) > 33) & (a < 100)}
    solutions = {}
    for key, mask in masks.items():
        if not mask.any():
            continue
        # Store the best passing example, or the lowest chi-square failure.
        candidates = np.flatnonzero(mask & good) if np.any(mask & good) else np.flatnonzero(mask)
        if key == "bound":
            candidates = np.flatnonzero(mask)
        i = candidates[np.argmin(sq[candidates])]
        verify = independent(obs, basis, t, r[i], v[i], rho[i])
        delta = float(np.max(norm(verify - pred[i])) * 1000)
        if delta > 1.:
            raise ArithmeticError("Failed independent orbit propagation")
        solutions[key] = dict(accepted=bool(good[i]), chi2=float(sq[i]), max_abs_z=float(abs(wr[i]).max()),
                              a_au=float(a[i]), r_au=float(R[i]), ecc=float(ecc[i]),
                              q_au=float(a[i]*(1-ecc[i])), Q_au=float(a[i]*(1+ecc[i])),
                              rho_au=float(rho[i]), drho_au_day=float(drho[i]),
                              epoch_tdb_mjd=float(T0.mjd - rho[i]/C),
                              xyz_au=r[i].tolist(), velocity_au_day=v[i].tolist(),
                              residual_mas=(1000*residual[i]).tolist(), integrator_difference_mas=delta)
    return dict(n=len(df), chi2_limit=threshold, solutions=solutions)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--spacing", type=float, default=0.025)
    parser.add_argument("--wide-gap", action="store_true")
    args = parser.parse_args()
    astrometry, ephem = download()
    obs, times = observer()
    delta = days(ephem.mjd.to_numpy())
    earth, _ = get_body_barycentric_posvel("earth", T0 + delta*u.day)
    geocentric = (obs(delta) + SUN + delta[:, None]*VSUN - earth.xyz.to_value(u.au).T) * AU
    diff = norm(geocentric - ephem[["pos1_km", "pos2_km", "pos3_km"]].to_numpy())
    print("Observer comparison (km, builtin Earth ephemeris)", np.round(diff, 2))
    result = dict(input_version=VERSION, grid_spacing_au=args.spacing,
                  observer_difference_km=diff.tolist(), tracks={})
    for name, frame in astrometry.groupby("designation"):
        record = fit(frame, obs, args.spacing, args.wide_gap)
        result["tracks"][name] = record
        summary = {k: (round(s["chi2"], 2), round(s["a_au"], 2), round(s["r_au"], 2), s["accepted"])
                   for k, s in record["solutions"].items() if args.wide_gap or k in ("bound", "inner_a", "inner_r")}
        print(name, round(record["chi2_limit"], 2), summary, flush=True)
    name = "wide_gap.json" if args.wide_gap else "orbit_compatibility.json"
    (OUT / name).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
