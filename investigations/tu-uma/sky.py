"""Orbit scans for the velocity standards and a common visit-level model."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent

REF = 57754.0
YEAR = 365.25


def read(name, mode="al"):
    d = pd.read_csv(
        ROOT / (name + ".csv.gz"), dtype={"source_id": str, "transit_id": str}
    )
    n = dict(al="n", agis_al="agis", all_al="finite")[mode]
    a = d[(d[n] >= 3) & d[mode].notna()].copy()
    a["al"] = a[mode]
    return a.sort_values("mjd").reset_index(drop=True)


def phi(d):
    a = np.deg2rad(d.angle.to_numpy())
    return np.c_[np.sin(a), np.cos(a)]


def plate(d):
    h = phi(d)
    return np.c_[h, h * ((d.mjd.to_numpy() - REF) / YEAR)[:, None], d.par.to_numpy()]


def xy(t, p, e, m0):
    m = 2 * np.pi * (t - REF) / p + m0
    E = m
    for _ in range(12):
        E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return np.column_stack([np.cos(E) - e, np.sqrt(1 - e**2) * np.sin(E)])


def noise(d, floor=0.30):
    return np.hypot(floor, d.err.values)


def scan(d):
    t = d.mjd.to_numpy()
    h = phi(d)
    err = noise(d)
    y = d.al.to_numpy() / err
    base = plate(d)

    def fit(v, full=False):
        p, e, phase = v
        x = xy(t, p, e, phase)
        A = np.column_stack([base, x * h[:, 0, None], x * h[:, 1, None]]) / err[:, None]
        b = np.linalg.lstsq(A, y, rcond=None)[0]
        r = y - A @ b
        if full:
            s = np.linalg.svd(b[5:].reshape(2, 2), compute_uv=False)
            return np.r_[
                r @ r,
                v,
                b[4],
                s[0],
                np.degrees(np.arccos(s[1] / s[0])),
                np.std(r * err),
            ]
        return r

    starts = []
    for p in np.geomspace(300, 3000, 70):
        scores = []
        for e in [0.05, 0.35, 0.65]:
            for phase in np.linspace(0, 2 * np.pi, 10, endpoint=False):
                x = np.array([p, e, phase])
                r = fit(x)
                scores.append((r @ r, x))
        starts.append(min(scores, key=lambda x: x[0]))
    out = []
    for _, v in sorted(starts, key=lambda x: x[0]):
        if any(abs(np.log(v[0] / z[1])) < 0.06 for z in out):
            continue
        f = least_squares(
            fit, v, bounds=([300, 0, -20], [3000, 0.9, 20]), x_scale="jac"
        )
        out.append(fit(f.x, True))
        if len(out) >= 8:
            break
    return np.array(sorted(out, key=lambda r: r[0]))
