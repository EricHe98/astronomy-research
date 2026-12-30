"""Orbit scans for the velocity standards and a common visit-level model."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
CUT = 58120
REF = 57754.0
YEAR = 365.25


def read(name, mode="al"):
    if name in ("early", "late"):
        allrows = pd.read_csv(
            ROOT / "positions.csv", dtype={"source_id": str, "transit_id": str}
        )
        d = allrows[allrows.partition == name].copy()
    else:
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


def standards():
    for k, d in read("standards").groupby("source_id"):
        r = scan(d)
        print(k, len(d), np.round(r[0], 5), flush=True)


# The reference sky ellipse is the projection of the *relative* orbit.
# Angles measured east of north. Negative scale for reflex motion of A.
def thiele(axis, inc, node, omega):
    c = np.cos(np.deg2rad(inc))
    n, w = np.deg2rad([node, omega])
    return (
        axis
        * np.array([[np.cos(w), np.sin(w) * c], [-np.sin(w), np.cos(w) * c]])
        @ np.array([[np.sin(n), np.cos(n)], [np.cos(n), -np.sin(n)]])
    )


def reference(t):
    p = 28.42 * YEAR
    return xy(t, p, 0.4016, 2 * np.pi * (REF - 56908.5) / p) @ thiele(
        287.4, 172.8, 199.0, 77.0
    )


def forecast(d, prediction, y=None, floor=0.3):
    t = d.mjd.to_numpy()
    keep = t < CUT
    x = plate(d)
    w = noise(d, floor)
    y = d.al.to_numpy() if y is None else y

    def residual(signal):
        v = y - signal
        b = np.linalg.lstsq(x[keep] / w[keep, None], v[keep] / w[keep], rcond=None)[0]
        return v - x @ b

    a, b = residual(0), residual(prediction)
    return ((a[~keep] / w[~keep]) ** 2).sum() - ((b[~keep] / w[~keep]) ** 2).sum()


def field():
    ans = []
    for sid, d in read("field").groupby("source_id"):
        t = d.mjd.to_numpy()
        if sum(t < CUT) < 12 or sum(t >= CUT) < 6:
            ans.append([sid, len(t), sum(t >= CUT)] + [np.nan] * 5)
            continue
        z = -np.sum(phi(d) * reference(t), axis=1)
        v = d.al.values
        # Estimate A's fraction of the relative orbit after subtracting a sky plane.
        x = plate(d)
        w = noise(d)
        a = np.linalg.lstsq(np.c_[x, z] / w[:, None], v / w, rcond=None)[0]
        r = v - x @ a[:-1] - a[-1] * z
        ans.append(
            [
                sid,
                len(t),
                sum(t >= CUT),
                a[-1],
                np.std(r),
                *[forecast(d, 0.20 * z, v + f * z) for f in (0, 0.10, 0.20)],
            ]
        )
    out = pd.DataFrame(
        ans,
        columns=["source_id", "n", "late", "fraction", "rms", "null", "half", "full"],
    )
    print(
        "field",
        len(out),
        len(out.dropna()),
        "rms and amplitude quantiles",
        out.iloc[:, 3:].quantile([0.05, 0.5, 0.95, 1]).round(4).to_numpy(),
    )
    print(
        "above max field gain",
        (out.half > out.null.max()).sum(),
        (out.full > out.null.max()).sum(),
    )
    return out
