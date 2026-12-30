"""Period-blind calibration and the registered sky-only fit. Distances in mas, times in days."""

import numpy as np
import pandas as pd
from pathlib import Path
from scipy.optimize import minimize_scalar, brentq

ROOT = Path(__file__).resolve().parent
P = 0.49670418
REF = 57754.0
AU = 149597870.7
DAY = 86400.0
YEAR = 365.25
K = 121.3
PROJ = K * P * DAY / (2 * np.pi * AU)


def get(name, col="al"):
    d = pd.read_csv(ROOT / "scans.csv.gz", dtype={"source_id": str, "transit_id": str})
    d = d[d["sample"] == name]
    n = {"al": "n", "agis_al": "agis", "all_al": "finite"}[col]
    ok = (d[n] >= 3) & d[col].notna()
    a = d.loc[ok].copy()
    a["al"] = a[col]
    return a.sort_values("mjd").reset_index(drop=True)


def plate(d):
    a = np.deg2rad(d.angle.to_numpy())
    h = np.c_[np.sin(a), np.cos(a)]
    return np.c_[h, h * ((d.mjd.to_numpy() - REF) / YEAR)[:, None], d.par.to_numpy()]


def perspective(d):
    # Reference motion from DR3 with the barycentric systemic velocity of Mace et al.
    vr = -33.2 * YEAR * DAY / AU
    frac = vr * 60.2958 / 206264806.25
    return (
        -frac
        * ((d.mjd.to_numpy() - REF) / YEAR)
        * (plate(d)[:, 2:4] @ [-1159.524, -904.008])
    )


def design(d, p=P):
    base = plate(d)
    phase = 2 * np.pi * (d.mjd.to_numpy() - REF) / p
    return np.c_[
        base, base[:, :2] * np.cos(phase)[:, None], base[:, :2] * np.sin(phase)[:, None]
    ]


def mass(a, primary=0.308):
    # dark secondary, angular orbit divided by parallax in identical units
    return brentq(
        lambda m: m / (m + primary) ** (2 / 3) - a / (P / YEAR) ** (2 / 3), 0, 1e5
    )


def stats(b):
    # The 2x2 matrix maps unit-circle coordinates to east and north.
    orbit = b[5:9].reshape(2, 2).T
    major, minor = np.linalg.svd(orbit, compute_uv=False)
    ang = np.degrees(np.arccos(np.linalg.det(orbit) / major**2))
    speed = np.sqrt(max(0.0, major**2 - minor**2)) / b[4] * 2 * np.pi * AU / (P * DAY)
    # Maximum recession corresponds to maximum positive rate of displacement
    # away from us. Its phase, modulo half a period, is the apparent major axis.
    v = np.linalg.eigh(orbit.T @ orbit)[1][:, -1]
    phase = np.arctan2(v[1], v[0]) / (2 * np.pi) % 0.5
    return np.r_[major, minor, b[4], ang, mass(major / b[4]), speed, phase]


def fit(d, p=P, y=None, floor=0.2):
    if y is None:
        y = d.al.to_numpy()
    a = design(d, p)
    b = np.linalg.lstsq(a, y, rcond=None)[0]
    r = y - a @ b
    r0 = y - a[:, :5] @ np.linalg.lstsq(a[:, :5], y, rcond=None)[0]
    s = max(floor, np.linalg.norm(r) / np.sqrt(len(d) - len(b)))
    return b, r, s, (r0 @ r0 - r @ r) / s**2


def blind(d):
    t = d.mjd.to_numpy() - REF
    base = plate(d)
    u = np.linalg.qr(base)[0]
    y = d.al.to_numpy()
    res = y - u @ (u.T @ y)

    def rss(freq):
        ph = freq[:, None] * 2 * np.pi * t
        x = np.concatenate(
            [
                np.cos(ph)[:, :, None] * base[:, :2],
                np.sin(ph)[:, :, None] * base[:, :2],
            ],
            axis=2,
        )
        x = x - u @ (u.T @ x)
        v = x
        r = v.transpose(0, 2, 1) @ res
        c = np.linalg.solve(v.transpose(0, 2, 1) @ v, r[..., None])
        return res @ res - (r * c[:, :, 0]).sum(axis=1)

    f = np.arange(1 / 30, 1 / 0.35, 1 / (10 * np.ptp(t)))
    vals = np.concatenate(
        [rss(chunk) for chunk in np.array_split(f, 1 + len(f) // 800)]
    )
    modes = []
    for j in np.argsort(vals):
        if any(abs(f[j] - z[0]) < 1 / np.ptp(t) for z in modes):
            continue
        best = minimize_scalar(
            lambda x: rss(np.array([x]))[0],
            bounds=(
                max(f[0], f[j] - 1 / np.ptp(t) / 5),
                min(1 / 0.35, f[j] + 1 / np.ptp(t) / 5),
            ),
            method="bounded",
            options={"xatol": 1e-11},
        )
        modes.append((best.x, best.fun))
        if len(modes) == 6:
            break
    scale = max(0.20**2, min(z[1] for z in modes) / (len(t) - 9))
    return np.array(
        [
            [1 / fr, (res @ res - r) / scale, r]
            for fr, r in sorted(modes, key=lambda x: x[1])
        ]
    )


def field():
    rng = np.random.default_rng(113009)
    result = []
    for sid, d in get("field").groupby("source_id"):
        if len(d) < 15:
            raise RuntimeError(sid)
        b, r, s, g = fit(d)
        row = [
            sid,
            len(d),
            s,
            g,
            np.linalg.svd(b[5:].reshape(2, 2), compute_uv=False)[0],
        ]
        a = design(d)
        y = d.al.to_numpy()
        for size in [0.40, 0.69]:
            n = 128
            node, ph = rng.uniform(-np.pi, np.pi, (2, n))

            def rot(t):
                c, si = np.cos(t), np.sin(t)
                return np.array([[c, -si], [si, c]]).transpose(2, 0, 1)

            ci = np.sqrt(1 - (60.2958 * PROJ / size) ** 2) * rng.choice([-1, 1], size=n)
            co = rot(ph) @ ((size * np.c_[np.ones(n), ci])[:, :, None] * rot(node))
            model = y[:, None] + a[:, 5:] @ co.reshape(n, -1).T
            fitcoef = np.linalg.lstsq(a, model, rcond=None)[0]
            fitted = np.linalg.svd(fitcoef[5:].T.reshape(n, 2, 2), compute_uv=False)[
                :, 0
            ]
            extra = a[:, 5:] @ fitcoef[5:]
            extra -= a[:, :5] @ np.linalg.lstsq(a[:, :5], extra, rcond=None)[0]
            passed = (extra**2).sum(axis=0) / s**2 >= 25
            row.extend([sum(passed), sum(passed & (abs(fitted / size - 1) <= 0.2))])
        result.append(row)
    return pd.DataFrame(
        result, columns="source visits scale gain axis low low20 high high20".split()
    )


if __name__ == "__main__":
    std = get("standard")
    print("standard", len(std), blind(std), flush=True)
    if (ROOT / "scans.csv.gz").exists():
        d = field()
        print(d.to_string(index=False))
        print(d.iloc[:, -4:].sum())
