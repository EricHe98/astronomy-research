"""Date-blind fixed-window absorption measurements, with a separate curve of growth."""

import csv
import gzip
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

C = 299792.458
V0 = 20.2
# Laboratory air wavelengths in Angstrom and oscillator strengths (Kiefer+19 table 2).
LINES = np.array(
    [3859.911, 3824.443, 3856.371, 3886.282, 3922.911, 4226.728, 3933.663, 3968.469]
)
F = np.array([0.0217, 0.00483, 0.00739, 0.012, 0.00319])
V = np.arange(-85.0, 86.0)
W = LINES[:, None] * (1 + (V + V0) / C)
STAGES = ["cal", "bridge", "late", "check", "pair"]


def rows():
    with gzip.open("roster.csv.gz", "rt") as f:
        table = list(csv.DictReader(f))
    common = {r["night"] for r in table if r["stage"] == "bridge"} & {
        r["night"] for r in table if r["instrument_name"] == "UVES"
    }
    assert len(common) == 6
    for night in sorted(common):
        choices = [r for r in table if r["stage"] == "skip" and r["night"] == night]
        for i in np.rint(np.linspace(0, len(choices) - 1, 12)).astype(int):
            choices[i]["stage"] = "pair"
    return [r for r in table if r["stage"] in STAGES]


def cutout(q):
    # Constant normalization per line for storage. No local continuum fit until replay.
    w, s = q["w"], q["s"]
    y = np.interp(W, w, s, left=np.nan, right=np.nan)
    inside = (W[:, 0] >= w[0]) & (W[:, -1] <= w[-1])
    y[~inside] = np.nan
    scale = np.nanmedian(y[inside], axis=-1, keepdims=True)
    y[inside] /= np.where(scale > 0, scale, np.nan)
    return y.astype("f4")


def build(stages):
    from obtain import path

    sub = []
    a = []
    for r in rows():
        if r["stage"] not in stages:
            continue
        fp = path(r["dp_id"])
        with np.load(fp) as q:
            assert str(q["id"]) == r["dp_id"]
            a.append(cutout(q))
            sub.append(
                {
                    **r,
                    "ncomb": int(q["ncomb"]) if "ncomb" in q else 1,
                    **{
                        k: q[k].item()
                        for k in ("frame", "pipeline", "berv", "res", "sha")
                    },
                }
            )
    return sub, np.stack(a)


def bundle(sub, a, name):
    def col(k, t):
        return np.array([r[k] for r in sub], dtype=t)

    np.savez_compressed(
        name,
        flux=a,
        **{
            k: col(k, t)
            for k, t in zip(
                (
                    "dp_id",
                    "instrument_name",
                    "night",
                    "season",
                    "stage",
                    "frame",
                    "pipeline",
                    "berv",
                    "res",
                    "t_exptime",
                    "ncomb",
                    "sha",
                ),
                (str, str, int, int, str, str, str, float, float, float, int, str),
            )
        },
    )


def continuum(y, at=0, side=(7, 20), order=2):
    # Project the two sidebands onto a local polynomial, no clipping.
    x = V - at
    band = (abs(x) >= side[0]) & (abs(x) <= side[1])
    A = np.vander(x / side[1], order + 1)
    return (y[..., band] @ np.linalg.pinv(A[band]).T) @ A.T


def measure(y, at=0, width=5, side=(7, 20), order=2):
    line = abs(V - at) <= width
    c = continuum(y, at, side, order)[..., line]
    d = 1 - y[..., line] / c
    return np.trapezoid(d, V[line], axis=-1) * LINES[: y.shape[-2]] * (1e3 / C)


def group(key, y, method=np.mean):
    return np.array([method(y[key == k], axis=0) for k in np.unique(key)])


def aggregate(night, season, y):
    u, i = np.unique(night, return_index=True)
    s = season[i]
    bynight = group(night, y, np.median)
    return u, s, bynight, np.unique(s), group(s, bynight)


def collect(d, y):
    return aggregate(d["night"], d["season"], y)


def matched(y, vsig=1.35, center=0, extent=18):
    """Secondary diagnostic for a weak unresolved line over a local quadratic."""
    take = abs(V - center) <= extent
    x = V[take] - center
    p = np.exp(-0.5 * (x / vsig) ** 2)
    design = np.column_stack([np.ones_like(x), x, x * x, -p])
    b = y[..., take] @ np.linalg.pinv(design).T
    return b[..., 3] / b[..., 0] * p.sum() * LINES[: y.shape[-2]] * (1e3 / C)


def profile(f):
    """Gaussian depth, displacement and observed sigma from the mean line."""
    x = V[abs(V) <= 5]
    z = 1 - (f / continuum(f))[..., abs(V) <= 5]

    def r(a):
        depth, v, s = a
        return depth * np.exp(-0.5 * ((x - v) / s) ** 2) - z

    return least_squares(r, [0.06, 0, 1.4], bounds=([0, -4, 0.5], [0.8, 4, 6])).x


def cohorts(s):
    return [s <= 2010, (s >= 2013) & (s <= 2015), (s >= 2016) & (s <= 2019), s >= 2023]


def eras(d, x):
    *_, yr, a = collect(d, x)
    return np.stack([a[m].mean(axis=0) for m in cohorts(yr) if m.any()])


def pick(d, mask):
    return {k: v[mask] for k, v in d.items()}


def filter_harps(d):
    return pick(d, (d["instrument_name"] == "HARPS") & (d["stage"] != "pair"))


def se(a):
    return a.std(axis=0, ddof=1) / np.sqrt(len(a))


def trial(d, at, change):
    """A narrow absorber inserted on real line wings with changing sampling and LSF.
    Two unequal clouds, finite optical depth, random shifts. EW extraction uses neither
    an optical-depth model nor the injected shape. Signal-free input is retained too.
    """
    y = d["flux"][:, :2].astype(float)
    v = V - at
    u = np.arange(-6, 6.01, 0.05)

    # Two clouds at -0.52 and +0.28 km/s, identical in each run except column.
    def absorber(n):
        amp = 1.497e-3 * n * F[:2] * LINES[:2]
        z = 0.37 / 0.51 * np.exp(-(((u + 0.52) / 0.51) ** 2)) + 0.63 / 0.87 * np.exp(
            -(((u - 0.28) / 0.87) ** 2)
        )
        return -np.expm1(-amp[:, None] * z)

    rng = np.random.default_rng(2050 + at)
    idx = np.searchsorted(np.unique(d["season"]), d["season"])
    # Relative to mean column of 2.5. Synthetic drop only during 2013–15.
    nlo = change & cohorts(d["season"])[1]
    shift = rng.uniform(-0.28, 0.28, len(set(idx)))[idx] + rng.normal(0, 0.075, len(y))
    sig = 1.14 * rng.uniform(0.87, 1.13, len(set(idx)))[idx]
    m = abs(v) <= 8
    blur = np.exp(
        -0.5
        * (
            (v[m][None, :, None] - u[None, None, :] - shift[:, None, None])
            / sig[:, None, None]
        )
        ** 2
    )
    blur *= 0.05 / (sig[:, None, None] * np.sqrt(2 * np.pi))
    a = np.where(nlo[:, None, None], absorber(1.75), absorber(2.50))
    y[:, :, m] *= 1 - a @ blur.transpose(0, 2, 1)
    return y


OFFSETS = np.r_[-65:-24:10, 25:66:10]


def calibrate(d):
    d = pick(d, d["stage"] == "cal")
    y = d["flux"].astype(float)
    z = measure(y)
    _n, _s, _m, yr, g = collect(d, z)
    a, b = cohorts(yr)[:2]
    e = eras(d, z)
    pm = eras(d, y)
    p = np.array([[profile(line) for line in lines[:2]] for lines in pm])
    errors = np.hypot(se(g[a]), se(g[b]))
    print(
        "Calibration EWs, early & low",
        e[:, :2].round(3),
        "change uncertainty",
        errors[:2].round(3),
    )
    print("Gaussian depths, velocity, sigma", p.round(4))
    assert (abs(p[:, :, 1]) < 1).all() and (p[:, :, 2] < 2.5).all()
    assert ((e[0, :2] - e[1, :2]) > 0).all() and e[0, 0] - e[1, 0] > 2 * errors[0]
    null = []
    for at in OFFSETS:
        result = []
        for x in (y[:, :2], trial(d, at, False), trial(d, at, True)):
            r = eras(d, measure(x, at))
            result.append(r[0] - r[1])
        null.append(result)
    null = np.array(null)
    print("Offset drops, raw, constant and variable primary:", null[:, :, 0].round(3))
    print("Raw and injected changes, median", np.median(null, axis=0))
    return null


def blocks(d, z):
    """Equal weight per season, with a floor from variation between nights.
    Use the larger of the seasonal SE and pooled within-season variance of
    nightly medians propagated through the actual observing counts.
    """
    n, s, b, yr, g = collect(d, z)
    counts = np.array([(s == k).sum() for k in yr])
    scatter = np.sum((b - g[np.searchsorted(yr, s)]) ** 2, axis=0) / (len(n) - len(yr))
    vals = []
    errors = []
    for mask in cohorts(yr):
        if not mask.any():
            continue
        vals.append(g[mask].mean(axis=0))
        err = np.sqrt(scatter * (1 / counts[mask]).sum()) / mask.sum()
        errors.append(np.maximum(err, se(g[mask])) if mask.sum() > 1 else err)
    return np.stack(vals), np.stack(errors)


def summarize(d):
    y = d["flux"].astype(float)
    ew = measure(y)
    g1 = matched(y)
    _n, s, b, yr, g = collect(d, ew)
    _, _, _, _, g2 = collect(d, g1)
    print("Season, nights, EW 3859/3824, matched 3859/3824/summed 416/CaI")
    print(
        np.c_[
            yr,
            [(s == k).sum() for k in yr],
            g[:, :2],
            g2[:, :2],
            g2[:, 2:5].sum(axis=1),
            g2[:, 5],
        ].round(3)
    )
    for name, z in [("EW", ew), ("matched", g1)]:
        val, error = blocks(d, np.c_[z[:, :2], z[:, 2:5].sum(axis=1), z[:, 5]])
        print(name, "means | errors\n", np.c_[val, error].round(3))
        if len(val) == 4:
            a, b, _, c = val
            ea, eb, _, ec = error
            print(
                "R",
                ((c - b) / (a - b)).round(3),
                "Z late vs low",
                ((c - b) / np.hypot(eb, ec)).round(3),
                "vs midpoint",
                ((c - 0.5 * (a + b)) / np.sqrt(ec**2 + 0.25 * (ea**2 + eb**2))).round(
                    3
                ),
            )
    return g


if __name__ == "__main__":
    import sys

    stages = sys.argv[1:]
    assert stages and stages == STAGES[: len(stages)]
    sub, y = build(stages)
    name = Path("../../data/cache/work.npz")
    bundle(sub, y, name)
    with np.load(name) as f:
        d = dict(f)
    if stages == STAGES:
        with np.load("profiles.npz") as ref:
            assert set(ref.files) == set(d)
            for k in ref.files:
                if k in ("flux", "berv"):
                    np.testing.assert_allclose(
                        d[k], ref[k], atol=3e-6, rtol=0, equal_nan=True
                    )
                else:
                    np.testing.assert_array_equal(d[k], ref[k])
        print("All input hashes, profile windows and metadata reproduced")
    calibrate(d)
    summarize(filter_harps(d))
