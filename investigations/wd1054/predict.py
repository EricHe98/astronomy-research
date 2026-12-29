"""Signed forecasts for sectors untouched by the fit."""

import numpy as np
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks

from clock import (
    DF,
    LONG,
    TAU,
    F,
    clean,
    errors,
    groups,
    measure,
    phase,
    rotations,
    wrap,
)

SETS = {"early": [9, 36], "later": [63, 90], "final": [100]}


def data(k):
    name = next(key for key, ids in SETS.items() if k in ids)
    with np.load(name + ".npz") as f:
        return f[str(k)]


def low(a):
    t, y, e = clean(a)
    ls = LombScargle(t, y, e, normalization="psd")
    grid = np.linspace(24 / 30, 24 / 20, 2001)
    comb = np.sum([ls.power(m * grid, method="chi2") for m in range(1, 6)], axis=0)
    mid = np.linspace(24 / 11.8, 24 / 11, 501)
    peak = mid[ls.power(mid, method="chi2").argmax()]
    return (
        24 / grid[comb.argmax()],
        24 / peak,
        np.array(
            [
                np.linalg.norm(ls.model_parameters(freq)[1:]) * 1000
                for freq in [1 / LONG, 2 / LONG, peak]
            ]
        ),
    )


def sector(k, a=None, f=F, dt=120 / 86400):
    if a is None:
        a = data(k)
    t, c, w, s = measure(a, f, dt)
    z = w @ c
    err = errors(t, c, w, s).max()
    return {
        "k": k,
        "t": t,
        "c": c,
        "w": w,
        "z": z,
        "amp": np.linalg.norm(z),
        "err": err,
        "ph": phase(z),
        "epoch": w @ t,
    }


def forecast(rows, f=F):
    t = np.array([r["epoch"] for r in rows])
    weights = np.array([1 / r["err"] ** 2 for r in rows])
    weights /= weights.sum()
    z = weights @ np.array([r["z"] for r in rows])
    # Derivative of the phase of a weighted vector sum w.r.t. frequency.
    lever = weights * (np.array([r["z"] for r in rows]) @ z)
    center = lever @ t / lever.sum()
    ph = phase(z)
    rms = 1 / (TAU * np.linalg.norm(z) * np.sqrt(sum(1 / r["err"] ** 2 for r in rows)))
    return ph, rms, center, f


def score(row, pred, df=DF):
    ph, sig, epoch, _f = pred
    a = row["amp"]
    e = row["err"]
    phaseerr = np.hypot(sig, df * (row["epoch"] - epoch))
    # For f != f0, supply a row remeasured at f.
    diff = wrap(row["ph"] - ph)
    delta = TAU * diff
    axial = a * np.cos(delta)
    transverse = a * np.sin(delta)
    err = np.hypot(phaseerr, e / (TAU * a))
    v = groups(row["t"], row["w"][:, None] * row["c"])
    sim = rotations(v, np.random.default_rng(1054 + row["k"]), 65536)
    fixed = (sim * np.exp(-1j * TAU * ph)).real
    return np.array(
        [
            axial * 1000,
            transverse * 1000,
            axial / e,
            diff,
            err,
            diff / err,
            np.sum(fixed >= axial),
            np.sum(abs(sim) >= a),
        ]
    )


def local(rows, n=0):
    # Rotate individual orbit coefficients. Within-block loss <=0.45%
    # over the entire band. Coherent mean with sector precision weights.
    t = np.concatenate([r["t"] for r in rows])
    x = np.concatenate([r["w"][:, None] * r["c"] / r["err"] ** 2 for r in rows])
    z = x[:, 0] + 1j * x[:, 1]
    weight = sum(1 / r["err"] ** 2 for r in rows)
    df = np.linspace(-0.05, 0.05, 1 + int(np.ceil(np.ptp(t) * 0.05 * 16)) * 2)
    m = np.exp(1j * TAU * (t[:, None] * df))
    y = z @ m
    p = abs(y) ** 2 / weight
    inds = find_peaks(np.r_[-1, p, -1])[0] - 1
    ix = inds[np.argsort(-p[inds])][:8]
    v = np.column_stack([F + df[ix], p[ix], np.angle(y[ix]) / TAU])
    if n:
        # One rotation per two-cycle block, common to every trial frequency.
        _, g = np.unique(np.floor(t / LONG).astype(int) // 2, return_inverse=True)
        book = np.zeros((g.max() + 1, len(df)), complex)
        np.add.at(book, g, z[:, None] * m)
        rng = np.random.default_rng(2309 + len(rows))
        assert n % 128 == 0
        mx = np.concatenate(
            [
                (
                    abs(np.exp(1j * rng.uniform(0, TAU, (128, len(book)))) @ book) ** 2
                ).max(axis=1)
                / weight
                for _ in range(n // 128)
            ]
        )
        print("search null", np.sum(mx >= v[0, 1]), n, np.quantile(mx, [0.95, 0.99]))
    return v


def describe(rows):
    for r in rows:
        print(
            r["k"],
            r["epoch"],
            len(r["c"]),
            r["z"] * 1000,
            r["amp"] * 1000,
            r["ph"],
            r["err"] * 1000,
            "low",
            low(data(r["k"])),
        )
    print("fixed prediction", forecast(rows))
    print("offsets", local(rows, 4096))


if __name__ == "__main__":
    import sys

    rows = []
    for name, ids in SETS.items():
        if rows:
            pred = forecast(rows[:2])
            for k in ids:
                print("test", k, score(sector(k), pred))
        rows.extend(map(sector, ids))
        describe(rows)
        if name == sys.argv[1]:
            break
