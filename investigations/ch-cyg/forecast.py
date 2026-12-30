"""Historical orbit refit, independent forecast checks and ARAS sensitivity."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from velocities import (
    LONG,
    SHORT,
    CIRC,
    remove,
    season,
    offsets,
    scan,
    nights,
    wave,
    short,
    simulations,
)


def irfit():
    g = pd.read_csv("infrared.csv")
    t = g.hjd.to_numpy()
    v = g.rv.to_numpy()

    def model(z):
        return wave(t, *z[:5]) + wave(t, *z[5:10]) + z[10]

    p = LONG + SHORT + [-59.91]
    assert np.max(abs(model(p) + g.oc - v)) < 0.02

    def fit(k):
        z = least_squares(lambda a: (model(a) - v)[k], p, x_scale="jac", max_nfev=250).x
        return z

    z = fit(t > 0)
    years = season(t)
    jk = np.array([fit(years != j) for j in np.unique(years)])
    print(
        "infrared solution, RMS, seasonal scatter",
        np.round(z, 4),
        np.mean((model(z) - v) ** 2) ** 0.5,
        np.round(np.std(jk, axis=0) * np.sqrt(len(jk) - 1), 4),
    )
    return z, jk


def stats(t, y, A, pred, year=None):
    r, q = remove(A, np.column_stack((y, pred))).T
    scale = r @ q / (q @ q)
    return np.array(
        [
            np.mean(r * r) ** 0.5,
            np.mean((r - q) ** 2) ** 0.5,
            scale,
            (2 * r @ q - q @ q) / len(r),
        ]
    )


def test(t, y, A, mode=SHORT):
    return stats(t, y - wave(t, *LONG), A, wave(t, *mode))


def segment(t, y, A, mode=SHORT):
    u = season(t)
    z = test(t, y, A, mode)
    js = np.array(
        [test(t[k], y[k], A[k], mode) for k in (u != a for a in np.unique(u))]
    )
    return z, js.std(axis=0) * np.sqrt(len(js) - 1), js


def phase(t, y, A, mode):
    # Shift only the short waveform in time, retaining its shape and amplitude.
    x = remove(A, y - wave(t, *LONG))
    a = np.linspace(-0.5, 0.5, 1001)
    Q = remove(A, wave(t[:, None] - a * mode[0], *mode))
    score = np.sum((x[:, None] - Q) ** 2, axis=0)
    return a[score.argmin()], np.sqrt(score.min() / len(t))


def review(d):
    t = d.hjd.to_numpy()
    y = d.rv.to_numpy()
    A = offsets(d.obs.to_numpy())
    b = t.mean()
    for m in (SHORT, CIRC):
        z, e, js = segment(t, y, A, m)
        print(
            "long, joint, scale, mean square gain",
            np.round(z, 4),
            "jackknife",
            np.round(e, 4),
            "deleted min gain",
            js[:, 3].min(),
            "phase lag",
            phase(t, y, A, m),
        )
    for v in ["simple", "raw", "band1", "band2", "band3"]:
        print(v, np.round(test(t, d[v].to_numpy(), A), 3))
    for o in d.obs.unique():
        k = (d.obs != o).to_numpy()
        print(
            "drop",
            o,
            np.round(test(t[k], y[k], A[k]), 3),
            "alone",
            np.round(test(t[~k], y[~k], A[~k]), 3),
        )
    u = (t - b) / 1000
    print("trend", stats(t, y, np.column_stack((A, u, u * u, u**3)), short(t)))
    print(
        "100d",
        test(
            t,
            y,
            np.column_stack(
                (A, np.cos(t * 2 * np.pi / 100), np.sin(t * 2 * np.pi / 100))
            ),
        ),
    )
    print("search after long", scan(t, y - wave(t, *LONG), A)[0])
    print(
        "fixed calibration",
        simulations(
            t, A, remove(A, y - wave(t, *LONG) - short(t)), short(t), noise=2.41
        ),
    )
    print(
        "response",
        remove(A, short(t)) @ (d.added - y) / (remove(A, short(t)) @ short(t)),
    )
    p, jk = irfit()
    res = np.array([stats(t, y - wave(t, *j[:5]), A, wave(t, *j[5:10])) for j in jk])
    print(
        "new old forecast",
        stats(t, y - wave(t, *p[:5]), A, wave(t, *p[5:10])),
        res.std(0) * np.sqrt(len(jk) - 1),
    )
