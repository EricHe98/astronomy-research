"""Pre-cut scan predictions, their held-out costs and full searches."""

import numpy as np

from power import FLOOR, P, fixed
from search import CUT, Search, design, groups, outer, partial, plate, weights


def read(early=True):
    tab = np.loadtxt(
        "early.csv" if early else "late.csv", dtype=str, delimiter=",", skiprows=1
    )
    d = np.load("design.npz")
    idx = np.array([list(d["keys"]).index(s) for s in tab[:, 0]])
    a = np.c_[d["a"][idx], tab[:, 5:].astype(float)]
    assert np.all((a[:, 0] < CUT) == early) and np.all(np.diff(a[:, 0]) >= 0)
    np.testing.assert_allclose(
        a[:, [0, 4, 5, 6]], tab[:, 1:5].astype(float), atol=0.0001
    )
    return a


def pre(a):
    y = a[:, 7] - outer(a)[0]
    s = Search(a, FLOOR)
    score, chi = s.scores(y)
    z = score.max() / max(1, (chi[0] - score.max()) / (len(a) - 12))
    series = s.refine(y)
    r = fixed(a, y)
    print("grid max, null cost", round(z, 2), round(chi[0], 2))
    print("219.15d", r)
    for v in series:
        print(
            v["orbit"].round(6),
            v["coef"].round(4),
            "axis,gain,cost",
            np.round([v["amp"], v["gain"], v["cost"]], 3),
            v["ok"],
        )
    top = series[0]
    return z, top, r


def forecasts(a):
    _z, v, r = pre(a)
    return np.vstack([np.r_[P, 0, 0, r["coef"]], np.r_[v["orbit"], v["coef"]]])


def hold(a, prediction):
    period, ecc, phase, *b = prediction
    signal = design(a, period, ecc, phase) @ np.array(b)
    y = a[:, 7] - outer(a)[0]
    e = weights(a, FLOOR)
    q = np.linalg.qr(plate(a) / e[:, None])[0]
    r = partial(y / e, q)
    k = partial(signal / e, q)
    best = r @ k / (k @ k)
    return np.array(
        [r @ r, (r - k) @ (r - k), 2 * r @ k - k @ k, best, 1 / np.linalg.norm(k)]
    )


def scramble(a, n=4096):
    s = Search(a, FLOOR)
    y = a[:, 7] - outer(a)[0]
    v = partial(y / s.err, s.q) * s.err
    g = groups(a)
    rng = np.random.default_rng(5151)
    z = []
    for k in range(n // 128):
        f = rng.choice([-1, 1], size=(g.max() + 1, 128))[g]
        gains, cost = s.scores(v[:, None] * f)
        peak = gains.max(0)
        z.extend(peak / np.maximum(1.0, (cost - peak) / (len(a) - 12)))
    gains, cost = s.scores(y)
    peak = gains.max()
    obs = peak / max(1, (cost[0] - peak) / (len(a) - 12))
    print(
        "group signs",
        obs,
        np.percentile(z, [50, 95, 99]),
        sum(np.array(z) >= obs - 1.0e-8),
    )
    return np.array(z)
