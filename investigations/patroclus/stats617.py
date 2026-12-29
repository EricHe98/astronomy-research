"""Block resampling and fixed-reference forecasts for an unresolved pair."""

from dynamics import LOW, EQUAL, vanish, orcus
import numpy as np

L = 0.444


def tangent(z):
    return z[["d" + str(i) for i in range(6)]].values


def groups(t):
    return (np.diff(t, prepend=t[0]) > 1).cumsum()


def response(x, l, w):
    """Photocentre at infinity, otherwise maximize the sum of matched Gaussian line profiles."""
    if np.all(np.isinf(w)):
        return np.broadcast_to(l, np.broadcast(x, l).shape)
    # For |x| < 2w only one maximum. Outside, follow the higher one.
    r = np.array(l)
    for i in range(50):
        r = 1 / (1 + (1 / l - 1) * np.exp((0.5 - r) * (x / w) ** 2))
    return r


def trial(t, x, D, ctrl, draws=8192):
    """Draw complete comparison nights, not individual Gaia CCDs."""
    g = groups(t)
    pieces = []
    for n, c in ctrl.groupby("mp"):
        for _, u in c.groupby(groups(c.jd.values)):
            pieces.append(u.res.values)
    rng = np.random.default_rng(617)
    val = np.array([np.resize(r, 4) for r in pieces])
    vec = rng.integers(len(pieces), size=(draws, g.max() + 1))
    assert max(np.bincount(g)) <= 4
    y = val[vec[:, g], np.array([sum(g[:j] == k) for j, k in enumerate(g)])]
    v = vanish(D, x)
    misses = []
    bias = y @ v / (v @ v)
    print(
        "Blocks",
        len(val),
        "trials",
        draws,
        "leverage",
        np.linalg.norm(v),
        "noise slope 2.5/50/97.5",
        np.quantile(bias, [0.025, 0.50, 0.975]),
    )
    # Common offset in unknown bandpass, plus light variation, plus scan-dependent phase/shape noise.
    l = np.clip(
        L + rng.normal(0, 0.014, (draws, 1)) + rng.normal(0, 0.019, vec.shape)[:, g],
        0.36,
        0.54,
    )
    err = rng.normal(0, 1.5, vec.shape)[:, g]
    for width in [np.inf, 90.0, 55.0, 45.0]:
        # Construct both hypotheses on the same draws. No knowledge of simulated labels in the fit.
        raw = (y + err + response(x, l, width) * x) @ v / (v @ v)
        label = rng.integers(2, size=draws)
        b = np.where(label == 0, LOW, EQUAL)
        rec = L - (raw - b)
        chose = rec > (LOW + EQUAL) / 2
        misses.append(sum(chose != label))
        print(
            "width",
            width,
            "input size/correct for low then equal",
            [
                (sum(label == j).item(), int(sum((label == j) & (chose == label))))
                for j in range(2)
            ],
            "bias",
            np.round(np.percentile(rec - b, [2.5, 50, 97.5]), 4),
        )
    print("Control slope sd", bias.std())
    return np.array(misses)


def fit(z, xcol="x", use="res", l=L, w=np.inf, kind="orbit"):
    x = z[xcol].values
    y = z[use].values
    D = tangent(z)
    if kind == "raw":
        D = D[:, :0]
    r = vanish(D, y - response(x, l, w) * x)
    v = vanish(D, x)
    b = -v @ r / (v @ v)
    s = np.sum((r + v * b) ** 2)
    dof = len(x) - D.shape[1] - 1
    score = lambda t: np.sum((r + v * t) ** 2)
    return np.array(
        [
            b,
            np.sqrt(s / dof / (v @ v)),
            np.sqrt(s / dof),
            np.linalg.norm(v),
            s,
            score(LOW),
            score(EQUAL),
            vanish(D, y) @ vanish(D, y),
        ]
    )


def delete(z, block, **kw):
    best = fit(z, **kw)
    r = np.array([fit(z[block != j], **kw)[0] for j in np.unique(block)])
    return np.r_[best, np.std(r) * np.sqrt(len(r) - 1), r.min(), r.max()]


def benchmark(c, h):
    from scipy.optimize import minimize_scalar

    def cost(dt):
        return np.sum(
            (
                (orcus(h[:, 0] + dt, h[:, 1], h[:, 2], h[:, 3]) - h[:, 4:6])
                / np.maximum(2, h[:, 6:])
            )
            ** 2
        )

    r = minimize_scalar(cost, bounds=(-1, 1), method="bounded", options={"xatol": 1e-7})
    assert r.success
    print("Orcus phase (days), HST costs", r.x, cost(0), cost(r.x))
    pa = np.radians(c.position_angle_scan.values)
    for dt, w in [(0, 0), (r.x, 0), (r.x, 55)]:
        p = orcus(c.jd.values + dt, c.ra.values, c.dec.values, c.dist.values)
        x = p[:, 0] * np.sin(pa) + p[:, 1] * np.cos(pa)
        D = tangent(c)
        v = vanish(D, x)
        y = vanish(
            D, c.res.values - 0.0878 * np.exp(-0.5 * (x / max(w, 0.001)) ** 2) * x
        )
        b = -(v @ y) / (v @ v)
        print(
            "Orcus", len(c), dt, w, "mass fraction", b, "RSS", (y + b * v) @ (y + b * v)
        )
    assert len(c) == 69 and abs(b - 0.13355) < 0.0001


def rivals(z):
    """Retrospective peak-response grid around the low-mass and equal-density references.
    Test if a common unresolved light ratio can rescue either when the width can change.
    """
    for cap in [80, 200]:
        a = z[(z.n >= 3) & (abs(z.x) <= cap)]
        D = tangent(a)
        x = a.x.values
        y = a.res.values
        P = vanish(D, np.eye(len(a)))
        v = P @ x
        w = np.r_[np.arange(36, 101), np.inf]
        l = np.arange(400, 491) / 1000
        ww, ll = np.meshgrid(w, l)
        ww = ww.ravel()
        ll = ll.ravel()
        r = (y - response(x, ll[:, None], ww[:, None]) * x) @ P
        best = -r @ v / (v @ v)
        for label, b in [
            ("free", best),
            ("low", np.full_like(best, LOW)),
            ("equal", np.full_like(best, EQUAL)),
        ]:
            rss = np.sum((r + b[:, None] * v) ** 2, axis=1)
            i = rss.argmin()
            print(
                "Response grid",
                cap,
                label,
                "width, light, b, RSS",
                ww[i],
                ll[i],
                round(b[i], 5),
                round(rss[i], 2),
            )
