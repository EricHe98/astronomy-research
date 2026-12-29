"""Retrospective stresses. None change the locked timing rule."""

from geometry import orbit, prediction, shape, P, ECC, INC, W0, interval
import numpy as np
from scipy.optimize import least_squares, brentq
from timings import GRID


def distort(t, y, events):
    """Force oppositely skewed profiles. Free depth, offset and slope per eclipse.
    Positive amplitude on the late side of B and early side of A mimics growth.
    """
    result = []
    for a in (0, 0.22, 0.40, 0.70):
        tc = []
        for j in (0, 1):
            timings = []
            for r in events[events.j == j].itertuples():
                h = (t - r.c) * 24
                use = abs(h) <= 12
                x = h[use]
                H = np.linalg.qr(np.vander(x, 2))[0]
                f = y[use] - H @ (H.T @ y[use])
                v = x[:, None] - GRID
                base = shape(v / 0.945, j, 220, 24 * np.median(np.diff(t)) / 0.945)
                B = base * (1 + (2 * j - 1) * a * np.tanh(v / 2))
                B -= H @ (H.T @ B)
                gain = np.maximum(0, -f @ B) ** 2 / np.sum(B**2, axis=0)
                timings.append(GRID[gain.argmax()])
            tc.append(np.mean(timings))
        result.append(tc[1] - tc[0])
    return np.array(result)


def widths(t, y, ev):
    """One width per type per sector, re-fitting event times at each width."""
    out = []
    for j, k in ev.groupby("j"):

        def residual(z):
            blocks = []
            for i, r in enumerate(k.itertuples()):
                h = (t - r.c) * 24
                use = abs(h) <= 12
                x = h[use]
                f = y[use]
                B = shape(
                    (x - z[i + 1]) / z[0], j, 220, 24 * np.median(np.diff(t)) / z[0]
                )
                H = np.column_stack([np.ones(len(x)), x, B])
                blocks.append(f - H @ np.linalg.lstsq(H, f, rcond=None)[0])
            return np.concatenate(blocks)

        out.append(
            least_squares(
                residual,
                np.r_[0.945, k.oc],
                bounds=(np.r_[0.6, k.oc * 0 - 4], np.r_[1.4, k.oc * 0 + 4]),
            ).x[0]
        )
    return np.array(out)


def quadrupole(e=ECC, a=0.0407 / np.sin(INC), q=0.639, mass=0.0938, r1=0.69, r2=0.54):
    t = r = 0
    for radius, spin, ratio in [(r1, 3.293, q), (r2, 14.05, 1 / q)]:
        term = 360 * 365.25 / P * (0.00465047 * radius / a) ** 5
        t += term * 15 * ratio * (1 + 1.5 * e**2 + 0.125 * e**4) / (1 - e**2) ** 5
        r += term * (P / spin) ** 2 * (1 + ratio) / (1 - e**2) ** 2
    gr = 360 * 365.25 / P * 3 * 1.4766 * mass / (a * 149597871 * (1 - e**2))
    return t, r, gr


def mechanics(gaps):
    t, y, err = np.array(gaps).T
    z = orbit(gaps)
    lo, hi = np.array([-1.0, 1.0])

    def dev(w):
        x = y - prediction(t, w)
        return np.sum(((x - np.average(x, weights=err**-2)) / err) ** 2) - z[4] - 1

    lo, hi = brentq(dev, lo, z[2]), brentq(dev, z[2], hi)
    turn = z[2]
    a, b, g = quadrupole()
    print(
        "rate",
        turn,
        lo,
        hi,
        "coefficients",
        a,
        b,
        g,
        "k2",
        (turn - g) / (a + b),
        "tides only",
        (turn - g) / a,
    )
    # Map the same gap change over 20 yr, varying published inputs
    # independently. This is sensitivity, not a joint posterior.
    rng = np.random.default_rng(8212)

    def draw(mu, s):
        return rng.normal(mu, s, 10000)

    e = draw(ECC, 0.0019)
    i = np.deg2rad(draw(88.49, 0.06))
    w = draw(W0, 0.5)
    t, r, gr = quadrupole(
        e,
        draw(0.0407, 0.0008) / np.sin(i),
        draw(0.639, 0.024),
        draw(0.0938, 0.0051),
        draw(0.69, 0.011),
        draw(0.54, 0.009),
    )
    goal = prediction(20, draw(turn, (hi - lo) / 2))
    l = np.full(len(e), -0.8)
    u = -l
    for _ in range(24):
        h = (l + u) / 2
        less = (interval(w + 20 * h, e, i) - interval(w, e, i)) * 24 < goal
        l = np.where(less, h, l)
        u = np.where(less, u, h)
    alt = brentq(
        lambda ecc: (interval(W0, ecc) - interval(W0)) * 24 - prediction(20, turn),
        0.2,
        0.4,
    )
    # Order of magnitude for circular coplanar distant perturber,
    # d(omega)/n ~ (3/4)(m3/M)(a/aout)^3 sqrt(1-e^2).
    ratio = (0.75 * 0.1 * np.sqrt(1 - ECC**2) / (turn * P / (360 * 365.25))) ** (1 / 3)
    print(
        "parameter spread",
        np.percentile((h - gr) / (t + r), [16, 50, 84]),
        "20 yr growth",
        prediction(20, turn),
        "static omega e",
        alt,
        "outer AU and years",
        ratio * 0.0407,
        P / 365.25 * np.sqrt(ratio**3 / 1.1),
    )
    return lo, hi


def resample(gaps, cal):
    """Repeat signed grid search under static eclipse timing.
    A whole sector is the resampling unit. Every simulation shares the
    limited real translates, so this is a noise check, not a tail probability.
    """
    rng = np.random.default_rng(179)
    t, y, s = np.array(gaps).T
    w = s**-2
    z = orbit(gaps)
    trial = np.linspace(-1, 1, 2001)
    H = prediction(t, trial[:, None])
    H -= np.average(H, axis=1, weights=w)[:, None]
    losses = (H * H) @ w
    ranks = []
    for i in range(16):
        Y = [rng.normal(0, s[0], 256)]
        for b, se in zip(cal, s[1:]):
            resid = b["static"][:, 3]
            Y.append(rng.choice(resid, 256) * se / np.sqrt(np.mean(resid**2)))
        ranks.extend(np.max(2 * (np.array(Y).T * w) @ H.T - losses, axis=1))
    db = z[3] - z[4]
    print(
        "static orbit search",
        sum(np.array(ranks) >= db),
        "/",
        len(ranks),
        "max",
        max(ranks),
    )
    a = orbit(gaps[:3])
    md = a[1] + prediction(t[3:], a[2])
    err1 = y[3:] - md
    err0 = y[3:] - a[0]

    def design(r):
        return np.column_stack(
            [
                np.ones(len(t)),
                (prediction(t, r + 0.0001) - prediction(t, r - 0.0001)) / 0.0002,
            ]
        )

    def pred_cost(H, x):
        cov = np.linalg.inv((H[:3].T * w[:3]) @ H[:3])
        V = np.diag(s[3:] ** 2) + H[3:] @ cov @ H[3:].T
        return x @ np.linalg.solve(V, x), np.sqrt(np.diag(V))

    l0, u0 = pred_cost(np.ones((len(t), 1)), err0)
    l1, u1 = pred_cost(design(a[2]), err1)
    print("forecast covariance", l0, l1, u0, u1, "gain", l0 - l1)
    return np.array(ranks)
