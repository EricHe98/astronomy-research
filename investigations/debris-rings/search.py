"""Fit floating waveforms and a flexible baseline to irregular sampling."""

import numpy as np
from scipy.optimize import minimize_scalar
from curve import mad

BANDS = {"A": (9.70, 10.15), "B": (10.90, 11.75), "C": (7.50, 7.80)}


def base(t):
    groups = np.cumsum(np.r_[0, np.diff(t) > 0.45])
    out = []
    for j in np.unique(groups):
        valid = groups == j
        mid = t[valid].min()
        end = t[valid].max()
        if end - mid < 0.25:
            out.append(valid.astype(float))
            continue
        knots = np.linspace(mid, end, 1 + int(np.ceil((end - mid) / 1.1)))
        for k in knots:
            out.append(np.maximum(0, 1 - abs(t - k) / (knots[1] - mid)) * valid)
    return np.array(out).T


def waves(t, f, h=3):
    phase = 2 * np.pi * f * (t[:, None] - t[0]) * np.arange(1, h + 1)
    return np.column_stack([np.cos(phase), np.sin(phase)])


class Search:
    def __init__(self, data, freqs=(), h=1, nh=3):
        self.data = data
        self.t, y, n = data.T
        self.w = np.sqrt(n / n.max())
        self.h = h
        t = self.t
        self.X = np.column_stack([base(t)] + [waves(t, f, nh) for f in freqs])
        self.Q = np.linalg.qr(self.w[:, None] * self.X, mode="reduced")[0]
        self.r = self.remove(y * self.w)
        self.s = mad(self.r)
        self.span = t[-1] - t[0]

    def remove(self, a):
        return a - self.Q @ (self.Q.T @ a)

    def wave(self, f):
        return self.remove(self.w[:, None] * waves(self.t, f, self.h))

    def fit(self, f):
        X = self.wave(f)
        c = np.linalg.lstsq(X, self.r, rcond=None)[0]
        model = X @ c
        return model @ model / self.s**2, c

    def grid(self, period=(6, 14), over=10):
        a, b = period
        return np.linspace(
            24 / b, 24 / a, 1 + int(np.ceil((24 / a - 24 / b) * self.span * over))
        )

    def matrix(self, freqs):
        return np.vstack(
            [np.linalg.qr(self.wave(f), mode="reduced")[0].T for f in freqs]
        )

    def scores(self, m, r=None):
        z = m @ (self.r if r is None else r) / self.s
        return (z.reshape((-1, self.h * 2) + z.shape[1:]) ** 2).sum(axis=1)

    def peak(self, period=(6, 14)):
        grid = self.grid(period)
        s = self.scores(self.matrix(grid))
        i = s.argmax()
        sol = minimize_scalar(
            lambda f: -self.fit(f)[0],
            bounds=(grid[max(i - 1, 0)], grid[min(len(grid) - 1, i + 1)]),
            method="bounded",
            options={"xatol": 1e-10},
        )
        return sol.x, -sol.fun


def blind(d):
    one = Search(d)
    f, q = one.peak()
    two = Search(d, [f], nh=1)
    g = two.grid()
    p = two.scores(two.matrix(g))
    p[abs(g - f) <= 1 / two.span] = -np.inf
    return 24 / f, q, 24 / g[p.argmax()], p.max()


def frequencies(d):
    # Start with fundamentals to avoid counting 3B as 2C. Then condition
    # each on all three harmonics of the other two fitted families.
    s = Search(d)
    ans = {k: s.peak(b)[0] for k, b in BANDS.items()}
    for _ in range(3):
        for k, b in BANDS.items():
            others = [f for j, f in ans.items() if j != k]
            ans[k] = Search(d, others).peak(b)[0]
    return ans


def block_trials(s, band, days, draws=8192):
    # For fixed nuisance frequencies, each independent sign change
    # applies to the whole block after removing the competing signals.
    groups = np.floor((s.t - s.t[0]) / days).astype(int)
    g = s.grid(band)
    m = s.matrix(g)
    pieces = np.add.reduceat(
        m * (s.r / s.s), np.r_[0, 1 + np.where(np.diff(groups))[0]], axis=1
    )
    rng = np.random.default_rng(20261229 + int(100 * days))
    signs = rng.choice([-1.0, 1.0], size=(pieces.shape[1], draws))
    peak = lambda x: (x.reshape(len(g), 2, -1) ** 2).sum(1).max(0)
    obs = peak(pieces.sum(axis=1))[0]
    sim = peak(pieces @ signs)
    return int((sim >= obs - 1e-8).sum()), np.percentile(sim, 99)


def assess(d, days=(1, 2)):
    freqs = frequencies(d)
    out = {}
    for k, f in freqs.items():
        s = Search(d, [v for j, v in freqs.items() if j != k])
        gain, c = s.fit(f)
        out[k] = [
            24 / f,
            gain,
            np.linalg.norm(c),
            np.arctan2(c[1], c[0]) / (2 * np.pi),
            *[n for dur in days for n in block_trials(s, BANDS[k], dur)],
        ]
    return out
