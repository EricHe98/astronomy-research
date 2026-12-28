"""Profile out the separation velocity at every hypothesized split date."""

import numpy as np
from scipy.optimize import minimize_scalar

from dynamics import date


def nightly(table, i=5, floor=0.01):
    # The catalogue errors include shared WCS uncertainty. Retain them,
    # the observed scatter of the mean, or a night floor, whichever is largest.
    rows = []
    for d in np.unique(table[:, 0].astype(int)):
        a = table[table[:, 0].astype(int) == d]
        y = a[:, i : i + 2]
        w = a[:, i + 2 : i + 4] ** -2
        avg = np.average(y, axis=0, weights=w)
        scatter = np.std(y, axis=0, ddof=1) / np.sqrt(len(y)) if len(y) > 1 else 0.0
        rows.append(
            np.r_[
                a[:, 0].mean(),
                avg,
                np.maximum(np.maximum(w.sum(0) ** -0.5, scatter), floor),
            ]
        )
    return np.array(rows)


BRANCHES = [
    (date("2011-04-01"), date("2013-01-01")),
    (date("2013-01-01"), date("2015-03-01")),
]


class Analysis:
    def __init__(self, orbit, obs, force=None):
        self.orbit = orbit
        self.obs = obs
        self.p = orbit.matrix(obs[:, 0])
        self.cols = [0, 1, 2] + ([] if force is None else [force])
        self.target = (obs[:, 1:3] / obs[:, 3:5]).ravel()

    def design(self, t):
        return self.orbit.impulse(t)[:, self.cols]

    def fit(self, t):
        a = self.p @ self.design(t)
        a = (a / self.obs[:, 3:5, None]).reshape(-1, len(self.cols))
        v = np.linalg.lstsq(a, self.target, rcond=None)[0]
        return np.sum((a @ v - self.target) ** 2), v

    def search(self, lo, hi):
        grid = np.linspace(lo, hi, int((hi - lo) / 5) + 1)
        y = np.array([self.fit(t)[0] for t in grid])
        idx = np.r_[
            0, np.flatnonzero((y[1:-1] < y[2:]) & (y[1:-1] <= y[:-2])) + 1, len(y) - 1
        ]
        options = [grid[0], grid[-1]]
        for j in idx[1:-1]:
            out = minimize_scalar(
                lambda t: self.fit(t)[0],
                bounds=(grid[j - 1], grid[j + 1]),
                method="bounded",
                options={"xatol": 0.001},
            )
            assert out.success
            options.append(out.x)
        return sorted(
            [(self.fit(t)[0], t, self.fit(t)[1]) for t in options], key=lambda a: a[0]
        )

    def solution(self, limit, epochs):
        cost, t, v = self.search(*limit)[0]
        mat = self.design(t)
        deriv = (self.design(t + 0.01) - self.design(t - 0.01)) @ v / 0.02
        jac = np.column_stack([deriv, mat])
        a = ((self.p @ jac) / self.obs[:, 3:5, None]).reshape(-1, len(v) + 1)
        cov = np.linalg.inv(a.T @ a)
        q = self.orbit.matrix(epochs)
        f = q @ jac
        return (
            cost,
            t,
            v,
            np.sqrt(cov[0, 0]),
            q @ mat @ v,
            f @ cov @ f.transpose(0, 2, 1),
        )
