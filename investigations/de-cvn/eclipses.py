"""SPOC timing, BJD TDB. Fit independent baseline and depth at each eclipse."""

import numpy as np
from scipy.optimize import least_squares
from sky import T0, P

TW = 9204.572725
PW = 1.407939211
DAY = 86400.0


def windows(v, dt, wd=False, off=0.0, pdc=False):
    t = v[0] + 7000
    f, err = v[3:5] if pdc else v[1:3]
    good = (v[5] == 0) & np.isfinite(t + f + err) & (err > 0)
    t, f, err = t[good], f[good], err[good]
    T, p, r = (TW, PW, 1650) if wd else (T0, P, 3550)
    orbit = np.rint((t - T) / p - off).astype(int)
    d = (t - (T + p * (orbit + off))) * DAY
    # Leave the central interval and both shoulders covered over search range.
    keep = []
    for n in np.unique(orbit):
        k = (orbit == n) & (abs(d) < r)
        a = d[k]
        if a.size < 0.76 * 2 * r / dt or np.diff(np.r_[-r, a, r]).max() > max(
            75, 1.75 * dt
        ):
            continue
        keep.extend(np.flatnonzero(k))
    i = np.array(keep, int)
    a = np.stack([orbit[i], d[i], f[i], err[i]])
    return a


def shape(t, w, g, dt):
    # Full width at half-maximum w, ingress g, average over a cadence.
    x = w / 2 - abs(t)

    def step(u):
        return (
            np.maximum(u + (dt + g) / 2, 0.0) ** 2
            - np.maximum(u + (dt - g) / 2, 0.0) ** 2
            - np.maximum(u - (dt - g) / 2, 0.0) ** 2
            + np.maximum(u - (dt + g) / 2, 0.0) ** 2
        ) / (2 * dt * g)

    return step(x) - step(x - w)


class Curve:
    def __init__(self, a, dt, order=1):
        if a.shape[1] == 0:
            raise ValueError("No well-covered windows")
        self.a = a
        self.dt = dt
        n, t, y, err = a
        self.epochs, self.j = np.unique(n, return_inverse=True)
        self.err = err
        self.t = t
        self.y = y
        self.z = np.stack([(t / 3600) ** k for k in range(order + 1)])
        self.w = 1 / err**2

    def total(self, y):
        return np.bincount(self.j, weights=y)

    def solve(self, z):
        b = np.stack([self.total(a * self.y * self.w) for a in z], axis=1)
        m = np.stack(
            [[self.total(a * c * self.w) for a in z] for c in z], axis=-1
        ).transpose(1, 0, 2)
        return np.linalg.solve(m, b[:, :, None])[:, :, 0]

    def model(self, x):
        z = np.vstack([self.z, -shape(self.t - x[0], x[1], x[2], self.dt)])
        b = self.solve(z)
        pred = np.sum(b[self.j].T * z, axis=0)
        return pred, b

    def residual(self, x):
        return (self.y - self.model(x)[0]) / self.err

    def fit(self, wd=False, seed=None):
        lo, hi = (
            ([-400, 160, 40], [400, 420, 345])
            if wd
            else ([-1350, 1200, 20], [1350, 2050, 250])
        )
        if seed is None:
            w, g, spacing = (280, 205, 40) if wd else (1680, 85, 90)

            def score(t):
                x = [t, w, g]
                pred, b = self.model(x)
                return (
                    np.sum(((self.y - pred) / self.err) ** 2)
                    if np.median(b[:, -1]) > 0
                    else np.inf
                )

            seed = [min(np.arange(lo[0], hi[0] + 1, spacing), key=score), w, g]
        res = least_squares(
            self.residual,
            seed,
            bounds=(lo, hi),
            loss="soft_l1",
            f_scale=3,
            x_scale="jac",
            ftol=1e-10,
        )
        if not res.success:
            raise ArithmeticError(res.message)
        return res.x


def benchmark(a, dt):
    delayed = a.copy()
    delayed[1] += 123.5 if dt > 60 else -112.5
    curve = Curve(delayed, dt)
    x = curve.fit(True)
    b = curve.model(x)[1]
    x[0] -= 123.5 if dt > 60 else -112.5
    return [len(b), *x, np.median(b[:, -1] / b[:, 0])]


def assess_pair(a, dt, b=None):
    primary = Curve(a, dt)
    x = primary.fit()
    beta = primary.model(x)[1]
    groups = (a[0] - a[0].min()) // 5
    trials = np.array(
        [Curve(a[:, groups != g], dt).fit(seed=x) for g in np.unique(groups)]
    )
    n = len(trials)
    block = np.sqrt((n - 1) * np.mean((trials[:, 0] - trials[:, 0].mean()) ** 2))
    curv = Curve(a, dt, 2).fit(seed=x)[0]
    pdc = Curve(b, dt).fit(seed=x)[0] if b is not None else x[0]
    err = max(3.0, block, abs(curv - x[0]), abs(pdc - x[0]))
    return dict(
        n=len(beta),
        cycle=np.mean(primary.epochs),
        center=x[0],
        width=x[1],
        ingress=x[2],
        depth=np.median(beta[:, -1] / beta[:, 0]),
        groups=n,
        jackknife=block,
        curvature=curv,
        pdc=pdc,
        error=err,
    )


def tess_points(files):
    import json, pandas as pd

    out = []
    for h in json.loads(str(files["manifest"])):
        k = h["label"]
        if k.startswith("wd"):
            continue
        a = files[k]
        dt = round(h["cadence"])
        r = assess_pair(a, dt, files[k + "_pdc"])
        r.update(sector=h["sector"], dt=dt)
        out.append(r)
    return pd.DataFrame(out)


def add_tess(d, f, curvature=False):
    import pandas as pd

    a = f.loc[f.dt == 120]
    return pd.concat(
        [
            d,
            pd.DataFrame(
                dict(
                    cycle=a.cycle,
                    oc=a.curvature if curvature else a.center,
                    err=a.error,
                    src="TESS",
                    group="TESS" + a.sector.astype(str),
                )
            ),
        ],
        ignore_index=True,
    )
