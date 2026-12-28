"""Retrospective joint timing and the cross-survey alignment stress tests."""

import numpy as np
import pandas as pd
from clocks import P0, Clock, modes
from scipy.optimize import minimize_scalar


def combine(d, a, separate=False):
    z = a.copy()
    z["exptime"] = z.expTime
    z["filtercode"] = "PS" + z.filterID.astype(str) if separate else "PS"
    z["oid"] = z.filterID
    z["mag"] = -2.5 * np.log10(1 + z.y)
    z["magerr"] = 2.5 / np.log(10) * z.s
    z["flagged"] = False
    z["dt"] = z["wt"] = ""
    return pd.concat([d, z[[k for k in d if k in z]]], ignore_index=True).sort_values("t")


class Joint(Clock):
    def __init__(self, d, offsets=False, slip=None, h=2, exact=True):
        super().__init__(d, h=h, freephase=offsets, drift=slip is not None, exact=exact)
        self.slip = slip
        self.options = dict(offsets=offsets, slip=slip, h=h, exact=exact)
        if any(b.startswith("PS") for b in self.band):
            m = d.filtercode.str.startswith("PS").to_numpy()
            self.s[m] = d.magerr.to_numpy()[m]

    def design(self, v, years):
        if not self.drift:
            return super().design(v, years)
        # Explicitly distinguish a drift in Gaia, ZTF or all ground data.
        g = self.g
        self.g = ~{"space": g, "ztf": np.isin(self.code, ["zg", "zr"]), "ground": ~g}[self.slip]
        try:
            return super().design(v, years)
        finally:
            self.g = g


def compare(d, offsets=False, slip=None, h=2, rate=None, years=None, jack=True, exact=True):
    def run(a, start=None):
        c = Joint(a, offsets, slip, h, exact)
        f = c.fit(rate, years, start=start)
        return f

    f = run(d, [-195.0, 0.11, -6.84, 0.0, 0.0, 0.0])
    if jack:
        season = np.floor((d.t - 57935) / 365.25).astype(int) + 2017
        a = np.array([run(d[season != k], f["v"])["v"] for k in sorted(season.unique())])
        f["jack"] = np.cov(a.T, ddof=0) * (len(a) - 1)
        f["err"] = np.sqrt(np.diag(f["jack"] + f["formal"]))
        f["range"] = np.array([a[:, 2].min(), a[:, 2].max()])
    return f


def wild(d, free):
    # Local score for curvature at the best fixed-rate clock. Numerical
    # derivatives profile the photometric coefficients, then remove the
    # period and epoch directions. Flip seasons, never individual points.
    c = Joint(d, offsets=free)
    v = compare(d, offsets=free, rate=0, jack=False)["v"]

    def diff(i):
        h = [0.005, 0.0001, 0.001][i] * np.eye(6)[i]
        return (c.resid(v + h) - c.resid(v - h)) / (2 * h[i])

    x = np.stack([diff(1)] if free else [diff(0), diff(1)], axis=1)
    u = diff(2)
    a = u - x @ np.linalg.lstsq(x, u, rcond=None)[0]
    contrib = a * c.resid(v)
    scores = np.array([contrib[c.season == k].sum() for k in np.unique(c.season)])
    signs = 1 - 2 * ((np.arange(2 ** len(scores))[:, None] >> np.arange(len(scores))) & 1)
    return dict(
        scores=scores,
        trials=len(signs),
        both=int((abs(signs @ scores) >= abs(scores.sum()) - 1.0e-7).sum()),
    )


def global_null(d):
    # Re-optimize the free-phase model on a common period/rate grid under
    # all season sign flips of the *restricted* fit. A local diagnostic,
    # conditional on symmetric residuals and the established orbital mode.
    c = Joint(d, offsets=True)
    v = compare(d, offsets=True, rate=0, jack=False)["v"]
    y = c.model(v)[0]
    years = np.unique(c.season)
    diff = (c.y - y)[:, None] * (c.season[:, None] == years)
    obs = (
        np.column_stack([y - d.groupby("oid").mag.transform("median").to_numpy(), diff])
        / c.s[:, None]
    )
    signs = 1.0 - 2.0 * ((np.arange(2 ** len(years))[:, None] >> np.arange(len(years))) & 1)
    # Compress the data to design-space projections for each trial.
    S = np.column_stack([np.ones(len(signs)), signs])
    best = np.zeros(len(signs))
    fixed = best.copy()
    ms = np.arange(-30, 31) * 0.025
    rates = np.arange(-30, 31) * 0.5
    for q in rates:
        trial = []
        for p in ms:
            u = v.copy()
            u[1:3] = [p, q]
            X = c.design(u, None) / c.s[:, None]
            Q = np.linalg.solve(np.linalg.cholesky(X.T @ X), X.T @ obs)
            trial.append(Q.T @ Q)
        # Upper triangle with diagonals. No reweighting by the outcome.
        A = np.asarray(trial)
        i, j = np.triu_indices(S.shape[1])
        if q == rates[0]:
            products = ((S[:, i] * S[:, j]) * (1 + (i != j))).T.copy()
        scores = (A[:, i, j] @ products).max(axis=0)
        if q == 0:
            fixed = scores
        best = np.maximum(best, scores)
    delta = best - fixed
    return dict(
        trials=len(delta),
        observed=delta[0],
        exceed=int((delta >= delta[0] - 1.0e-6).sum()),
        percentiles=np.percentile(delta, [50, 95, 99, 99.9]),
    )


def aliases(d, free):
    c = Joint(d, offsets=free)
    best = compare(d, offsets=free, jack=False)
    out = {}
    for key, rate in [("changing", None), ("constant", 0.0)]:
        modeset = modes(d, lambda a: Joint(a, offsets=free), rate)
        out[key] = [dict(ms=m["v"][1], rate=m["v"][2], chi=m["chi"]) for m in modeset[:4]]
    # Explicitly miscount 1 or 2 *brightness* cycles early, pivot around
    # the late survey. Allow the optimizer to migrate back to the true mode.
    t = d.t.to_numpy()
    center = np.mean(t[d.filtercode != "PS"])
    delta = 86400 * (center - 59000) / P0
    early = 86400 * (center - np.mean(t[d.filtercode == "PS"])) / P0
    unit = np.array([delta**2, -2000 * delta, 2e12 / P0, 0, 0, 0]) * (P0 / 2) / early**2
    out["missed_cycles"] = []
    for j in (-2, -1, 1, 2):
        f = c.fit(start=best["v"] + j * unit)
        out["missed_cycles"].append(dict(start=j, ms=f["v"][1], rate=f["v"][2], chi=f["chi"]))
    return out


def phase_diagnostic(d, fit):
    """PS1 delay relative to the two ZTF passbands, with local period/rate covariance."""
    c = Joint(d, offsets=True)
    v = fit["v"]
    X = c.design(v, None)
    b = np.array([fit["coef"][key] for key in c.labels])
    deriv = [
        (c.design(v + dv, None) - c.design(v - dv, None)) @ b / (2 * dv[i])
        for i, dv in enumerate(np.diag([0.0, 2e-5, 3e-4, 0.0, 0.0, 0.0]))
        if i in (1, 2)
    ]
    J = np.column_stack([X, *deriv]) / c.s[:, None]
    g = np.zeros(J.shape[1])
    delay = 0.0
    for band, weight in (("PS", 1.0), ("zg", -0.5), ("zr", -0.5)):
        k = [c.labels.index(band + "2" + term) for term in "cs"]
        x, y = b[k]
        factor = weight * P0 / (4 * np.pi)
        delay += factor * np.arctan2(y, x)
        g[k] = factor * np.array([-y, x]) / (x * x + y * y)
    ps = c.code == "PS"
    return dict(
        delay=delay,
        formal=np.sqrt(g @ np.linalg.solve(J.T @ J, g)),
        ps_chi=float(np.sum(c.resid(v)[ps] ** 2)),
        conditional_dof=int(ps.sum() - 5 - 4),
    )


def variants(d, sets):
    w, ap = sets["field"], sets["aperture"]
    z = d[d.filtercode != "G"]
    g = d[d.filtercode == "G"]
    full = combine(d, w)
    r = combine(z, w)
    cases = {
        "training": (d, {}),
        "fieldPS": (full, {}),
        "AFflags": (full[~full.flagged], {}),
        "boxG": (full, {"exact": False}),
        "allphase": (full, {"offsets": True}),
        "ztfslip": (full, {"offsets": True, "slip": "ztf"}),
        "groundslip": (full, {"offsets": True, "slip": "ground"}),
        "gaia+PS": (combine(g, w), {}),
        "ztf": (z, {}),
        "gaia": (g, {}),
        "ground": (r, {}),
        "steady": (r, {"rate": 0.0}),
        "wobble": (r, {"rate": 0.0, "years": 15}),
        "free": (r, {"offsets": True}),
        "free0": (r, {"offsets": True, "rate": 0.0}),
        "groundDrift": (r, {"offsets": True, "slip": "ztf"}),
        "splitDrift": (combine(z, w, separate=True), {"offsets": True, "slip": "ztf"}),
        "harmonics": (r, {"h": 4}),
        "apFree": (combine(z, ap), {"offsets": True}),
        "noY": (combine(z, w[w.filterID != 5]), {}),
        "noZY": (combine(z, w[w.filterID < 4]), {}),
        "onlyGR": (combine(z, w[w.filterID < 3]), {}),
        "no8": (combine(z, w.iloc[8:]), {}),
        "splitFilters": (combine(z, w, separate=True), {}),
        "splitFree": (combine(z, w, separate=True), {"offsets": True}),
    }
    for k, p in sets.items():
        if k == "field":
            continue
        cases["gr+" + k] = (combine(z, p), {})
    fits = {k: compare(v, **opt) for k, (v, opt) in cases.items()}
    grid = {}
    for ys in [10, 12, 15, 18, 20, 25, 30, 50]:
        grid[ys] = {}
        for rate in [0.0, -4.86, -8.14]:
            f = compare(full, rate=rate, years=ys, jack=False)
            grid[ys][str(rate)] = dict(chi=f["chi"], tau=np.linalg.norm(f["v"][3:5]), v=f["v"])
    return fits, grid


def timing(d, fit):
    """Display-only timing slices. Hold the ground waveform and zero points
    fixed. Shift all harmonics together. Mark multimodal intervals explicitly."""
    c = Joint(d)
    b = np.array([fit["coef"][label] for label in c.labels])
    result = []
    from physics import delay

    ts = d.t.to_numpy()
    # Pool sparse early points in chronological blocks, keeping nights intact.
    labels = np.where(c.code == "PS", np.digitize(ts, [55700, 56330]) + 1, c.season)
    for label in np.unique(labels):
        m = labels == label
        test = Joint(d[m])
        base = fit["v"].copy()
        a = np.array([b[c.labels.index(k)] for k in test.labels])

        def loss(x):
            v = base.copy()
            v[0] += x
            diff = (test.y - test.design(v, None) @ a) / test.s
            return diff @ diff

        grid = np.arange(-308, 309, 2)
        costs = np.array([loss(x) for x in grid])
        mid = grid[costs.argmin()]
        res = minimize_scalar(loss, bounds=(mid - 3, mid + 3), method="bounded")
        assert res.success
        t = np.average(ts[m], weights=test.s**-2)
        obs = delay(t, fit)[0] + res.x
        # Broaden unit-delta profile errors for residual scatter, jackknife
        # by night. Intervals conditional on the adopted brightness cycle.
        good = costs < res.fun + max(1, res.fun / (sum(m) - 1))
        # Recompute the same profile sums leaving a whole night out.
        night = np.floor(ts[m] - 0.8)

        def terms(x):
            v = base.copy()
            v[0] += x
            return ((test.y - test.design(v, None) @ a) / test.s) ** 2

        terms_grid = np.stack([terms(x) for x in grid])
        ix = np.unique(night, return_inverse=True)[1]
        sub = costs[:, None] - terms_grid @ np.eye(ix.max() + 1)[ix]
        leave = grid[np.argmin(sub, axis=0)]
        jack = np.std(leave) * np.sqrt(len(leave) - 1)
        extent = max(1, abs(grid[good] - res.x).max() + 1)
        result.append(
            dict(
                group=int(label),
                n=int(sum(m)),
                t=t,
                oc=obs,
                profile=extent,
                jack=jack,
                err=max(extent, jack),
                multiple=bool(np.any(np.diff(grid[good]) > 2)),
            )
        )
    return result
