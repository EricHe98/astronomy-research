"""Predict the pulse on SPHEREx bands without re-fitting its clock or phase."""

import numpy as np
import pandas as pd
from model import BASE, basis, clock
from pulses import FORECAST, nodes, score
from transfer import transfer


def design(a, key):
    t = a.t.to_numpy()
    return sum(
        w * basis(clock(t, x, q), a.dt.to_numpy(), BASE + 0.001 * x, sur=True)[:, 1:]
        for (x, q), w in nodes(FORECAST, key)
    )


def prepare(a):
    a = a.sort_values("t").copy()
    a["window"] = (a.t.diff() > 10).cumsum()
    a["block"] = a.groupby("det").t.transform(lambda t: (t.diff() > 10).cumsum())
    return a[a.status == "ok"].copy()


def stats_spx(a, y="flux", key="reported", inflate=False, order=1):
    a = a.dropna(subset=[y]).reset_index(drop=True)
    X = design(a, key)
    v = a[y].to_numpy()
    assert np.all(np.isfinite(v))
    e = a.sigma.to_numpy()
    if inflate:
        e = e * np.sqrt(np.maximum(1.0, a.chi.to_numpy()))
    S = np.c_[X, v] / e[:, None]
    for _, r in a.groupby(["det", "block"]):
        ix = r.index
        w = r.wl.to_numpy()
        T = np.vander(w - w.mean(), N=order + 1, increasing=True) / e[ix, None]
        S[ix] -= T @ np.linalg.pinv(T) @ S[ix]
    groups = np.unique(a.window)
    # Shared phase rotation across detectors within an observing campaign.
    H = np.array([S[a.window == j].T @ S[a.window == j] for j in groups])
    return H[:, :4, :4], H[:, :4, 4], groups, len(a)


def pairs(a, k):
    """Only physical dichroic mates. Require matching exposure and epoch."""
    blue = a[a.det == k].copy()
    red = a[a.det == k + 3].copy()
    for part in (blue, red):
        part["exposure"] = part.file.str.split("D").str[0]
    q = blue.merge(red, on="exposure", suffixes=("", "_red"), validate="one_to_one")
    assert (q.mjd - q.mjd_red).abs().max() * 86400 < 0.002
    assert (q.window == q.window_red).all()
    q["sigma"] = np.hypot(q.sigma, q.sigma_red)
    q["blue"] = q.flux
    for col in ("flux", "wide", "raw", "flex", "mobile", "leak", "ctrl2", "ctrl3", "contamination", *[c for c in a if c.startswith("field_")]):
        q[col] -= q[col + "_red"]
    return q


def compare(q, c, key="reported", reps=4096):
    """Retrospective contrast. Keep within-window times, spectra and masks together."""
    from pulses import rotate

    g, b, v, n = stats_spx(q, key=key)
    informative = np.einsum("i,vij,j->v", c, g, c) > 1.0e-9
    args = g[informative], b[informative], v[informative], n
    g, b, v, n = args
    r = transfer(args, c)
    pred = score(args, c)
    y = q.copy()
    # Null statistic is the coherently signed template amplitude. A single
    # phase rotation per observing window applies to BOTH detectors.
    rot = rotate(len(v), reps, seed=3122) @ c
    num = np.einsum("rvi,vi->r", rot, b)
    den = np.einsum("rvi,vij,rvj->r", rot, g, rot)
    tails = int(np.sum(num / np.sqrt(den) >= r["alpha"] / r["formal"] - 1.0e-9))
    out = dict(
        **r,
        tails=tails,
        reps=reps,
        tail=(tails + 1) / (reps + 1),
        nominal=pred["p"],
        terms=pred["terms"],
        free=score(args, reps=0)["coef"],
    )

    def scale(tt, field="flux", **kwargs):
        return transfer(stats_spx(tt.dropna(subset=[field]), field, key, **kwargs), c)["alpha"]

    for field in (
        "blue",
        "flux_red",
        "wide",
        "flex",
        "mobile",
        "raw",
        "leak",
        "contamination",
        "ctrl2",
        "ctrl3",
    ):
        out[field] = scale(q, field)
    out["quadratic"] = scale(q, order=2)
    out["constant"] = scale(q, order=0)
    # One unit of identical varying flux in both detectors, propagated through
    # different sub-pixel offsets, PSFs and masks at the paired exposures.
    y["injected"] = (design(q, key) @ c) * (q.transfer - q.transfer_red)
    out["fake"] = scale(y, "injected")
    out["visits"] = (b @ c / np.einsum("i,vij,j->v", c, g, c)).tolist()
    # Include white-noise miscalibration from the actual differenced residuals.
    resid, df = 0.0, -1
    T = design(q, key) @ c
    for _, a in q.groupby("window"):
        w = a.wl.to_numpy()
        X = np.c_[np.ones(len(w)), w - w.mean()] / a.sigma.to_numpy()[:, None]
        yy = (a.flux.to_numpy() - r["alpha"] * T[a.index]) / a.sigma.to_numpy()
        resid += np.sum((yy - X @ np.linalg.pinv(X) @ yy) ** 2)
        df += len(yy) - np.linalg.matrix_rank(X)
    out["resid_scale"] = np.sqrt(resid / df)
    out["stat"] = max(
        r["formal"] * max(1, out["resid_scale"]),
        r["jack"],
        np.sqrt((out["ctrl2"] ** 2 + out["ctrl3"] ** 2) / 2),
    )
    out["systematic"] = max(
        abs(out[j] - r["alpha"]) for j in ["wide", "flex", "raw", "quadratic", "constant"]
    )
    out["fixed_err"] = np.hypot(out["stat"], out["systematic"])
    out["systematic"] = max(out["systematic"], abs(out["mobile"] - r["alpha"]))
    out["err"] = np.hypot(out["stat"], out["systematic"])
    return out


def equal_power(a, q, c, field="flux"):
    """Retrospective equal-rms rival with free phase and harmonic mix in each band."""
    from scipy.optimize import brentq

    # Fit the paired epochs independently, allowing each detector its own
    # wavelength trend and residual scatter. Hold those scales fixed in the null.
    refs = []
    for key in ("file", "file_red"):
        s = a[a.file.isin(q[key])].reset_index(drop=True)
        assert len(s) == len(q)
        g, b, *_ = stats_spx(s, field)
        g, b = g.sum(axis=0), b.sum(axis=0)
        ss, nd = 0., -4
        for _, r in s.groupby("block"):
            x = np.c_[np.ones(len(r)), r.wl - r.wl.mean()] / r.sigma.to_numpy()[:, None]
            z = (r[field] / r.sigma).to_numpy()
            ss += np.linalg.norm(z - x @ np.linalg.pinv(x) @ z)**2
            nd += len(r) - np.linalg.matrix_rank(x)
        var = max(1, (ss - b @ np.linalg.solve(g, b)) / nd)
        refs.append((g/var, b/var))
    (blue, b), (red, r) = refs
    # Intrinsic two-harmonic rms is ||coefficients||/sqrt(2). The
    # Lagrange multiplier adds opposite diagonal penalties to the bands.
    # Positive definite penalized matrices certify a global minimum.
    def solve(lam):
        return (np.linalg.solve(blue + lam*np.eye(4), b),
                np.linalg.solve(red - lam*np.eye(4), r))

    def mismatch(lam):
        u, v = solve(lam)
        return u @ u - v @ v

    bound = 1 - 1e-9
    lam = brentq(mismatch, -bound*np.linalg.eigvalsh(blue)[0],
                 bound*np.linalg.eigvalsh(red)[0], xtol=1e-16)
    x, y = solve(0)
    u, v = solve(lam)
    delta = (u-x)@blue@(u-x) + (v-y)@red@(v-y)
    assert np.isclose(u@u, v@v)
    return np.r_[delta, np.linalg.norm([x, y, u], axis=1)/np.linalg.norm(c)]


def summarize(a, coef):
    print(pd.crosstab(a.det, a.window))
    print(a.groupby("det")[["flux", "bright", "raw", "wide", "ctrl2", "ctrl3"]].median().round(2))
    for name, mask in [
        ("WIRC", a.det <= 3),
        ("D4", a.det == 4),
        ("W1", (a.det == 4) & (a.wl >= 3)),
        ("D5+6", a.det >= 5),
    ] + [(str(j), a.det == j) for j in [1, 2, 3, 5, 6]]:
        sub = a[mask]
        c = coef * (1.0 if sub.det.max() <= 3 else 0.34)
        arg = stats_spx(sub)
        f = score(arg, c)
        r = transfer(arg, coef)
        print(
            name,
            len(sub),
            "scale JK stat gain rot.p minLeave",
            np.round([r["alpha"], r["jack"], r["formal"], f["gain"], f["p"], min(f["delete"])], 4),
        )
        print(
            "wide raw leak ctrl2 ctrl3 inflated quadratic",
            np.round(
                [
                    transfer(stats_spx(sub, **x), coef)["alpha"]
                    for x in [{"y": k} for k in ["wide", "raw", "leak", "ctrl2", "ctrl3"]]
                    + [{"inflate": True}, {"order": 2}]
                ],
                3,
            ),
        )


if __name__ == "__main__":
    from calibrate import photometry
    from model import setup
    from obtain import TARGET, C
    from transfer import optical

    z = setup(photometry(*next(iter(TARGET.items()))))
    a = prepare(pd.read_csv(C / "spx/epoch.csv"))
    summarize(a, optical(z[~z.event])[0])
