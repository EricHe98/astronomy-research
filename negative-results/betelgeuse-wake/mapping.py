"""Retrospective spatial checks. Never use independent-pixel errors for the sky test."""

from itertools import product

import numpy as np
import pandas as pd
from astropy.time import Time

from spatial import FE, VISITS, compute, contrasts, data, setup

SEPT = ["odxg07", "ofgk02"]


def gradient(a, r):
    cols = [
        "iron",
        "peakFe",
        "rawFe",
        "k",
        "kint",
        "h",
        "hint",
        "carbon",
        "unsub",
        "dv",
        "uv",
    ]
    t = a.assign(uv=np.log(a.uv.where(a.uv > 0)))
    w = t[t.mas.abs() == r].copy()
    w["clean"] = w.comment.isin(["", "OK"])
    v = w.groupby("visit").agg(
        {
            "mjd": "mean",
            "pa": "mean",
            "phase": "mean",
            "season": "first",
            "clean": "all",
            "mas": "size",
        }
    )
    g = v.join(contrasts(t, r, cols))
    g = g[g.mas == 2].copy()
    g["date"] = Time(g.mjd.values, format="mjd").iso.astype("U10")
    g["nw"] = np.sign(np.cos(np.radians(g.pa + 135)))
    return g.sort_values("mjd")


def prediction(g):
    # Compare two out-of-season forecasts at fixed slit radius. Keep instrument
    # coordinates so that a fixed slit bias is the intercept, and sky projection
    # of a fixed 2D gradient enters as sine and cosine of orientation.
    cut = g.clean & g[["iron", "k", "uv", "dv"]].notna().all(axis=1)
    t = g[cut].copy()
    yr = t.season.to_numpy()
    pa = np.radians(t.pa)
    groups = np.unique(yr)
    x = np.c_[np.ones(len(t)), np.sin(pa), np.cos(pa), t.uv, t.dv]
    z = np.c_[x, t.iron]
    y = t.k.values

    def operator(b):
        mat = np.zeros((len(t), len(t)))
        for j in groups:
            i = yr == j
            mat[np.ix_(i, ~i)] = b[i] @ np.linalg.pinv(b[~i])
        return mat

    baseline, augmented = operator(x), operator(z)
    t["pred0"] = baseline @ y
    t["pred1"] = augmented @ y
    # Equal weight per July-June season. Jointly flip the residuals from the
    # reduced model around its fitted values, re-evaluate BOTH blocked fits.
    avg = np.stack([(yr == j) / (yr == j).sum() for j in groups])

    def mse(mat, y):
        return (avg @ ((y - mat @ y) ** 2)).mean(axis=0)

    mu = x @ np.linalg.lstsq(x, y, rcond=None)[0]
    signs = np.array(list(product([-1, 1], repeat=len(groups)))).T
    ystar = mu[:, None] + (y - mu)[:, None] * signs[np.searchsorted(groups, yr)]
    delta = mse(baseline, ystar) - mse(augmented, ystar)
    err = np.sqrt([mse(baseline, y), mse(augmented, y)])
    slope = lambda ok: np.linalg.lstsq(z[ok], y[ok], rcond=None)[0][-1]
    b = slope(slice(None))
    j = np.array([slope(yr != i) for i in groups])
    return (
        t,
        err,
        b,
        np.std(j) * np.sqrt(len(j) - 1),
        np.sum(delta >= delta[-1] - 1e-10),
        len(delta),
    )


def difference(a, sp, fe):
    # Perturb individual detector fluxes for the conditional noise diagnostic.
    rng = np.random.default_rng(1116)
    out = []
    for i, u in a[a.visit.isin(VISITS) & (a.mas.abs() <= 75)].iterrows():
        params = []
        for block, mg in [(fe[i, FE], False), (sp[i, :1], True)]:
            n = 1024
            arr = np.broadcast_to(block, (n, *block.shape)).copy()
            arr[:, :, 1] += rng.normal(size=arr[:, :, 1].shape) * arr[:, :, 2]
            if not mg:
                from ratio import INNER, OUTER

                sims = compute(arr, u.dv, lower=INNER[FE], upper=OUTER[FE])[0].mean(
                    axis=1
                )
            else:
                sims = compute(arr, u.dv, lower=np.array([45]), upper=np.array([155]))[
                    1
                ][:, 0]
            params.append(np.std(sims))
        out.append([u.visit, u.mas, *params])
    err = pd.DataFrame(out, columns=["visit", "mas", "iron", "k"]).set_index(
        ["visit", "mas"]
    )
    return err


def shifted(a, n, field, r=50):
    g = a[(a.visit == n) & (a.mas.abs() <= 75)].sort_values("mas")
    center = np.average(g.mas, weights=g.uv)
    shift = np.r_[center, np.arange(-25, 26)]
    diff = np.interp(shift + r, g.mas, g[field]) - np.interp(shift - r, g.mas, g[field])
    return np.r_[center, diff[0], diff.min(), diff.max()]


def translation(a, sp, fe):
    # Independent adverse wavelength offsets on each side. Span more than
    # the differential corrections from cross-correlating other lines.
    out = []
    for visit in SEPT:
        g = a[(a.visit == visit) & (a.mas.abs() == 50)].sort_values("mas")
        v = (g.dv.values[None, :] + np.arange(-5.0, 5.01, 0.25)[:, None]).ravel()[
            :, None, None
        ]
        ids = np.tile(g.index, len(v) // 2)
        y = compute(fe[ids], v)[0][:, FE].mean(axis=1)
        k = compute(sp[ids, :1], v, lower=np.array([45]), upper=np.array([155]))[1][
            :, 0
        ]
        for line in (y, k):
            se, nw = line.reshape(-1, 2).T
            out.append([nw.min() - se.max(), nw.max() - se.min()])
    return np.array(out)


def joint(a, sp, fe):
    """Envelope for simultaneous registration errors, not an error distribution."""
    result = []
    for visit in SEPT:
        g = a[(a.visit == visit) & (a.mas.abs().between(25, 75))].sort_values("mas")
        assert g.mas.tolist() == [-75, -50, -25, 25, 50, 75]
        # A common centring shift selects rows 100 mas apart. Under linear
        # interpolation of log ratios, the extrema are at the knots.
        dv = np.arange(-5.0, 5.01, 0.25)
        v = (g.dv.values[None, :] + dv[:, None]).reshape(-1, 1, 1)
        ids = np.tile(g.index, len(dv))
        iron = compute(fe[ids], v)[0][:, FE].mean(axis=1)
        mg = compute(sp[ids, :1], v, lower=np.array([45]), upper=np.array([155]))[1][
            :, 0
        ]
        for field in (iron, mg):
            lo, hi = np.split(field.reshape(len(dv), 6), 2, axis=1)
            # Both sides can have their own wavelength error. Axis 2 is
            # the slit-centre displacement (-25, 0, +25 mas respectively).
            result.append(hi[:, None, :] - lo[None, :, :])
    pairs = np.array(result)
    wide = np.array([[p.min(), p.max()] for p in pairs])
    # Deliberately smaller shifts of the order seen in the scans. Interpolate
    # between sampled log ratios. No attempt to assign a pointing probability.
    small = pairs[:, abs(dv) <= 2][:, :, abs(dv) <= 2]
    mid = small[..., 1:2]
    step = 0.6 * mid + 0.4 * small[..., [0, 2]]
    tight = np.array(
        [
            [min(m.min(), p.min()), max(m.max(), p.max())]
            for m, p in zip(mid, step, strict=True)
        ]
    )
    # Repeat identical registration errors on both dates. The sign of
    # each gradient and the change between dates are separate questions.
    tied = np.min(pairs[:2] - pairs[2:], axis=(1, 2, 3))
    return wide, tight, tied


def nuisance(a, sp, trials=2048):
    """Null of identical Mg k shapes across each strip. Pair-specific throughput,
    shifts, line spread, sampling and pipeline noise. Not an atmospheric null."""
    from scipy.ndimage import gaussian_filter1d

    rng = np.random.default_rng(425)

    def ratio(f, x):
        def peak(side):
            return np.max(np.where((x * side >= 45) & (x * side <= 155), f, 0), axis=1)

        return np.log(peak(-1) / peak(1))

    signs = []
    for visit in SEPT:
        j = a.index[(a.visit == visit) & (a.mas == 0)][0]
        v0, y0, _, m = sp[j, 0]
        use = np.isfinite(y0) & (m == 0)
        u = v0[use] - a.dv[j]
        y0 = y0[use]
        assert max(np.diff(u[(u >= -175) & (u <= 175)])) < 6
        mock = []
        for r in [-50, 50]:
            i = a.index[(a.visit == visit) & (a.mas == r)][0]
            v, _y, e, m = sp[i, 0]
            ok = (abs(v - a.dv[i]) < 160) & (m == 0)
            x = v[ok] - a.dv[i]
            templates = np.stack(
                [gaussian_filter1d(y0, z) if z else y0 for z in (0.0, 0.5, 1.0, 1.5)]
            )
            dx = rng.uniform(-10, 10, trials)
            alt = np.stack(
                [
                    np.interp(x - w, u, t)
                    for w, t in zip(
                        dx, templates[rng.integers(4, size=trials)], strict=True
                    )
                ]
            )
            noisy = alt * (a.kflux[i] / a.kflux[j]) + rng.normal(size=alt.shape) * e[ok]
            mock.append(ratio(noisy, x))
        signs.append(mock[1] - mock[0])
    delta = signs[0] - signs[1]
    return np.percentile(delta, [0.5, 50, 99.5]), np.max(abs(delta))


def no_blends(a, sp):
    # Avoid the strong 2794.8 and 2795.0 A Mn and Fe absorptions on the k blue flank.
    out = []
    for n in SEPT:
        pos = a.index[(a.visit == n) & (a.mas.abs() == 50)]
        x, y, e, m = sp[pos, 0].transpose(1, 0, 2)
        x = x - a.dv.values[pos, None]

        def avg(sign, x=x, y=y, e=e, m=m):
            return np.nanmean(
                np.where(
                    (sign * x >= 95) & (sign * x < 140) & (m == 0) & (e > 0), y, np.nan
                ),
                axis=1,
            )

        assert np.array_equal(a.mas[pos], [-50, 50])
        out.append(np.diff(np.log(avg(-1) / avg(1)))[0])
    return np.array(out)


def ledger(a):
    v = a.groupby("visit")
    t = v.agg({"mjd": "min", "pa": "mean", "id": "size"}).rename(
        columns={"id": "positions"}
    )
    t["first_date"] = Time(t.mjd.values, format="mjd").iso.astype("U10")
    t["phase_start"] = v.phase.first()
    t = t.join(a[a.mas == 0].set_index("visit")[["iron", "k"]].add_prefix("centre_"))
    for rad in (25, 50, 75):
        g = gradient(a, rad)
        t = t.join(
            g[
                [
                    "clean",
                    "iron",
                    "peakFe",
                    "rawFe",
                    "k",
                    "kint",
                    "h",
                    "carbon",
                    "unsub",
                    "uv",
                    "dv",
                ]
            ].add_suffix("_" + str(rad))
        )
    return t.sort_values("mjd").reset_index()


def comparable(g, axial=False):
    """Retain signed rolls by default. Reverse both endpoints for opposite rolls."""
    from itertools import combinations

    t = g[g.clean]
    rows = []
    for (n, x), (m, y) in combinations(t.iterrows(), 2):
        delta = x.pa - y.pa
        sign = 1
        if axial:
            delta = (delta + 180) % 360 - 180
            if abs(delta) > 90:
                sign = -1
                delta = 180 - abs(delta)
        if abs(delta) < 5 and x.season != y.season:
            rows.append(
                [
                    n,
                    m,
                    x.iron - sign * y.iron,
                    x.k - sign * y.k,
                    x.uv - sign * y.uv,
                    y.mjd - x.mjd,
                ]
            )
    p = pd.DataFrame(rows, columns=["A", "B", "Fe", "k", "uv", "days"]).set_index(
        ["A", "B"]
    )
    b = p.loc[tuple(SEPT)].abs()
    print(
        "Slit axes" if axial else "Directed rolls",
        "within five degrees across seasons",
        len(p),
        "at least as large",
        p.abs().ge(b).sum().to_dict(),
    )
    print(
        "Closest in time to one period",
        p.loc[(p.days - 2109).abs().nsmallest(2).index].round(4),
    )
    return len(p), int((p.Fe.abs() >= b.Fe).sum()), int((p.k.abs() >= b.k).sum())


def evaluate(a, sp, fe):
    print("common profile", nuisance(a, sp), "outer wings", no_blends(a, sp))
    for r in (25, 50):
        g = gradient(a, r)
        t, err, b, se, k, n = prediction(g)
        print(
            r,
            "mas",
            len(t),
            "of",
            len(g),
            "seasons",
            t.season.nunique(),
            "rms",
            err,
            "slope",
            b,
            se,
            "null",
            k,
            n,
        )
        other = t[~t.date.str[:4].isin(["2019", "2025"])]
        for c in ["k", "kint", "h", "carbon"]:
            u = g.assign(k=g[c])
            print(
                "robustness",
                r,
                c,
                prediction(u)[1:],
                prediction(u[~u.date.str[:4].isin(["2019", "2025"])])[1:],
            )
        print(
            "other years",
            len(other),
            other.iron.corr(other.k),
            "same signs",
            np.sum(other.iron * other.k > 0),
        )
        print(t.loc[t.index.isin(VISITS), ["iron", "k", "pred0", "pred1"]].round(3))
    e = difference(a, sp, fe)
    for r in (25, 50):
        z = np.hypot(e.xs(r, level=1), e.xs(-r, level=1))
        print("formal", r, z.round(4))
    print("translation", translation(a, sp, fe))
    for n in VISITS:
        print(n, *[shifted(a, n, f).round(4) for f in ["iron", "k"]])


if __name__ == "__main__":
    evaluate(*setup(*data()))
