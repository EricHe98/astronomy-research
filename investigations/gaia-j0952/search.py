"""Blind cycle-count search. See JOURNAL.md for search extent and limitations."""

import warnings
from itertools import combinations

import numpy as np
import pandas as pd
from astropy.constants import GM_sun, c

from archive import DAY, P


def phot(a):
    t, f, e, w = a
    ok = (w == 0) & (e > 0) & np.isfinite(t + f + e)
    scale = np.nanmedian(np.where(ok, f, np.nan), 0)
    x = np.where(ok, 1 - f / scale, np.nan)
    noise = 1.4826 * np.nanmedian(abs(np.diff(x, axis=1))) / np.sqrt(2)
    err = np.hypot(np.maximum(e / scale, noise), 0.021)
    err = np.maximum(err, 0.8 * np.nanmedian(np.where(ok, err, np.nan), axis=1)[:, None])
    # Retain AF1 with reduced weight. Bound the influence of a lone cosmic ray.
    err[:, 0] *= 1.6
    y = np.clip(x, -0.4, 1.1)
    return t * DAY, y, np.where(ok, err, np.inf)


def stamps(a, ids):
    t, y, e = phot(a)
    # Fit a symmetric pulse independently in each segment. Extrapolation
    # outside the segment is allowed with an uncertainty penalty.
    rows = []
    for j in ids:
        use = np.isfinite(t[j] + y[j] + e[j])
        if use.sum() < 4:
            continue
        x = t[j, use]
        z = y[j, use]
        w = e[j, use] ** -2
        centers = np.arange(-54, 55, 0.5) + np.median(x)
        width = np.array([4.0, 6.0, 8.0, 10.0, 13.0, 17.0, 22.0, 28.0, 36.0, 45.0])
        u = (x[None, None, :] - centers[:, None, None]) / width[None, :, None]
        b = np.exp(-0.5 * u * u)
        xy = b @ (w * z)
        xx = b**2 @ w
        amp = (xy / (xx + 0.25)).clip(0.0, 1.02)
        score = amp * (2 * xy - amp * xx)
        score -= (width[None, :] / 22) ** 2 + (
            (np.maximum(x.min() - centers, centers - x.max()).clip(0) / 16) ** 2
        )[:, None]
        ix, k = np.unravel_index(np.argmax(score), score.shape)
        loss = 0.5 * (score.max() - score.max(axis=1))
        p = np.exp(-loss)
        err = np.sqrt(p @ ((centers - centers[ix]) ** 2) / p.sum())
        before = centers[ix] - min(x)
        after = max(x) - centers[ix]
        rows.append(
            dict(
                visit=j,
                t=centers[ix],
                strength=np.sqrt(max(0, score.max())),
                depth=amp[ix, k],
                sigma=width[k],
                error=max(1.0, err),
                brack=min(before, after),
                x0=min(x),
                x1=max(x),
            )
        )
    return pd.DataFrame(rows).sort_values("t").reset_index(drop=True)


def triangles(x):
    # Choose three widely separated, sharply timed events. Repeat with
    # disjoint anchors when possible so that one outlier is not mandatory.
    t = x.t.to_numpy()
    w = x.error.to_numpy()
    valid = np.flatnonzero(x.strength.ge(3.25))
    ranked = []
    for l, m, r in combinations(valid, 3):
        if min(t[m] - t[l], t[r] - t[m]) < DAY:
            continue
        v = (t[m] - t[l]) * (t[r] - t[l]) * (t[r] - t[m]) / (w[l] * w[m] * w[r])
        ranked.append((v, (l, m, r)))
    chosen = []
    for _, idx in sorted(ranked, reverse=True):
        if all(not set(idx) & set(old) for old in chosen):
            chosen.append(idx)
            if len(chosen) == 2:
                break
    return chosen


def phase(u, q, n):
    return u * n + u * (u - 1) * q * (1.0 + (u - 0.5) * (22.0 / 9.0) * q / n)


def anchors(x, idx, minimum=210.0, keep=2800):
    t = x.t.to_numpy()
    e = x.error.to_numpy().clip(1.0, 14.0)
    l, m, r = idx
    b = t[r] - t[l]
    u = (t - t[l]) / b
    h = u[m]
    g = h * (h - 1)
    assert 0 < h < 1
    mid = (t[l] + t[r]) / 2
    # Use timing uncertainty in the interpolating polynomial. The actual
    # flux comparison below includes the cost of predicting unseen losses.
    interp = (
        e**2
        + (e[l] * (1 - u) * (1 - u / h)) ** 2
        + (e[m] * u * (u - 1) / g) ** 2
        + (e[r] * u * (u - h) / (1 - h)) ** 2
        + 1.0
    )
    strength = np.clip(x.strength.to_numpy() / 5, 0.5, 1.0)

    def score(n, q, ix, scale):
        p = b / n
        val = np.zeros(len(n))
        for j in ix:
            y = phase(u[j], q, n)
            a = (y - np.rint(y)) * p
            val += strength[j] / (1.0 + a * a / scale[j])
        return val

    sel = [j for j in range(len(x)) if j not in idx]
    # Keep a quota in each band so that the shortest spacings cannot
    # monopolize the list merely by giving more conjunctions.
    ranges = [(minimum, 300.0), (300.0, 500.0), (500.0, 900.0), (900.0, 1800.0), (1800.0, 3600.0)]
    parts = []
    for varying in (False, True):
        for lo, hi in ranges if varying else [(120.0, 210.0)] + ranges + [(3600.0, 10800.0)]:
            if hi <= lo:
                continue
            result = np.empty((0, 3))
            end = int(b / lo) + 1
            for start in range(int(b / hi) + 1, end, 40000):
                n = np.arange(start, min(end, start + 40000), dtype=float)
                if varying:
                    p = b / n
                    decay = (
                        96
                        / 5
                        * (2 * np.pi) ** (8 / 3)
                        * (GM_sun.value * 1.25 / c.value**3 / p) ** (5 / 3)
                    )
                    top = 0.5 * decay * n * n
                    # A small expanding branch and a tolerance for uncertain
                    # anchors. Only GR-like shortening uses the cubic term.
                    pad = (
                        np.maximum(
                            5.0, 2.5 * np.sqrt(e[m] ** 2 + ((1 - h) * e[l]) ** 2 + (h * e[r]) ** 2)
                        )
                        / p
                    )
                    startm = np.ceil(phase(h, top, n) - pad)
                    count = (
                        (np.floor(h * n + pad + np.minimum(0.10, -0.05 * g * top)) - startm + 1)
                        .astype(int)
                        .clip(0)
                    )
                    if not count.sum():
                        continue
                    offset = np.repeat(startm - np.cumsum(count) + count, count)
                    n = np.repeat(n, count)
                    q = (offset + np.arange(len(n)) - h * n) / g
                    q /= 1.0 + (h - 0.5) * (22.0 / 9.0) * q / n
                else:
                    q = np.zeros_like(n)
                s = score(n, q, sel if varying else sel + [m], 2.25 * interp)
                if len(s) > keep:
                    best = np.argpartition(-s, keep)[:keep]
                    s, n, q = s[best], n[best], q[best]
                result = np.vstack([result, np.column_stack([s, n, q])])
                if len(result) > keep:
                    result = result[np.argpartition(-result[:, 0], keep)[:keep]]
            s, n, q = result.T
            # Coefficients in cycles about the midpoint of the anchor span.
            parts.append(
                pd.DataFrame(
                    dict(
                        mid=mid,
                        b=b,
                        offset=n * 0.5 - q * 0.25,
                        n=n - (22.0 / 9.0) * q * q / n * 0.25,
                        q=q,
                        jerk=(22.0 / 9.0) * q * q / n,
                        initial=s,
                        variable=varying,
                        band=lo,
                    )
                )
            )
    return pd.concat(parts, ignore_index=True)


def coherent(x, r):
    t = x.t.to_numpy()
    err = x.error.to_numpy().clip(1.0, 16.0)
    u = (t[None, :] - r.mid.to_numpy()[:, None]) / r.b.to_numpy()[:, None]
    b = r.b.to_numpy()
    v = r.variable.to_numpy()
    par = r[["offset", "n", "q"]].to_numpy(copy=True)
    jerk = r.jerk.to_numpy()
    before = par.copy()
    cap = 2.25 * err
    w = np.minimum(1.0, x.strength.to_numpy() / 5.0)
    design = np.stack([np.ones_like(u), u, (u * u) * v[:, None]], 2)

    def residual():
        p = (b / par[:, 1])[:, None]
        ph = par[:, 0, None] + u * (par[:, 1, None] + u * (par[:, 2, None] + u * jerk[:, None]))
        return ph - np.rint(ph), p

    for k in range(4):
        delta, p = residual()
        weight = w / (err**2 + 1.0) / (1.0 + (delta * p / cap) ** 2) ** 2
        a = design.transpose(0, 2, 1) * weight[:, None, :]
        m = a @ design
        m[:, 2, 2] += ~v
        m += np.eye(3) * 1.0e-11
        d = np.linalg.solve(m, a @ delta[:, :, None])
        par -= d[:, :, 0]
    delta, p = residual()
    y = delta * p
    bound = np.maximum(4.5, 2.75 * err)
    inlier = abs(y) < bound
    # Three terms guard against very short period aliases. Penalize the
    # expected overlap of a random eclipse and reward narrow coincidences.
    odds = np.log1p(0.7 * p / (np.sqrt(2 * np.pi) * err) * np.exp(-0.5 * (y / err) ** 2))
    quality = odds @ w
    r = r.copy()
    r[["offset", "n", "q"]] = par
    r["matches"] = inlier.sum(1)
    r["timing"] = quality
    r["period"] = p.ravel()
    r["pdot"] = -2.0 * par[:, 2] / par[:, 1] ** 2
    r["tweak"] = np.max(abs(par - before), 1)
    return r


def narrow(a, x, quota):
    parts = []
    for i, idx in enumerate(triangles(x)):
        z = coherent(x, anchors(x, idx))
        z["triangle"] = i
        z = z.sort_values("timing", ascending=False)
        # Distinct spacings among competing clocks in each regime.
        z["cycles"] = z.n.round().astype(int)
        z["drag"] = (10 * z.q).round().astype(int)
        z = z.drop_duplicates(["variable", "cycles", "drag"])
        parts.append(z.groupby(["band", "variable"], sort=False).head(quota))
    if not parts:
        return pd.DataFrame()
    return pd.concat(parts, ignore_index=True)


def residuals(r, t):
    u = (t[None, :] - r.mid.to_numpy()[:, None]) / r.b.to_numpy()[:, None]
    p = r.period.to_numpy()[:, None]
    ph = r.offset.to_numpy()[:, None] + u * (
        r.n.to_numpy()[:, None] + u * (r.q.to_numpy()[:, None] + u * r.jerk.to_numpy()[:, None])
    )
    k = np.rint(ph)
    return (ph - k) * p, np.remainder(k, 2.0) > 0


def flux(a, r):
    t, y, e = phot(a)
    ok = np.isfinite(t + y + e)
    t = t[ok]
    y = y[ok]
    w = e[ok] ** -2
    # Circular matched filter. Allow alternate depths, including zero.
    # Light-curve fit includes every retained data point, with no clipping
    # based on the model. No truth values or known periods enter.
    y0 = w @ y / w.sum()
    z = (y - y0) * w
    scores = []
    for i in range(0, len(r), 250):
        sub = r.iloc[i : i + 250]
        d, odd = residuals(sub, t)
        d2 = d * d
        block = []
        for sigma in (4.0, 5.5, 7.5, 10.0, 13.0, 17.0, 22.0, 28.0, 36.0, 46.0, 60.0):
            # Above 12% sigma/period a Gaussian is a poor model for a
            # detached eclipse, and wraps noticeably into the next event.
            b = np.exp(d2 * (-0.5 / sigma**2))
            b1 = np.where(odd, b, 0.0)
            b0 = b - b1
            v0 = b0 @ w
            v1 = b1 @ w
            xx0 = (b0 * b0) @ w - v0 * v0 / w.sum()
            xx1 = (b1 * b1) @ w - v1 * v1 / w.sum()
            x01 = -v0 * v1 / w.sum()
            xy0 = b0 @ z
            xy1 = b1 @ z
            det = np.maximum(xx0 * xx1 - x01 * x01, 1.0e-8)
            c0 = ((xy0 * xx1 - xy1 * x01) / det).clip(0.0, 1.05)
            c1 = ((xy1 * xx0 - xy0 * x01) / det).clip(0.0, 1.05)
            for _ in range(2):
                c0 = ((xy0 - x01 * c1) / np.maximum(xx0, 1.0e-7)).clip(0.0, 1.05)
                c1 = ((xy1 - x01 * c0) / np.maximum(xx1, 1.0e-7)).clip(0.0, 1.05)
            chi = c0 * (2 * xy0 - c0 * xx0) + c1 * (2 * xy1 - c1 * xx1) - 2 * x01 * c0 * c1
            chi = np.where(sub.period.to_numpy() >= sigma / 0.12, chi, -np.inf)
            block.append(
                np.column_stack(
                    [chi, c0, c1, y0 - (v0 * c0 + v1 * c1) / w.sum(), np.full(len(sub), sigma)]
                )
            )
        z1 = np.stack(block, 1)
        scores.append(z1[np.arange(len(sub)), np.argmax(z1[:, :, 0], 1)])
    out = r.copy()
    out[["gain", "even", "odd", "zero", "sigma"]] = np.vstack(scores)
    return out.sort_values("gain", ascending=False).reset_index(drop=True)


def distinct(r):
    t0 = -1200.0 * DAY
    u = (t0 - r.mid) / r.b
    f = (r.n + 2 * r.q * u + 3 * r.jerk * u * u) / r.b
    # Collapse numerical duplicates, not separate accumulated cycle counts.
    a = r.assign(frequency=f, cell=(f * 1.0e10).round(), slope=(r.pdot * 1.0e13).round())
    return a.drop_duplicates(["cell", "slope"]).reset_index(drop=True)


def fit(a, ids, quota=100, show=False):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        x = stamps(a, ids)
        if show:
            print(
                x.drop(columns=["x0", "x1"]).round(3).to_string(index=False),
                triangles(x),
                flush=True,
            )
        r = narrow(a, x, quota)
        if r.empty:
            return r
        r = distinct(flux(a, r))
        if show:
            print(
                r[
                    [
                        "period",
                        "pdot",
                        "matches",
                        "timing",
                        "gain",
                        "sigma",
                        "even",
                        "odd",
                        "zero",
                        "variable",
                        "triangle",
                    ]
                ]
                .head(10)
                .to_string(index=False),
                flush=True,
            )
        return r


def resolve(sid=None):
    from screen import events

    a, ids = events(sid) if sid is not None else events()
    assert len(ids) >= 8
    result = fit(a, ids)
    print(
        len(ids),
        "eligible",
        result.head(3)[["period", "pdot", "matches", "gain"]].to_string(index=False),
    )
    if sid is None:
        # Keep the rounding of the original search seed. The precision
        # used for prediction is from the subsequent full flux fit.
        result.head(500).to_csv(P / "cycles.csv", index=False, float_format="%.9g")
    return result


if __name__ == "__main__":
    resolve()
