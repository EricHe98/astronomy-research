"""Injected disk eclipses on the real cadences and correlated residuals of EX Dra."""

import numpy as np
from scipy.ndimage import median_filter
from measure import (
    period,
    zero,
    reduce,
    locate,
    eventstat,
    controls,
    medbin,
    compare,
    blind,
)


def disks(q=0.72, inc=85):
    # Project a circular flat disk onto the sky. Opaque spherical donor, Eggleton radius.
    r2 = 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
    ci = np.cos(np.deg2rad(inc))
    r = np.linspace(0.005, 0.42, 110)[:, None]
    a = np.linspace(0, 2 * np.pi, 240, endpoint=False)
    x, y = r * np.sin(a), r * np.cos(a) * ci
    g = np.linspace(0, 0.16, 641)
    occ = np.array(
        [
            ((x - np.sin(u)) ** 2 + (y - np.cos(u) * ci) ** 2 < r2**2).mean(1)
            for u in 2 * np.pi * g
        ]
    )

    # Surface brightness proportional to exp(-r/scale), with area weights r dr.
    def curve(scale):
        w = r[:, 0] * np.exp(-r[:, 0] / scale)
        return occ @ w / w.sum()

    return g, curve(0.06), curve(0.32)


def noise(t, y, p, z):
    # Suppress the eclipse itself, keep out-of-eclipse flicker and coherent noise.
    ph = ((t - z) / p + 0.5) % 1 - 0.5
    use = abs(ph) > 0.13
    yy = y[use]
    idx = ((ph[use] + 0.5) * 100).astype(int)
    b = median_filter(yy, 73, mode="nearest")
    res = (yy - b) / b
    return res - medbin(idx, res, 100)[idx]


def trials(get, n=64):
    rng = np.random.default_rng(204981)
    g, inner, outer = disks()
    rows = []
    for s in [14, 15]:
        t, y = get(s)
        p = period(s)
        eta = noise(t, y, p, zero(t, y, p))
        nblock = 128
        for j in range(n):
            t0 = t[0] + rng.random() * p
            phi = ((t - t0) / p + 0.5) % 1 - 0.5
            times = t - rng.uniform(t[0] + 5, t[-1] - 7)
            width = np.where(times < 0, rng.uniform(1, 2.1), rng.uniform(1.9, 3.2))
            flare = np.exp(-0.5 * (times / width) ** 2)
            # Random contiguous blocks preserve within-orbit residual correlations.
            idx = rng.integers(0, len(eta) - nblock, size=len(y) // nblock + 1)
            res = eta[(idx[:, None] + np.arange(nblock)).flatten()[: len(y)]]
            i1, i2 = [
                sum(
                    np.interp(np.abs(phi + dt / p / 86400), g, c) for dt in [-40, 0, 40]
                )
                / 3
                for c in (inner, outer)
            ]
            for sign in [0, 1, -1]:
                frac = 0.5 + sign * 0.39 * np.tanh(times / 0.55)
                f = 260 + 640 * flare
                signal = f * (1 - 0.8 * ((1 - frac) * i1 + frac * i2) + res)
                x = reduce(t, signal, p, zero(t, signal, p))
                tops = locate(x)
                ev = (
                    min(tops, key=lambda e: abs(e[1] - t[times.searchsorted(0)]))
                    if tops
                    else None
                )
                h = (
                    eventstat(x, ev)[1]
                    if ev and abs(ev[1] - t[times.searchsorted(0)]) < 2
                    else np.nan
                )
                rows.append([s, j, sign, h])
    trials = np.array(rows)
    for sign in [0, 1, -1]:
        h = trials[trials[:, 2] == sign, 3]
        print(
            "injection",
            sign,
            len(h),
            np.isfinite(h).sum(),
            np.round(np.nanpercentile(h, [5, 50, 95]), 4),
            "positive",
            sum(h > 0),
            "negative",
            sum(h < 0),
            "abs>=.03",
            sum(abs(h) >= 0.03),
        )
    return trials


def benchmark(get):
    results = []
    for s in [14, 15, 3, 6]:
        t, y = get(s)
        p = period(s)
        found = blind(t, y)
        assert abs(found / p - 1) < 0.002
        t0 = zero(t, y, p)
        x = reduce(t, y, p, t0)
        for ev in locate(x):
            vals = eventstat(x, ev)
            c = controls(t, y, p, t0, ev)
            print(
                s,
                round(found, 9),
                round(ev[1], 4),
                np.round(vals, 4),
                "off",
                np.round(c, 3),
                "raw",
                np.round(compare(x, ev)[:, 0], 3),
            )
            results.append(vals[1])
    a, b, c, d, e = results
    assert a > 0 and np.isnan(b) and e < 0
    return trials(get)


def ztrial(get, n=64):
    """Post hoc. Fixed spatial profile or a decline-only eclipsed compact source."""
    from profile_check import aligned, diagnostics

    rng = np.random.default_rng(965233)
    g, inner, outer = disks(0.189, 80.44)
    result = []
    for s in [6, 30, 33, 39, 63]:
        t, y = get(s)
        p = period(s)
        z = zero(t, y, p)
        x = reduce(t, y, p, z)
        (event,) = locate(x)
        eta = noise(t, y, p, z)
        base = median_filter(x[:, 1], 3, mode="nearest")
        target = np.interp(t, x[:, 0], base)
        peak = x[np.argmax(base), 0]
        # Preserve the real asymmetric envelope and coverage. Try a nuisance
        # component on decline twice the typical 5% hot-spot light fraction.
        dt = np.median(np.diff(t))
        for j in range(n):
            angle = ((t - z) / p + rng.random()) % 1 - 0.5
            sampled = [abs(angle + u * dt / p) for u in np.linspace(-0.4, 0.4, 5)]
            disk = np.mean(
                [np.interp(a, g, 0.5 * (inner + outer)) for a in sampled], axis=0
            )
            point = np.mean([a < 0.027 for a in sampled], axis=0)
            # Displaced spot: the component vanishes later in the orbit.
            offset = np.mean(
                [
                    abs(angle + u * dt / p - 0.025) < 0.027
                    for u in np.linspace(-0.4, 0.4, 5)
                ],
                axis=0,
            )
            idx = rng.integers(0, len(eta) - 48, size=len(y) // 48 + 1)
            res = eta[(idx[:, None] + np.arange(48)).flatten()[: len(y)]]
            for spot in [0, 0.1, -0.1]:
                frac = abs(spot) * (t > peak)
                signal = target * (
                    1
                    - (0.85 - frac) * disk
                    - frac * (point if spot >= 0 else offset)
                    + res
                )
                q = reduce(t, signal, p, zero(t, signal, p))
                events = locate(q)
                if not events:
                    continue
                v = min(events, key=lambda e: abs(e[1] - event[1]))
                if abs(v[1] - event[1]) > 1:
                    continue
                h = eventstat(q, v)[1]
                if not np.isfinite(h):
                    continue
                w = diagnostics(q, v, p, aligned(t, signal, p, q))[0]
                if np.isfinite(w):
                    result.append([s, spot, h, w])
    result = np.array(result)
    for spot in [0, 0.1, -0.1]:
        a = result[result[:, 1] == spot]
        print(
            "Z synthetic",
            spot,
            len(a),
            "of",
            5 * n,
            "5/50/95 percentiles H & width s",
            np.percentile(a[:, 2:], [5, 50, 95], axis=0).round(4),
            "H <= -.07 and W >= 90",
            sum((a[:, 2] <= -0.07) & (a[:, 3] >= 90)),
        )
    return result
