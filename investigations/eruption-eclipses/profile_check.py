"""Profile diagnostics at the same crossings. Positions are relative to one sector clock."""

import numpy as np
from measure import compare, crossings, summary, GRID

PH = np.linspace(-0.12, 0.12, 49)


def aligned(t, y, p, x, span=0.36):
    # Sample the actual light by linear interpolation, without spanning a missed orbit.
    m, f, d, u, v, s = x.T
    times = m[:, None] + p * PH
    i = np.clip(np.searchsorted(t, times), 1, len(t) - 1)
    vals = np.interp(times, t, y)
    step = np.median(np.diff(t))
    bad = (t[i] - t[i - 1] > 2.1 * step) | (times < t[0]) | (times > t[-1])
    vals[bad] = np.nan
    profile = f[:, None] - vals
    profile += s[:, None] * PH / span
    width = np.trapezoid(profile, PH, axis=1) / d
    mean = np.trapezoid(profile * PH, PH, axis=1) / (width * d)
    return profile, width, mean


def gridcheck(x, ev):
    # Use the ensemble of local observations, not just one crossing.
    l, t, r, f, a = ev
    z = (x[:, 1] - f) / a

    def interp(idx):
        out = []
        for v in GRID:
            u = np.flatnonzero(idx & (abs(z - v) < 0.22))
            if len(u) < 2 or np.min(z[u]) > v or np.max(z[u]) < v:
                out.append(np.nan)
            else:
                out.append(np.polyfit(z[u] - v, x[u, 2] / a, 1)[1])
        return np.array(out)

    h = interp((x[:, 0] >= l) & (x[:, 0] <= t)) - interp(
        (x[:, 0] >= t) & (x[:, 0] <= r)
    )
    return np.nanmedian(h) if np.isfinite(h).sum() >= 3 else np.nan


def branch_profiles(x, event, profile):
    up, down = crossings(np.column_stack([x[:, :3], profile]), event)
    ok = np.isfinite(up + down).all(axis=1)
    return up[ok], down[ok]


def diagnostics(x, ev, p, prof):
    # W is intensity-weighted duration, not a contact time or independent of D.
    profile, width, mean = prof
    scale = ev[-1] * p * 86400
    area = np.trapezoid(profile, PH, axis=1) * p * 86400
    a, b = crossings(np.column_stack([x[:, :3], width * scale, mean * scale, area]), ev)
    v = summary(a - b)
    # Amplitude-only hypothesis: rescale the decline profile to the rising D.
    # Pure redistribution reference: keep integral unchanged.
    if np.isfinite(v[0]):
        predicted = summary((b[:, 3] * (a[:, 0] / b[:, 0] - 1))[:, None])[0]
        return np.r_[v[1:], predicted]
    return np.full(4, np.nan)


def competing(up, down):
    # Profile tilt/registration or visibility alone can translate or rescale,
    # whereas spreading can produce an excess in both wings. Descriptive RMS,
    # no significance from the interpolated plotting grid.
    from scipy.ndimage import gaussian_filter1d
    from scipy.optimize import least_squares

    assert len(up) >= 3
    a = np.mean(up[:, 1:], axis=0)
    b = np.mean(down[:, 1:], axis=0)

    def shifted(x):
        scale, lag = x[:2]
        y = gaussian_filter1d(b, x[2] / 0.005, mode="constant") if len(x) > 2 else b
        return scale * np.interp(PH - lag, PH, y, left=y[0], right=y[-1])

    curves = []
    for n in (1, 2, 3):

        def fit(v):
            return shifted([v[0], 0] if n == 1 else v)

        best = least_squares(
            lambda v: fit(v) - a,
            [1.0, 0, 0.025][:n],
            bounds=([0.0, -0.04, 0.0005][:n], [2.0, 0.04, 0.08][:n]),
        )
        assert best.success and np.all(np.isfinite(best.x))
        curves.append(fit(best.x))
    return (
        np.array([a, b, *curves]),
        np.sqrt(np.mean((np.array(curves) - a) ** 2, axis=1)),
        best.x,
    )


def stress(t, y, s):
    from measure import reduce, period, zero, locate
    from census import map_event

    p = period(s)
    t0 = zero(t, y, p)
    x = reduce(t, y, p, t0)
    (ev,) = locate(x)
    w = []
    for kw in [
        dict(inner=0.12, outer=0.16),
        dict(inner=0.21, outer=0.29),
        dict(core=0.012),
        dict(core=0.03),
        dict(center=0.01),
        dict(center=-0.01),
    ]:
        u = reduce(t, y, p, t0, **kw)
        v = ev if "center" in kw else map_event(u, ev, x)
        w.append(
            diagnostics(
                u,
                v,
                p,
                aligned(t, y, p, u, kw.get("inner", 0.14) + kw.get("outer", 0.22)),
            )[0]
        )
    return w


def wings(up, down, p):
    # Integral differences away from the core. No division by measured depth.
    def integral(mask):
        return np.trapezoid((up - down)[:, 1:][:, mask], PH[mask], axis=1) * p * 86400

    mask = (np.abs(PH) > 0.0549) & (np.abs(PH) < 0.1001)
    left = integral(mask & (PH < 0))
    right = integral(mask & (PH > 0))
    return np.r_[left.mean(), right.mean(), (left + right).min()]


def inspect(t, y, s):
    from measure import reduce, period, zero, locate
    from scipy.ndimage import gaussian_filter1d

    p = period(s)
    x = reduce(t, y, p, zero(t, y, p))
    (ev,) = locate(x)
    prof = aligned(t, y, p, x)
    a, b = branch_profiles(x, ev, prof[0])
    c, err, pars = competing(a, b)
    fixed = gaussian_filter1d(c[1], 0.025 / (PH[1] - PH[0]), mode="constant")
    ratio = np.trapezoid(c[0]) / np.trapezoid(c[1])
    rms = np.sqrt(np.mean((c[0] - fixed) ** 2))
    v = compare(np.column_stack([x[:, :3], prof[1] * p * 86400 * ev[-1]]), ev)[:, 1]
    return c, fixed, np.r_[ratio, err, rms, pars, wings(a, b, p)], v


def area_check(t, y, s):
    """How much does near-equal integrated light depend on baselines and limits?"""
    from measure import reduce, period, zero, locate
    from census import map_event

    p = period(s)
    t0 = zero(t, y, p)
    x = reduce(t, y, p, t0)
    (ev,) = locate(x)
    ratios = []
    for i, o in [(0.12, 0.16), (0.14, 0.22), (0.21, 0.29)]:
        xx = reduce(t, y, p, t0, inner=i, outer=o)
        e = map_event(xx, ev, x)
        ups, downs = branch_profiles(xx, e, aligned(t, y, p, xx, span=i + o)[0])
        for a in [0.08, 0.10, 0.12]:
            ix = abs(PH) < a + 0.00001
            n = np.trapezoid(ups[:, 1:][:, ix], axis=1)
            m = np.trapezoid(downs[:, 1:][:, ix], axis=1)
            ratios.append(n.mean() / m.mean())
    return np.array(ratios)
