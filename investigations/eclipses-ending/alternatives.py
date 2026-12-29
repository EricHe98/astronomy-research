"""Physical alternatives for the eclipse and astrometry tests."""

import numpy as np
from scipy.optimize import minimize_scalar
from dynamics import SYSTEMS
from sky import fit, test
from injections import physical


def astrometric(k, a, state, ephem, parallax):
    # Jacobi vectors emerge in the same arbitrary sky orientation. Model the
    # outer and inner photocentres using the published Kepler light shares.
    t0, inner, outer, q, Q, rr, f, _, ar, _ = SYSTEMS[k]
    unit = ar * 695700 / 149597870.7 * parallax
    ai = unit * (inner[0] / outer[0]) ** (2 / 3) / (1 + Q) ** (1 / 3)
    outer_xy = (f[2] - Q / (1 + Q)) * state[:, 2:] * ai
    inner_xy = (f[1] - (1 - f[2]) * q / (1 + q)) * state[:, :2] * ai

    def body(uv):
        x, y = uv.T
        co, si = a[:, 1:3].T
        solutions = []
        for sign in (-1, 1):
            cost, b, _ = fit(a, [co * x + sign * si * y, si * x - sign * co * y])
            solutions.append([cost, np.hypot(*b[-2:]), sign])
        return min(solutions)

    # Eclipse stress: exclude all crossings inside +/- one nominal contact
    # duration plus two hours. This is a calendar cut rather than a flux cut.
    d = abs(a[:, 0, None] - ephem[:, 0])
    ok = np.all(d > (2 + ephem[:, 4]) / 24, axis=1)
    filtertest = test(a[ok], k)
    return np.r_[
        unit * abs(f[2] - Q / (1 + Q)),
        unit * Q / (1 + Q),
        body(outer_xy),
        body(outer_xy + inner_xy),
        sum(~ok),
        filtertest[[1, 4, 10]],
        test(a, k, extra=[a[:, 12]])[[1, 4]],
        test(a, k, agis=True)[[1, 4]],
    ]


def physical_rival(records, geo, err):
    # At each actual conjunction preserve the computed radial distance
    # and sky-plane speed. Keep a common inclination for all epochs.
    # The separation at conjunction is r |cos i| to first order.
    from blocks import GROUPS
    from compare import TARGET
    from profiles import fit as measure

    items = []
    for s, c, b, w, x, y, dt in records:
        g = geo[np.argmin(abs(geo[:, 0] - c))]
        items.append((s, measure(x, y[:, 0], dt, TARGET)[1], *g[2:]))
    rows = np.array(items)

    def group(values):
        return np.array(
            [np.mean([np.median(values[rows[:, 0] == s]) for s in gr]) for gr in GROUPS]
        )

    obs = group(rows[:, 1])
    h = sum(SYSTEMS[TARGET][5])
    # Tabulate the FWHM relative to first-to-last contact duration.
    grid = np.linspace(0.45, 0.995, 70)
    f = np.array([physical(b, 1)[0] for b in grid])

    def chord(b):
        width = 48 * h * np.sqrt(np.maximum(0, 1 - b * b)) / rows[:, 6]
        return group(np.interp(b, grid, f) * width)

    def profile(pred):
        scale = np.sum(obs * pred / err**2) / np.sum((pred / err) ** 2)
        return np.r_[np.sum(((obs - pred * scale) / err) ** 2), scale, pred * scale]

    changing = profile(chord(rows[:, 2]))
    fixed = profile(np.ones(5))

    def steady(l):
        return profile(chord(rows[:, 5] * l / h))

    result = minimize_scalar(
        lambda l: steady(l)[0], bounds=(0.055, 0.097), method="bounded"
    )
    assert result.success
    fixed_i = steady(result.x)

    # Free uniform rescaling can become unrealistic. Also retain physical scale.
    def abs_cost(l):
        return np.sum(((obs - chord(rows[:, 5] * l / h)) / err) ** 2)

    ref = minimize_scalar(abs_cost, bounds=(0.055, 0.097), method="bounded")
    return (
        changing,
        fixed,
        fixed_i,
        np.r_[ref.fun, ref.x, chord(rows[:, 5] * ref.x / h)],
    )


def rv_stress(v, x):
    from velocities import covariance

    ref = covariance(v, x)
    z = v[:, 3] == 1
    err = (v[z, 1] - x[z]) - np.median(v[z, 1] - x[z])
    n = np.where(z)[0][abs(err).argmax()]
    worst = covariance(np.delete(v, n, axis=0), np.delete(x, n))
    return np.r_[v[n, 0], err[abs(err).argmax()], worst[2:6]]


def lightcheck(data, orbit, coef, delta=0):
    """All nominally in-eclipse ZTF points. One term per night with an
    error no smaller than one exposure, or the measured night scatter.
    """
    from calibrate import shift
    from profiles import pulse
    from ground import audit, K

    c = orbit[:, 0] + shift(orbit[:, 0], K, coef) + delta / 1440
    n, result = audit(data, orbit, coef, delta)
    ix = np.argmin(abs(result[:, 1, None] - c), axis=1)
    t = result[:, 2]
    heights = []
    for b, d, w, lag in zip(*orbit[ix, 2:5].T, t):
        width = 1.04123 * physical(b, w)[0]
        heights.append(
            [
                d * pulse(np.array([lag]), 1 / 120, width, 1.65)[0],
                83 * pulse(np.array([lag]), 1 / 120, 1.144, 1.65)[0],
            ]
        )
    # Linearized flux differences in ppt.
    flux = 10 ** (-result[:, 3] / 2500)
    e = result[:, 4] * np.log(10) * 0.4 * flux
    rows = np.c_[result[:, 0], 1000 * (1 - flux), e, heights]
    nightly = []
    for night in np.unique(rows[:, 0]):
        g = rows[rows[:, 0] == night]
        m = np.mean(g, axis=0)
        m[2] = max(np.median(g[:, 2]), np.std(g[:, 1]))
        nightly.append(m)
    nightly = np.array(nightly)

    def fit(x):
        a = x[:, 3:] / x[:, 2, None]
        y = x[:, 1] / x[:, 2]
        b = (a.T @ y) / (a * a).sum(axis=0)
        return np.r_[b, ((y[:, None] - a * b) ** 2).sum(axis=0)]

    return (
        n,
        result,
        nightly,
        fit(nightly),
        np.array([fit(np.delete(nightly, i, axis=0)) for i in range(len(nightly))]),
    )


def recovery(z):
    """Weak comparison. Refit a single depth at fixed predicted times.
    Displace the whole season, requiring the same number of usable events."""
    from profiles import covered, fixed, SPAN

    k = 6964043
    rows = z["events"]
    rows = rows[(rows[:, 0] == k) & (rows[:, 7] > 0)]

    def trial(sets, delta):
        vals = []
        for s, (t, y) in sets.items():
            v = []
            for row in rows[rows[:, 1] == s]:
                t0, w, dt = row[3], row[5], row[6]
                h = SPAN[k]
                x = (t - t0) * 24 - delta
                take = abs(x) < 1.7 * h
                if not covered(x[take], dt, k):
                    return np.nan
                x = x[take]
                u = y[take]
                v.append(
                    fixed(
                        x,
                        1000 * (u / np.median(u[abs(x) > 0.7 * h]) - 1),
                        dt,
                        k,
                        0.60 * w,
                    )[0]
                )
            vals.append(np.median(v))
        return np.mean(vals)

    # Each sector independently samples the same grid of displaced phases.
    out = []
    for sec in np.unique(rows[:, 1]):
        sets = {sec: z[f"full{int(sec)}"].T}
        x = trial(sets, 0)
        d = np.arange(10, 53, 0.5)
        comp = np.array([trial(sets, dt) for dt in np.r_[d, -d]])
        comp = comp[np.isfinite(comp)]
        out.append([sec, x, sum(comp >= x), len(comp)])
    return np.array(out)


def sensitivities(geo):
    """Last geometric crossings in the point trajectories, not probabilistic dates."""
    # Ignore calendar shifts of a few minutes here.
    m = geo[geo[:, 1] == 0]
    rows = []
    for h in (0.0656, 0.0676, 0.0694):
        for tilt in (-0.15, 0, 0.15):
            b = m[:, 2] * 0.0676 - m[:, 5] * np.sin(np.deg2rad(tilt))
            crossing = m[b < h][-1, 0]
            rows.append([h, tilt, crossing])
    return np.array(rows)
