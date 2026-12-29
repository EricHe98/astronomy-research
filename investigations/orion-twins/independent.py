"""Post-forecast infrared test on W1 and W2 together. Images in infrared.py."""

from geometry import EPOCH, shape
import numpy as np
from scipy.optimize import least_squares


def fitted(
    d,
    y,
    skip=-1,
    band=None,
    linear=False,
    flat=False,
    qmin=1,
    stretch=0.945,
    model=False,
):
    use = (d.night != skip) & (d.qual_frame >= qmin) & np.isfinite(y)
    if band is not None:
        use &= d.band == band
    h = d.h.to_numpy()[use]
    k = d.band.to_numpy()[use].astype(int) - 1
    j = d.j.to_numpy()[use].astype(int)
    years = (d.t.to_numpy()[use] - EPOCH) / 365.25
    _, ix = np.unique(d.night.to_numpy()[use] * 2 + k, return_inverse=True)
    n = max(ix) + 1
    # Errors estimated from the out-of-eclipse measurements and scatter
    # within visit, with 0.06 relative flux minimum.
    v = y[use]
    bg = abs(h) > 7
    noise = np.array(
        [
            (
                max(
                    0.06,
                    np.nanmedian(abs(v[bg & (k == b)] - np.nanmedian(v[bg & (k == b)])))
                    * 1.4826,
                )
                if b in k
                else 0.10
            )
            for b in [0, 1]
        ]
    )

    def res(z):
        center = (
            np.where(j == 0, -0.0881, 0.0127) + years / 20 * z[j if not flat else j * 0]
        )
        x = (h - center) / stretch
        dip = np.where(j == 0, shape(x, 0, 220), shape(x, 1, 220))
        base = z[6 + ix]
        if linear:
            base = base + z[6 + n + ix] * h / 12
        return (base - z[2 + 2 * j + k] * dip - v) / noise[k]

    z0 = np.r_[0.0, 0.0, 0.36, 0.36, 0.4, 0.4, np.ones(n), np.zeros(n if linear else 0)]
    bounds = (
        np.r_[-4.0, -4.0, np.zeros(4), np.zeros(n), np.full(n if linear else 0, -1.0)],
        np.r_[4.0, 4.0, np.full(4, 0.85), np.full(n, 2.0), np.ones(n if linear else 0)],
    )
    starts = [(0, 0), (-2, 2), (2, -2)] if not flat else [(0, 0), (-2, -2), (2, 2)]
    options = []
    for pair in starts:
        z0[:2] = pair
        sol = least_squares(res, z0, bounds=bounds, loss="soft_l1", f_scale=1.5)
        if sol.success:
            options.append(sol)
    sol = min(options, key=lambda s: s.cost)
    if model:
        out = np.full(len(d), np.nan)
        out[use] = res(sol.x) * noise[k] + v
        return out
    z = sol.x.copy()
    if flat:
        z[1] = z[0]
    return np.r_[z[1] - z[0], z[:6], sol.cost * 2, noise]


def infrared_test(d, f):
    y = f[:, 0, 0]
    best = fitted(d, y)
    static = fitted(d, y, flat=True)
    print("WISE change and costs", best.round(4), static.round(4))
    print(
        "W1/W2/linear/Q0/sky",
        *[
            round(fitted(d, y, **k)[0], 3)
            for k in [dict(band=1), dict(band=2), dict(linear=True), dict(qmin=0)]
        ],
        round(fitted(d, f[:, 1, 0])[0], 3)
    )
    drops = np.array([fitted(d, y, skip=v)[0] for v in d.night.unique()])
    jack = np.std(drops) * np.sqrt(len(drops) - 1)
    print("drop-one visit", drops.round(3), "jackknife", round(jack, 4))
    return best, static, drops, jack


def ir_null(d, f):
    # Whole-visit residual sign swaps around a fitted static eclipse clock.
    # Deliberately conditional on the observed epochs, not an exact p-value.
    y = f[:, 0, 0]
    null = fitted(d, y, flat=True, model=True)
    _, group = np.unique(d.night, return_inverse=True)
    out = []
    for k in range(2 ** (1 + max(group))):
        ysim = null + (y - null) * (1 - 2 * ((k >> group) & 1))
        alt = fitted(d, ysim)
        ctl = fitted(d, ysim, flat=True)
        out.append((alt[0], ctl[7] - alt[7]))
    out = np.array(out)
    print(
        "IR swaps",
        len(out),
        np.sum(out[:, 1] >= out[0, 1] - 1e-4),
        "rms",
        np.mean(out[:, 0] ** 2) ** 0.5,
        "range",
        np.percentile(out[:, 0], [0, 16, 50, 84, 100]),
    )
    return out
