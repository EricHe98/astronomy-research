"""Forward tests. The injected silhouette is independent of the edge fit."""

from functools import lru_cache

import numpy as np
from scipy.ndimage import uniform_filter1d

from edges import ELEMENTS, events, measure

P = ELEMENTS["K"][1]
REFERENCE = 1710.0
EPOCHS = np.array([1697.0, 1723.0, 2434.0, 2811.0, 3354.0, 3560.0])
RATE = 0.0144


def width(b, scale=3.15):
    return P * 1440 / np.pi * np.arcsin(np.sqrt((1 - b * b) / (scale**2 - b * b)))


def disk(n):
    j = np.arange(n) + 0.5
    phi = j * np.pi * (3.0 - np.sqrt(5.0))
    return np.sqrt(j / n) * np.array([np.cos(phi), np.sin(phi)])


@lru_cache(maxsize=64)
def light(
    b,
    angle=-85.0,
    tilt=41.0,
    flat=0.089,
    dark=0.16,
    scale=3.15,
    k=0.081,
    limb=(0.1588, 0.2544),
    ns=1024,
):
    """Occult a projected oblate spheroid. Unit = R_equator. Visible z is positive."""
    i, lam = np.deg2rad([tilt, angle])
    sx, sy, sz = np.sin(i) * np.sin(lam), np.sin(i) * np.cos(lam), np.cos(i)
    excess = (1.0 - flat) ** -2 - 1
    qzz = 1.0 + excess * sz**2

    def bright(x, y):
        dot = sx * x + sy * y
        p = excess * dot * sz
        discr = p * p - qzz * (x * x + y * y + excess * dot**2 - 1)
        z = (np.sqrt(np.maximum(discr, 0)) - p) / qzz
        height = dot + sz * z
        j = excess * height
        mu = (z + sz * j) / (
            np.sqrt((x + sx * j) ** 2 + (y + sy * j) ** 2 + (z + sz * j) ** 2) + 1.0e-16
        )
        low = 1 - mu
        cos2 = height**2 / np.maximum(1.0e-16, x * x + y * y + z * z)
        return np.where(
            discr > 0,
            (1 - limb[0] * low - limb[1] * low**2) * (1 - dark * (1 - cos2)),
            0.0,
        )

    base = bright(*disk(30000)).mean()
    dx, dy = disk(ns) * k
    t = np.arange(-1580, 1581) * 0.1
    v = np.zeros(len(t))
    for ii in np.array_split(np.arange(len(t)), 40):
        a = t[ii, None] * 2 * np.pi / (1440 * P)
        v[ii] = bright(scale * np.sin(a) + dx, -b * np.cos(a) + dy).mean(1)
    # Convolve at 0.1 min intervals with the 120 s cadence.
    avg = uniform_filter1d(v, 20, mode="constant")
    return t - 0.05, -1.0e6 * k * k * avg / base


def simulated(b, angle=-85.0, **kw):
    t, v = light(b, angle, **kw)
    s = np.arange(-155, 156, 2.0)
    return measure("K", s, np.interp(s, t, v))


def trajectory(dt, b0=0.2, rate=RATE, spin=-0.31, **kw):
    return simulated(b0 + dt * rate, -85.0 + dt * spin, **kw)


def variants():
    return {
        "nominal": {},
        "spherical": {"flat": 0.0, "dark": 0.0},
        "weak": {"flat": 0.04, "dark": 0.08},
        "steep": {"dark": 0.26, "limb": (0.30, 0.25)},
        "mirror": {"tilt": 139.0},
        "scale": {"scale": 3.10},
        "no_node": {"rate": 0.0},
        "low_b": {"b0": 0.155},
        "finer": {"ns": 3072},
    }


def published_shapes(years=4.76):
    """Keep the frozen rate, stress the geometry at the observed time span."""
    def change(**shape):
        return trajectory(years, **shape)[0] - trajectory(0., **shape)[0]

    # Jones et al. rounded a/R*, and Ahlers et al. abstract's radius ratio.
    # Our light() expects (Req - Rpol) / Req, not Req / Rpol - 1.
    return np.array([change(), change(b0=.195, scale=3.091), change(flat=1-1/1.089)])


def forecasts():
    dt = (EPOCHS - REFERENCE) / 365.25
    print("spherical", width(0.2 + dt * RATE) - width(0.2))
    print("opposite", width(0.2 - dt * RATE) - width(0.2))
    norms = np.array([trajectory(t) for t in dt])
    print("injected widths, midpoints, depths", norms[:, [0, 1, 4, 8]].round(3))
    for name, kw in variants().items():
        u = trajectory(0.0, **kw)
        v = trajectory(dt[-2:].mean(), **kw)
        print(
            name, "width", round(u[0], 3), "change", np.round((v - u)[[0, 1, 2, 6]], 3)
        )
    h = dt[-2:].mean()
    for rate in [RATE - 0.0025, RATE + 0.0025, -RATE]:
        print("rate", rate, (trajectory(h, rate=rate)[0] - trajectory(0.0)[0]).round(3))
    return norms


def inject(data, offsets=(0.25, 0.75), rates=(0.0, RATE)):
    trials = {}
    for key, stream in data.items():
        a, s = key
        if a != "K":
            continue
        dt = (EPOCHS[[14, 15, 41, 55, 75, 82].index(s)] - REFERENCE) / 365.25
        for rate in rates:
            tm, v = light(0.2 + rate * dt, -85.0 - (dt * 0.31 if rate else 0.0))
            for off in offsets:
                for i, mid, t, y, p in events(key, stream, off):
                    model = np.interp(t, tm, v, left=0, right=0)
                    m = measure(a, t, y + model)
                    if m is not None:
                        trials[rate, off, s, i] = [
                            mid,
                            m[0],
                            measure(a, t, p + model)[0],
                            measure(a, t, y + model, half=10)[0],
                        ]
    return trials


def geometry(change=-2.693, error=0.684):
    # Harre et al. 2023, Table 8. First order in e, fixed line of nodes.
    w = 4.426 + 0.001624 * (EPOCHS - 1162.09119) / 1.48111973
    e = 0.00122
    fac = (1 - e**2) / (1 + e * np.sin(w))
    transit = width(0.2 * fac) * np.sqrt(1 - e**2) / (1 + e * np.sin(w))
    print("apsidal-only transit change", transit[-2:].mean() - transit[:2].mean())
    # Direct spherical inversion and an anchored oblate-star grid. Marginal errors
    # on b0 and shape are NOT represented by these sensitivity calculations.
    yrs = 1740.042 / 365.25
    for b0, ar in [(0.20, 3.07), (0.16, 3.09)]:
        diff = change + np.array([error, 0, -error])
        c = np.sin((width(b0, ar) + diff) * np.pi / (1440 * P)) ** 2
        print("spherical rate", b0, (np.sqrt((1 - ar**2 * c) / (1 - c)) - b0) / yrs)
        grid = np.arange(0, 0.0301, 0.003)
        w0 = trajectory(0.0, b0=b0, scale=ar)[0]
        shift = np.array(
            [trajectory(yrs, b0=b0, scale=ar, rate=r)[0] - w0 for r in grid]
        )
        assert (
            np.all(np.diff(shift) < 0)
            and shift[-1] < min(diff)
            and shift[0] > max(diff)
        )
        print(
            "b0, scale, width, predicted change, rate",
            b0,
            ar,
            w0,
            np.interp(RATE, grid, shift),
            np.interp(diff, shift[::-1], grid[::-1]),
        )
    for kw in [
        {"dark": 0.08},
        {"dark": 0.26},
        {"limb": (0.30, 0.25)},
        {"k": 0.077},
        {"k": 0.085},
    ]:
        print(
            "stationary change", kw, (simulated(0.2, **kw) - simulated(0.2))[[0, 4, 8]]
        )
    # Stephan et al. (2022) Table 1. Unweighted slopes and within-instrument changes.
    from datetime import date

    dates = [
        "2014-11-14",
        "2015-11-06",
        "2016-06-12",
        "2017-08-01",
        "2018-07-03",
        "2018-07-21",
        "2019-06-22",
    ]
    t = np.array(
        [(date.fromisoformat(v) - date(2014, 11, 14)).days / 365.25 for v in dates]
    )
    for b in np.array(
        [
            [0.1176, 0.1297, 0.1766, 0.1912, 0.1873, 0.1954, 0.2004],
            [0.1171, 0.1363, 0.1725, 0.1905, 0.1884, 0.1994, 0.2016],
        ]
    ):
        slopes = [
            np.polyfit(t[j], b[j], 1)[0]
            for j in ([0, 1, 2], [3, 5], [4, 6], list(range(7)))
        ]
        print("TRES, HARPS-N, PEPSI, pooled", np.round(slopes, 6))


if __name__ == "__main__":
    forecasts()
    geometry()
