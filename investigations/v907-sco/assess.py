"""Frozen common-delay test for sectors 91–93. No ephemeris search."""

import numpy as np
from eclipses import DAY, P, T, catalog, profile_fit
from geometry import loss
from orbits import forecast


def measure(raw):
    allrows = []
    for s in [13, 39, 66, 91, 92, 93]:
        if f"v{s}" not in raw:
            continue
        data = raw[f"v{s}"]
        main = catalog(s, data)

        def diff(**options):
            other = catalog(s, data, **options)
            return np.where(other[:, 12] == 1, other[:, 3] - main[:, 3], np.nan)

        alternatives = np.stack(
            [diff(col=2), diff(col=3), diff(baseline=1), diff(span=1.23), diff(col=9)]
        ).T
        floor = {13: 5, 39: 0.60, 66: 0.25}.get(s, 0.25)
        envelope = np.max(np.nan_to_num(abs(alternatives)), axis=1)
        sigma = np.hypot(main[:, 4], np.maximum(floor, envelope))
        allrows.append(np.column_stack([main, alternatives, sigma]))
    return np.vstack(allrows)


def membership(e):
    # Split each sector in two using MAST coverage midpoints, approximating
    # spacecraft orbits. Also test whole-sector removal.
    return 2 * (e[:, 0] - 91).astype(int) + (
        e[:, 2] > np.choose(e[:, 0].astype(int) - 91, [60789.02, 60816.31, 60842.96])
    )


def variables(e):
    z = (e[:, 2] - 60815) / 40
    r = e[:, 1] % 2
    return np.stack([1 + 0 * z, z, r, z * r, z * z, z * z * r, z**3], axis=1)


def detrend(e, y, degree=1):
    n = {1: 4, 2: 6, 3: 7}[degree]
    X = variables(e)[:, :n]
    keep = np.linalg.norm(X, axis=0) > 0
    X = X[:, keep]
    wt = 1 / e[:, -1]
    beta = np.linalg.lstsq(wt[:, None] * X, wt[:, None] * y if y.ndim == 2 else wt * y, rcond=None)[
        0
    ]
    return y - X @ beta


def signal(e, x, **kw):
    m = forecast(x, **kw)
    k = e[:, 1].astype(int) - int(m[0, 0])
    assert np.all(m[k, 0] == e[:, 1])
    return m[k, 3], m[k, 2], m[k, 4]


def comparison(e, y, lt, model, degree=1):
    d0 = detrend(e, y - lt, degree)
    dyn = detrend(e, model, degree)
    w = e[:, -1] ** -2
    scale = np.sum(d0 * dyn * w) / np.sum(dyn * dyn * w)
    cost = lambda r: np.sum(r * r * w)
    rms = lambda r: np.sqrt(cost(r) / np.sum(w))
    return np.array(
        [
            scale,
            cost(d0),
            cost(d0 - dyn),
            cost(d0 - scale * dyn),
            rms(d0),
            rms(d0 - dyn),
            rms(d0 - scale * dyn),
        ]
    )


def trials(e, models):
    v = e[(e[:, 0] >= 91) & (e[:, 12] == 1)]
    y = v[:, 3]
    for name, x in models.items():
        lt, dy, an = signal(v, x)
        print(name, "scale, baseline / fixed / scaled cost, then rms")
        for baseline in [1, 2, 3]:
            print("trend", baseline, comparison(v, y, lt, dy, baseline).round(3))
        for j in [0, 1]:
            ok = v[:, 1] % 2 == j
            print("parity", j, comparison(v[ok], y[ok], lt[ok], dy[ok]).round(3))
        print("analytic", comparison(v, y, lt, an).round(3))
        print("drop orbit, drop sector")
        for blocks in [membership(v), v[:, 0]]:
            print(
                np.round(
                    [
                        comparison(
                            v[blocks != b], y[blocks != b], lt[blocks != b], dy[blocks != b]
                        )[[0, 4, 5]]
                        for b in np.unique(blocks)
                    ],
                    3,
                )
            )
    return v


def injected(a, s, rv_order=True):
    # Inject a different physical profile into real off-eclipse intervals.
    # Use quarter-cycle offsets with the same cadence, flags and spacecraft
    # systematics. Alternate the sign of a six-minute artificial timing shift.
    t = a[0]
    cad = round(np.median(np.diff(t)) * 86400) / 86400
    first = int(np.ceil((t.min() - T) * 2 / P - 0.5))
    last = int(np.floor((t.max() - T) * 2 / P - 0.5))
    out = []
    for j in range(first, last + 1):
        tref = T + (j + 0.5) * P / 2
        ok = (abs(t - tref) < 0.38) & (a[7] == 0) & np.isfinite(a[1])
        dt = t[ok] - tref
        signal = a[1, ok]
        bias = (-1) ** (j // 2) * 6.0
        inc = {39: 76.6, 66: 80}.get(s, 82.0)
        yy = signal * (1 - 0.94 * loss(dt - bias / DAY, j, inc, cad, 0.43, rv_order=rv_order))
        r = profile_fit(dt, yy, cad)
        out.append(
            [
                s,
                j,
                tref,
                bias,
                r[0] - bias if r is not None else np.nan,
                r[-2] if r is not None else 0,
            ]
        )
    return np.array(out)


def benchmark(data, table):
    e = catalog(76, data)
    idx = np.argmin(abs(e[:, 2, None] - table[:, 0]), 1)
    use = (e[:, 12] == 1) & (abs(e[:, 2] - table[idx, 0]) < 0.2)
    measured = e[use, 3]
    ref = (table[idx[use], 0] - e[use, 2]) * DAY
    j = e[use, 1]
    X = np.stack([j**0, j, j % 2, j % 2 * j]).T
    offset = lambda f: f - X @ np.linalg.lstsq(X, f, rcond=None)[0]
    return np.array(
        [
            len(e),
            sum(e[:, 12] == 1),
            sum(use),
            np.median(measured - ref),
            np.median(abs(measured - ref)),
            np.corrcoef(offset(measured), offset(ref))[0, 1],
        ]
    )
