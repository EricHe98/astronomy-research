"""Transit-level DR4 astrometry. One data point per crossing."""

import numpy as np
from astropy.time import Time
from scipy.optimize import minimize_scalar
from dynamics import SYSTEMS, axis


def vec(s):
    return np.asarray(s.strip("()").split(","), float)


def transit(df):
    assert df.transit_id.is_unique
    rows = []
    for h in df.itertuples():
        y = vec(h.centroid_pos_al)
        err = vec(h.centroid_pos_error_al)
        time = vec(h.obs_time_tcb) / 86400e9 + 55197.5
        theta = vec(h.scan_pos_angle)
        good = np.isfinite(
            y + err + time + theta + h.parallax_factor_al + h.obs_time_bary_corr
        ) & (err > 0)
        good[0] = False
        if sum(good) < 3:
            continue
        used = (
            np.array(
                [z.strip() == "true" for z in h.used_by_agis_al.strip("()").split(",")]
            )
            & good
        )

        def centre(mask):
            if mask.sum() < 3:
                return np.nan, np.nan
            mid = np.median(y[mask])
            e = max(np.median(err[mask]), 1.4826 * np.median(abs(y[mask] - mid)))
            return mid, e * 1.2533 / np.sqrt(sum(mask))

        a = np.deg2rad(np.median(theta[good]))
        rows.append(
            [
                np.median(time[good]) + h.obs_time_bary_corr / 86400e9,
                np.cos(a),
                np.sin(a),
                h.parallax_factor_al,
                *centre(good),
                *centre(used),
                sum(good),
                sum(used),
                float(h.blended or h.multipeak),
                h.g_mag,
                np.nanmedian(vec(h.colour_factor_al)[good]),
            ]
        )
    v = np.array(rows)
    v[:, 0] = Time(v[:, 0] + 2400000, format="jd", scale="tcb").tdb.jd - 2400000
    return v[v[:, 0].argsort()]


def fit(a, extra=(), floor=0.1, agis=False):
    dt = (a[:, 0] - 57600) / 365.25
    mat = np.column_stack((a[:, 1:3], dt[:, None] * a[:, 1:3], a[:, 3], *extra))
    y, e = a[:, 6:8].T if agis else a[:, 4:6].T
    w = 1 / np.hypot(floor, e)
    ok = np.isfinite(y + w) & np.isfinite(mat).all(axis=1)
    b = np.linalg.lstsq(mat[ok] * w[ok, None], y[ok] * w[ok], rcond=None)[0]
    r = y - mat @ b
    return float(np.sum((r[ok] * w[ok]) ** 2)), b, r


def plane(times, orbit, period=None, tau=None):
    p, e, w, i, t0, node = orbit
    m = 2 * np.pi * (times - (t0 if tau is None else tau)) / (period or p)
    E = m.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    w = np.deg2rad(w)
    X = np.cos(E) - e
    Y = np.sqrt(1 - e * e) * np.sin(E)
    return X * np.cos(w) - Y * np.sin(w), X * np.sin(w) + Y * np.cos(w)


def project(a, uv):
    return np.column_stack([a[:, 1:3] * b[:, None] for b in uv])


def inclination(coef):
    m = coef[-4:].reshape(2, 2)
    major, minor = np.linalg.svd(m, compute_uv=False)
    return major, np.rad2deg(np.arccos(np.sign(np.linalg.det(m)) * minor / major))


def benchmark(a):
    def cost(f):
        phase = 2 * np.pi * f * (a[:, 0] - 57600)
        return fit(a, [project(a, (np.cos(phase), np.sin(phase)))], 0.15)[0]

    freq = np.arange(0.01, 0.5, 1 / (12 * np.ptp(a[:, 0])))
    values = np.array([cost(f) for f in freq])
    i = values.argmin()
    peak = minimize_scalar(
        cost,
        bounds=(freq[i - 1], freq[i + 1]),
        method="bounded",
        options={"xatol": 1.0e-12},
    )
    # Boden et al. and the orientation convention used in the Gaia16aye control
    uv = plane(a[:, 0], (25.208958, 0.10166, 313.07, 61.56, 51786.908, 262.29))
    x, y = uv
    angle = np.deg2rad(262.29)
    co = np.cos(np.deg2rad(61.56))
    signal = (np.cos(angle) * x - np.sin(angle) * co * y) * a[:, 1] + (
        np.sin(angle) * x + np.cos(angle) * co * y
    ) * a[:, 2]
    c0 = fit(a, [], 0.15)[0]
    locked = fit(a, [signal], 0.15)
    full = fit(a, [project(a, uv)], 0.15)
    return np.array(
        [
            1 / peak.x,
            c0,
            peak.fun,
            locked[0],
            locked[1][-1],
            full[0],
            *inclination(full[1]),
        ]
    )


def shape(a, k, sgn, period=None, tau=None):
    orbit = SYSTEMS[k][2]
    u, v = plane(a[:, 0], orbit, period, tau)
    co = sgn * np.cos(np.deg2rad(orbit[3]))
    c, s = a[:, 1:3].T
    return np.c_[u * c + co * v * s, u * s - co * v * c]


def test(a, k, period=None, tau=None, floor=0.1, agis=False, extra=()):
    kw = dict(agis=agis, floor=floor)
    c0 = fit(a, extra, **kw)[0]
    costs = []
    for sgn in (1, -1):
        xx = shape(a, k, sgn, period, tau)
        cost, b, res = fit(a, [*extra, xx], **kw)
        costs.append(
            [
                cost,
                sgn,
                np.hypot(*b[-2:]),
                np.degrees(np.arctan2(b[-1], b[-2])),
                b[4],
                np.median(abs(res[np.isfinite(res)])),
            ]
        )
    locked = min(costs)
    uv = plane(a[:, 0], SYSTEMS[k][2], period, tau)
    free = fit(a, [*extra, project(a, uv)], **kw)
    return np.array([c0, c0 - locked[0], *locked, free[0], *inclination(free[1])])


def deletions(a, k):
    group = np.floor((a[:, 0] - 56658.5) / 182.625)
    return np.array([test(a[group != j], k) for j in np.unique(group)])


def diagnose(a, k):
    v = test(a, k)
    print(
        k,
        len(a),
        "ref",
        round(axis(k), 3),
        "c0/gain/c1/sgn/axis/angle/plx/MAD/free/axis/i",
        v.round(3),
    )
    print(
        "CCD",
        int(a[:, 8].sum()),
        int(a[:, 9].sum()),
        "blend",
        a[:, 10].sum(),
        "AGIS",
        test(a, k, agis=True)[[1, 4, 10]].round(3),
    )
    print(
        "leave semesters gain and axis, free i",
        np.round(
            np.percentile(deletions(a, k)[:, [1, 4, 10]], [0, 50, 100], axis=0), 3
        ),
    )
    print("floor .15", test(a, k, floor=0.15)[[1, 4, 10]].round(3))


if __name__ == "__main__":
    from positions import get, BENCH

    a = transit(get([BENCH]))
    print(len(a), benchmark(a))
