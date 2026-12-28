"""Recover primary-planet crossings without using measured midtimes as seeds."""

from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares

from sky import SECTORS

# Rounded blind search centers and shape accelerations from sky.py, not Table 1.
CENTERS = np.array(
    [
        1391.2,
        1483.9,
        1579,
        2050,
        2142.4,
        2238.2,
        2331,
        2989.6,
        3085.4,
        3178.3,
        3744.5,
        3836.9,
        3932.7,
    ]
)
ALL_CENTERS = np.r_[CENTERS, 4025.6]
ALL_SECTORS = np.r_[SECTORS, 98]
IMPACT = np.array(
    [
        0.595,
        0.631,
        0.559,
        0.544,
        0.550,
        0.500,
        0.542,
        0.467,
        0.422,
        0.465,
        0.413,
        0.421,
        0.391,
        0.430,
    ]
)
SPEED = np.array(
    [
        4.862,
        7.112,
        3.714,
        5.954,
        6.142,
        4.719,
        7.297,
        6.261,
        4.707,
        7.349,
        5.945,
        6.264,
        4.705,
        7.324,
    ]
)
ACC = np.array(
    [
        0.141,
        -0.093,
        0.097,
        0.134,
        -0.170,
        0.136,
        -0.075,
        -0.166,
        0.134,
        -0.072,
        0.133,
        -0.166,
        0.134,
        -0.074,
    ]
)
K = 0.0525
DUR = 48 * np.sqrt((1 + K) ** 2 - IMPACT**2) / SPEED


def phase(t):
    return (t - 1482.90737 + 7.304285) % 14.60857 - 7.304285


def uneclipsed(t):
    z = phase(t)
    return (abs(z) > 0.164) & (abs(z - 6.626) > 0.205)


def light(path, pdc=False, strict=False):
    from astropy.io import fits

    a = fits.getdata(path, 1)
    f = "PDCSAP_FLUX" if pdc else "SAP_FLUX"
    y, err, t, bg = [a[k].astype(float) for k in (f, f + "_ERR", "TIME", "SAP_BKG")]
    q = a["QUALITY"]
    k = np.isfinite(y + err + t + bg) & (err > 0) & ((q & ~(0 if strict else 4096)) == 0)
    return np.array([t[k], y[k], err[k], bg[k], q[k]])


def edge(rows=2):
    from obtain import fficube

    t, q, f, x, y, first = fficube(3)
    assert np.hypot(x - 7, y - 7) < 0.2 and first[1] == 2041
    sky = np.nanmedian(f[:, :8, :4], axis=(1, 2))
    v = (f[:, 8 - rows : 8, 6:9] - sky[:, None, None]).sum(axis=(1, 2))
    k = np.isfinite(v + t) & (q == 0)
    return np.array([t[k], v[k], np.full(k.sum(), 2.4), sky[k], q[k]])


def mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


@lru_cache(None)
def profile(k=K, u=0.394, v=0.018):
    """Integrate the quadratic stellar disk under a small circular occulter.
    Integrate in radius about the star, with exact azimuthal overlap.
    """
    z = np.linspace(0, 1 + k, 2401)
    p, w = np.polynomial.legendre.leggauss(60)
    lo = np.maximum(0, z - k)[:, None]
    hi = np.minimum(1, z + k)[:, None]
    r = lo + (hi - lo) * (1 + p) / 2
    mu = np.sqrt(1 - r * r)
    c = (r * r + z[:, None] ** 2 - k * k) / (2 * r * np.maximum(z[:, None], 1e-12))
    q = np.arccos(np.clip(c, -1, 1)) * r * (1 - u * (1 - mu) - v * (1 - mu) ** 2)
    return z, (q @ w) * (hi - lo).ravel()


def shape(dt, duration, i, cadence, asym=True, delta_b=0, params=(K, 0.394, 0.018)):
    # duration parametrizes the linearized contact-to-contact time in hours.
    # Apply the derivative of the relative transverse speed at conjunction.
    b = IMPACT[i] + delta_b
    k = params[0]
    n = 15 if cadence > 300 else 3
    x = dt[:, None] + ((np.arange(n) + 0.5) / n - 0.5) * cadence / 86400
    x = x * (1 + 0.5 * ACC[i] * x * asym) * 48 * np.sqrt((1 + k) ** 2 - b * b) / duration
    z, y = profile(*params)
    return np.interp(np.sqrt(x * x + b * b), z, y, right=0).mean(axis=1) / np.interp(b, z, y)


def search(x, y, err, X, d):
    # Binned, whitened search, quadratic continuum profiled at every seed.
    a = np.floor(144 * x).astype(int)
    _, j = np.unique(a, return_inverse=True)
    w = np.bincount(j, 1 / err**2)

    def avg(z):
        return np.bincount(j, z / err**2) / w

    t = avg(x)
    p = np.column_stack([avg(z) for z in X.T]) * np.sqrt(w[:, None])
    Q = np.linalg.qr(p)[0]
    f = avg(y) * np.sqrt(w)
    f -= Q @ (Q.T @ f)
    loc = np.arange(-0.32, 0.321, 0.008)
    length = d * np.arange(0.7, 1.31, 0.1)
    m, h = np.meshgrid(loc, length)
    a = abs(t[None, :] - m.reshape(-1, 1)) * 48 / h.reshape(-1, 1)
    box = np.clip((1 - a) / 0.14, 0, 1) * np.sqrt(w)
    score = -(box @ f) / np.sqrt(np.maximum(0.001, (box * box).sum(1) - ((box @ Q) ** 2).sum(1)))
    k = score.argmax()
    return m.ravel()[k], h.ravel()[k], score[k]


def fit(series, i, center=None, degree=2, span=0.79, asym=True, sky=False, inj=None):
    if center is None:
        center = ALL_CENTERS[i]
    cadence = 1800 if i == 0 else 120
    t, f, e, bkg, flag = series
    k = (abs(t - center) < span) & uneclipsed(t)
    if k.sum() < 0.55 * span * 2 * 86400 / cadence:
        return None
    if sky and np.std(bkg[k]) == 0:
        return None
    x = t[k] - center
    med = np.median(f[k])
    y = (f[k] / med - 1) * 1000
    err = e[k] / med * 1000
    base = np.vander(x, degree + 1, increasing=True)
    if sky:
        base = np.column_stack([base, (bkg[k] - np.median(bkg[k])) / np.std(bkg[k])])
    if inj is not None:
        dt, d, a, db = inj
        y -= a * shape(x - dt, d, i, cadence, True, db, (0.053, 0.34, 0.08))
    d = DUR[i]
    off, length, z = search(x, y, err, base, d)

    def residual(p):
        return (y + p[2] * shape(x - p[0], p[1], i, cadence, asym) - base @ p[3:]) / err

    # A robust cost downweights isolated cosmic rays, never rejects a dip.
    u = np.zeros(base.shape[1])
    res = least_squares(
        residual,
        [off, length, 2.8, *u],
        bounds=([-0.35, 0.62 * d, 0, *(-np.inf + u)], [0.35, 1.38 * d, 10, *(np.inf + u)]),
        loss="soft_l1",
        f_scale=3,
        max_nfev=100,
    )
    a, h, depth = res.x[:3]
    errp = np.sqrt(np.maximum(0, np.diag(np.linalg.pinv(res.jac.T @ res.jac)))) * max(
        1, mad(res.fun)
    )
    contact = a + np.array([-1, 1]) * h / 48
    cover = [int(np.sum(abs(x - u) < 0.022)) for u in contact]
    good = bool(
        res.success
        and min(cover) >= max(1, round(0.022 * 86400 / cadence))
        and abs(a) < 0.34
        and 0.63 * d < h < 1.37 * d
        and 0 < errp[0] * 1440 < 45
    )
    return {
        "mid": center + a,
        "err": errp[0] * 1440,
        "h": h,
        "dh": errp[1],
        "depth": depth,
        "dd": errp[2],
        "score": z,
        "good": good,
        "contacts": cover,
        "n": len(x),
        "flag": int(np.sum(flag[k] != 0)),
        "rms": mad(res.fun),
        "fit": res.x,
    }


def original(i, method="sap"):
    from obtain import C

    if i == 0:
        return edge(1 if method == "pdc" else 2)
    return light(C / f"s{ALL_SECTORS[i]}.fits", method == "pdc", method == "strict")


def benchmarks(n=10):
    for i, s in enumerate(SECTORS[:n]):
        for mode in ("sap", "linear", "symmetric", "sky", "pdc"):
            r = fit(
                original(i, mode),
                i,
                degree=1 if mode == "linear" else 2,
                asym=mode != "symmetric",
                sky=mode == "sky",
            )
            print(
                s,
                mode,
                *(
                    ["missing"]
                    if r is None
                    else [
                        round(float(r[j]), 5 if j == "mid" else 2)
                        for j in ("mid", "err", "h", "dh", "depth", "score", "rms")
                    ]
                    + [r["good"], r["contacts"]]
                ),
            )


if __name__ == "__main__":
    benchmarks()
