"""Gaia-only Campbell orbit, times as reduced barycentric MJD TDB."""

from sky import np, vectors, LIGHT, plate, rss
from scipy.optimize import least_squares

REF = 57936.375
NSS = np.array(
    [
        615.81653074,
        0.37686574,
        REF + 217.8510055,
        0.20408697,
        120.53827408899805,
        319.79361766698065,
        105.95988297268762,
        1.56962062,
    ]
)


def tau(tcb):
    return tcb - 1.550519768e-8 * (tcb + 2400000.5 - 2443144.5003725) - 6.55e-5 / 86400


NSS[0] *= 1 - 1.550519768e-8
NSS[2] = tau(NSS[2])


def kepler(t, p, e, t0):
    m = 2 * np.pi * (np.asarray(t) - t0) / p
    E = m.copy()
    for _ in range(14):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


def orbit(t, params=NSS):
    p, e, t0, axis, i, w, o, px = params
    x, y = kepler(t, p, e, t0)
    i, w, o = np.deg2rad([i, w, o])
    u = x * np.cos(w) - y * np.sin(w)
    v = x * np.sin(w) + y * np.cos(w)
    return axis * np.stack(
        [
            u * np.sin(o) + v * np.cos(o) * np.cos(i),
            u * np.cos(o) - v * np.sin(o) * np.cos(i),
            v * np.sin(i),
        ],
        axis=-1,
    )


def ltte(t, params=NSS):
    return orbit(np.asarray(t) + 54999.5, params)[..., 2] * LIGHT / params[-1]


def skyproject(d, params=NSS):
    return (vectors(d) * orbit(d.mjd.to_numpy(), params)[:, :2]).sum(axis=1)


def fitted(d, x0=NSS, extra=None, weights=None, details=False):
    X = plate(d)[:, :4]
    if extra is not None:
        X = np.column_stack([X, extra])
    w = np.ones(len(d)) if weights is None else np.sqrt(np.asarray(weights))
    x = X * w[:, None]
    y = d.al.to_numpy()
    t = d.mjd.to_numpy()
    u = vectors(d)
    par = d.par.to_numpy()
    H = np.eye(len(d)) - x @ np.linalg.pinv(x)

    def res(b):
        return H @ (w * (y - par * b[-1] - (u * orbit(t, b)[:, :2]).sum(axis=1)))

    result = least_squares(
        res,
        x0,
        x_scale="jac",
        bounds=(
            [400.0, 0.0, 57500.0, 0.0, 0.0, -np.inf, -np.inf, 0.1],
            [850.0, 0.89, 58900.0, 10.0, 180.0, np.inf, np.inf, 5.0],
        ),
        ftol=1e-11,
    )
    if not result.success:
        raise RuntimeError(result.message)
    if details:
        return result
    return result.x, float(rss(result.fun))
