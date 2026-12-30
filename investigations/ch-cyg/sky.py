import numpy as np
from velocities import LONG, CIRC, SHORT, wave


def relative(t, model, inc, node):
    period, T, K, e, w = model
    M = 2 * np.pi * (np.asarray(t) - T) / period
    E = M.copy()
    for _ in range(8):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    w, i, O = np.deg2rad([w, inc, node])
    X = x * np.cos(w) - y * np.sin(w)
    Y = (x * np.sin(w) + y * np.cos(w)) * np.cos(i)
    return X * np.sin(O) + Y * np.cos(O), X * np.cos(O) - Y * np.sin(O)


import pandas as pd
from velocities import remove, season


def read():
    d = pd.read_csv("visits.csv", dtype={"transit_id": str})
    return d[d.n >= 3].copy().reset_index(drop=True)


def proj(d):
    a = np.deg2rad(d.theta.to_numpy())
    return np.column_stack([np.sin(a), np.cos(a)])


def plate(d):
    p = proj(d)
    yr = (d.t.to_numpy()[:, None] - 57754.5) / 365.25
    return np.column_stack((p, p * yr, d.par.values, p * yr**2))


def reflex(t, m):
    inc, node = (138, 347) if m[3] == 0 else (146, 337)
    axis = (
        m[2]
        * m[0]
        * 86400
        * np.sqrt(1 - m[3] ** 2)
        / (2 * np.pi * 149597870.7 * np.sin(np.deg2rad(inc)))
    )
    return -axis * np.column_stack(relative(t, m, inc, node))


def track(d, m):
    return np.sum(proj(d) * reflex(d.t.values, m), axis=1)


def testsky(d, A, m, floor=0.7):
    w = 1 / np.hypot(floor, d.err.to_numpy())
    y = d.al.to_numpy() * w
    H = A * w[:, None]
    q = track(d, m) * w
    J = H.copy()
    J[:, 4] += q

    def fit(V):
        b = np.linalg.lstsq(V, y, rcond=None)[0]
        r = y - V @ b
        return r @ r, b

    c0, b0 = fit(H)
    c1, b1 = fit(J)
    c2, b2 = fit(np.column_stack((H, q)))
    return np.array([len(y), c0, c1, c2, b0[4], b1[4], b2[-1] / b2[4]])


from scipy.linalg import solve_triangular, cholesky
from scipy.optimize import minimize


def decor(d, params):
    jitter, amp, tau = params
    p = proj(d)
    t = d.t.to_numpy()
    C = amp**2 * np.exp(-abs(t[:, None] - t) / tau) * (p @ p.T)
    C += np.diag(d.err.to_numpy() ** 2 + jitter**2)
    return cholesky(C, lower=True)


def fit(d, H, m, scale, L, extra=False):
    # Fit parallax jointly with reflex. Signed free alpha is in parallax units.
    B = H.copy()
    q = track(d, m)
    if scale is None:
        B = np.column_stack((B, q))
    else:
        B[:, 4] += q * scale
    y = solve_triangular(L, d.al.to_numpy(), lower=True)
    Z = solve_triangular(L, B, lower=True)
    b = np.linalg.lstsq(Z, y, rcond=None)[0]
    r = y - Z @ b
    if extra:
        return b, r, np.linalg.inv(Z.T @ Z)
    return r @ r


def profile(d, H, m, scale):
    def opt(z, detail=False):
        L = decor(d, np.exp(z))
        cost = fit(d, H, m, scale, L)
        val = cost + 2 * np.log(np.diag(L)).sum()
        if detail:
            return val, L, cost
        return val

    z = minimize(
        opt,
        np.log([0.22, 0.62, 60]),
        method="L-BFGS-B",
        bounds=np.log([[0.01, 3], [0.01, 4], [0.5, 1500]]),
    )
    val, L, cost = opt(z.x, True)
    b, r, V = fit(d, H, m, scale, L, True)
    if scale is None:
        sf = b[-1] / b[4]
        se = np.sqrt(V[-1, -1] + sf**2 * V[4, 4] - 2 * sf * V[-1, 4]) / b[4]
    else:
        sf, se = scale, 0
    return np.r_[val, cost, np.exp(z.x), b[4], sf, se], L


def outer(d):
    # Primary moves opposite to the relative white dwarf, PA 24 degrees at HJD 2453302.
    return np.sum(proj(d) * reflex_long(d.t.values), axis=1)


def reflex_long(t):
    axis = (
        LONG[2]
        * LONG[0]
        * 86400
        * np.sqrt(1 - LONG[3] ** 2)
        / (2 * np.pi * 149597870.7)
    )
    return -axis * np.column_stack(relative(t, LONG, 90, 24))


def plates(d):
    p = proj(d)
    a = plate(d)
    h = a[:, :5].copy()
    h[:, 4] += outer(d)
    u = ((d.t.to_numpy() - 57754.5) / 365.25)[:, None]
    light = (10 ** (0.4 * (d.g_mag.values - d.g_mag.mean())) - 1)[:, None]
    both = np.column_stack((a, d.color.to_numpy(), light * p))
    return {
        "accel": a,
        "cubic": np.column_stack((a, p * u**3)),
        "color and light": both,
        "long": h,
        "out free": np.column_stack(
            (
                a[:, :5],
                np.column_stack(relative(d.t.values, LONG, 0, 0))[:, 0:1] * p,
                np.column_stack(relative(d.t.values, LONG, 0, 0))[:, 1:2] * p,
            )
        ),
    }


def fields(d):
    f = np.array([1.0 - 2.0 * ((int(s) >> 15) & 1) for s in d.transit_id])
    yr = (d.t.to_numpy() - 57936) / 365.25
    return np.column_stack((d.color, np.ones(len(d)), *[f * yr**k for k in range(5)]))


def standard():
    d = pd.read_csv("standard.csv", dtype={"transit_id": str})
    d = d[d.n >= 3]
    p = proj(d)
    t = d.t.values
    # Knigge et al. Table 1. Phase zero at inferior conjunction, RV increasing through gamma.
    m = [227.5494, 55370.60, 24.21, 0, -90]
    q = np.sum(p * np.column_stack(relative(t, m, 66, 357.1)), axis=1)
    for extra in ([], [fields(d)]):
        H = np.column_stack((plate(d)[:, :5], *extra))
        X = np.column_stack((H, q))
        w = 1 / np.hypot(d.err.to_numpy(), 0.12)
        b = np.linalg.lstsq(w[:, None] * X, w * d.al.values, rcond=None)[0]
        print(
            "T CrB",
            len(d),
            len(b),
            b[4],
            b[-1],
            np.std(d.al.values - X @ b),
            np.std(remove(H, d.al.values)),
        )
    return b[-1]
