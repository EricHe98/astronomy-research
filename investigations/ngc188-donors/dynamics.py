"""Dynamics and retrospective tests. Units are d, mas, km/s and solar masses."""

import itertools

import numpy as np
from scipy.optimize import least_squares
from sky import D, basis, setup, speed
from velocities import seed, velocity

EPOCH = 57936.875


def masses(p, e, amp, c, m1):
    f = 1.036149e-7 * p * np.abs(amp) ** 3 * (1 - e * e) ** 1.5
    y = f / np.maximum(1.0 - np.asarray(c) ** 2, 1e-18) ** 1.5
    # Positive Newton root, upper initialization. A face-on solution has
    # no finite dynamical mass for a nonzero velocity amplitude.
    m = y + 2 * m1
    for _ in range(22):
        m = m - (m**3 / (m1 + m) ** 2 - y) * (m1 + m) ** 3 / (m * m * (3 * m1 + m))
    return f, np.where(abs(np.asarray(c)) >= 1, np.inf, m)


def catalog(row):
    a = row["nss"]
    z = seed([a["period"], a["eccentricity"], a["arg_periastron"], EPOCH + a["t_periastron"]])
    c = np.cos(np.deg2rad(a["inclination"]))
    K = speed(z[None, :], a["semi_major_axis"], c)[0]
    return z, c, K


def yearmean(t, x, offset=53000):
    u = np.floor((t - offset) / 365.25)
    return np.array([np.mean(x[u == j]) for j in np.unique(u)])


def check(row, offset=53000):
    # Published Gaia orbit with no tuning on RV, sign chosen after projection.
    z, c, K = catalog(row)
    t, v = np.array(row["vel"]).T
    w = velocity(t, z)
    y = v - v.mean()
    w -= w.mean()
    amp = y @ w / (w @ w)
    r0 = np.std(y)
    rp, rm = [np.std(y - ss * K * w) for ss in (1.0, -1.0)]
    # One vote per year. Shuffle whole season means. Absolute projection
    # incorporates both mirror orbits and is monotone in fixed-gain improvement.
    m, b = yearmean(t, y, offset), yearmean(t, w, offset)
    m -= m.mean()
    b -= b.mean()
    if len(m) <= 8:
        sim = np.array(list(itertools.permutations(m)))
    else:
        sim = np.random.default_rng(71023).permuted(np.tile(m, (65535, 1)), axis=1)
        sim = np.vstack([m, sim])
    count = np.sum(abs(sim @ b) >= abs(m @ b) - 1e-9)
    # Independent search in WIYN, sinusoid + intercept, same frequency window.
    p = 1 / np.linspace(1 / 3000, 1 / 200, 10000)
    phase = 2 * np.pi * t / p[:, None]
    X = np.stack([np.cos(phase), np.sin(phase)], axis=2)
    X -= X.mean(1, keepdims=True)
    Q = np.linalg.qr(X)[0]
    gain = np.sum((Q.transpose(0, 2, 1) @ y) ** 2, axis=1)
    j = np.argmax(gain)
    direct = []
    for mask in (t < 54000, t >= 54000):
        if mask.sum() < 3:
            continue
        a = w[mask] - w[mask].mean()
        direct.append((int(mask.sum()), float(y[mask] @ a / (a @ a))))
    return np.array(
        [K, amp, r0, rp, rm, len(m), count, len(sim), p[j], gain[j] / (y @ y), m @ b / (b @ b)]
    ), direct


def rotation_check(row):
    """Local retrospective alias, not a second blind search."""
    from scipy.optimize import minimize_scalar

    t, y = np.asarray(row["vel"]).T
    def loss(period):
        a = 2*np.pi*t/period
        X = np.c_[np.ones_like(t),np.sin(a),np.cos(a)]
        return np.var(y-X@np.linalg.lstsq(X,y,rcond=None)[0])/np.var(y)
    sol = minimize_scalar(loss, bounds=(0.65636,0.65644), method="bounded", options={"xatol":1e-12})
    assert sol.success
    return sol.x, 1-sol.fun, joint(row, rotation=sol.x)[0][6]


def joint(row, drop=None, robust=False, m2=None, start=None, control_floor=3.5, rotation=None):
    # Sky and RV share Kepler shape. Solve the position, motion, parallax
    # and both components of the sky scale linearly at each trial. RV scale
    # and even its sign remain free, unless evaluating a specific mass.
    x = np.array(row["al"])
    if "nss" in row:
        z, c, _ = catalog(row)
    else:
        from sky import solve
        from velocities import spec

        z = spec(row)[0][:4]
        c = solve(x, z[None, :])[1][0]
    t, v = np.array(row["vel"]).T
    if drop is not None:
        cut = np.floor((t - 53000) / 365.25) != drop
        t, v = t[cut], v[cut]
    s = max(row["precision"], control_floor) if "control" in row else row["precision"]
    tx, _, _, sx, q, r = setup(x)
    sig = np.sign((v - v.mean()) @ velocity(t, z))

    def both(b, info=False):
        u = b[:4].copy()
        e = np.hypot(*u[2:])
        if e > 0.94:
            u[2:] *= 0.94 / e
        cc = b[4]
        mat = basis(x, u)
        A = mat[:, :2] + cc * mat[:, 2:]
        B = A - q @ (q.T @ A)
        w = np.linalg.lstsq(B, r, rcond=None)[0]
        if m2 is None:
            K = b[6]
        else:
            m1 = row["primary"][0]
            K = (
                sig
                * np.sqrt((1 - cc * cc) / (1 - min(e, 0.94) ** 2))
                * m2
                / np.cbrt((m1 + m2) ** 2 * 1.036149e-7 * u[0])
            )
        if info:
            return np.linalg.norm(w), K
        rv_resid = v - b[5] - K * velocity(t, u)
        if rotation is not None:
            ang = 2*np.pi*t/rotation
            rot = np.c_[np.sin(ang), np.cos(ang)]
            rv_resid -= rot @ np.linalg.lstsq(rot, rv_resid, rcond=None)[0]
        return np.r_[r - B @ w, rv_resid / s, 1000 * max(0.0, e - 0.94)]

    w = velocity(t, z)
    gamma, A = np.linalg.lstsq(np.c_[np.ones_like(t), w], v, rcond=None)[0]
    init = np.r_[z, c, gamma, A]
    n = 7 if m2 is None else 6
    l = least_squares(
        both,
        (init if start is None else start)[:n],
        loss="soft_l1" if robust else "linear",
        f_scale=2.0,
        bounds=(
            np.r_[z[0] * 0.88, z[1] - 1.5, -0.95, -0.95, -1.0, -120.0, -100.0][:n],
            np.r_[z[0] * 1.12, z[1] + 1.5, 0.95, 0.95, 1.0, 20.0, 100.0][:n],
        ),
        x_scale="jac",
        ftol=1e-11,
    )
    assert l.success
    b = l.x
    a, K = both(b, True)
    u = l.fun[:-1]
    pi = np.hypot(*b[2:4])
    m = masses(b[0], pi, K, b[4], row["primary"][0])[1]
    info = np.array(
        [
            b[0],
            pi,
            np.rad2deg(np.arccos(b[4])),
            a,
            K,
            b[5],
            m,
            speed(b[None, :4], a, b[4])[0],
            u[: len(x)] @ u[: len(x)],
            u[len(x) :] @ u[len(x) :],
        ]
    )
    if m2 is not None:
        return info, b, None
    J = l.jac[:-1]
    H = np.linalg.inv(J.T @ J)
    C = H.copy()
    for sl, grp in [
        (slice(0, len(x)), np.floor((tx - 55197.5) / 182.625)),
        (slice(len(x), None), np.floor((t - 53000) / 365.25)),
    ]:
        g = np.unique(grp)
        S = np.stack([J[sl][grp == i].T @ u[sl][grp == i] for i in g])
        C += H @ S.T @ S @ H * len(g) / (len(g) - 1)
    return info, b, C


def estimates(row):
    info, b, C = joint(row)
    a = b + np.random.default_rng(7314).standard_normal((32768, 7)) @ np.linalg.cholesky(C).T
    p, e, amp, c = a[:, 0], np.hypot(a[:, 2], a[:, 3]), a[:, 6], a[:, 4]
    use = (e < 0.94) & (abs(c) < 1) & (p > 0)
    m = masses(p[use], e[use], amp[use], c[use], row["primary"][0])[1]
    return info, np.sqrt(C.diagonal()), np.percentile(m, [16, 50, 84]), a[use]


def future(b, draws):
    # At the same dates a year apart. Propagate the covariance of the
    # signed prediction, including the common velocity offset.
    from datetime import date

    dates = np.array([(date(y, 3, 15) - date(2000, 1, 1)).days + 51544.5 for y in (2027, 2028)])
    z = np.vstack([b, draws])
    v = velocity(dates, z) * z[:, 6, None] + z[:, 5, None]
    m = np.c_[v, v[:, 1] - v[:, 0]]
    return np.vstack([m[0], np.percentile(m[1:], [2.5, 97.5], axis=0)])


def rvs_test(row, z, K, period=182.625):
    if len(row["rvs"]) < 2:
        return None
    t, y, s = np.array(row["rvs"]).T
    w = 1 / s**2
    forecast = K * velocity(t, z)
    f = forecast - np.average(forecast, weights=w)
    u = y - np.average(y, weights=w)
    denom = f @ (w * f)
    mult = u @ (w * f) / denom
    r = u - mult * f
    score = u @ (w * u) - (u - f) @ (w * (u - f))
    groups = np.floor((t - 55197.5) / period)
    a = np.unique(groups)
    blocks = np.array([np.sum((f * r * w)[groups == i]) for i in a])
    se = (
        np.inf
        if len(t) <= 2 or len(a) < 2
        else max(
            np.linalg.norm(blocks) * np.sqrt(len(a) / (len(a) - 1)) / denom,
            np.sqrt(max(1.0, r @ (w * r) / (len(t) - 2)) / denom),
        )
    )
    return np.array(
        [len(t), len(a), np.median(s), score, mult, se, u @ (w * u), (u - f) @ (w * (u - f))]
    )


def same_scale(row, rotation=None, dist=D):
    """One physical orbit on both axes for WOCS 4535, assuming negligible secondary light."""
    _, b, _ = joint(row, rotation=rotation)
    x = np.array(row["al"])
    t, y = np.array(row["vel"]).T
    _, _, _, _, q, r = setup(x)
    sign = np.sign(b[6])
    if rotation is not None:
        phi = 2*np.pi*t/rotation
        rot = np.c_[np.sin(phi), np.cos(phi)]

    def project(u):
        mat = basis(x, u[:4])
        A = mat[:, :2] + u[4] * mat[:, 2:]
        return A - q @ (q.T @ A)

    def residual(u, report=False):
        # The independent sky orbit partitions the relative signal between
        # line motion and rotation. Retain both sky components as variables.
        w = u[6:]
        K = sign * speed(u[None, :4], np.linalg.norm(w), u[4], d=dist)[0]
        dv = y - u[5] - K*velocity(t, u[:4])
        if rotation is not None:
            dv -= rot @ np.linalg.lstsq(rot, dv, rcond=None)[0]
        if report:
            m = masses(u[0], np.hypot(*u[2:4]), K, u[4], row['primary'][0])[1]
            return K, m
        return np.r_[r - project(u)@w, dv/3.5]

    w = np.linalg.lstsq(project(b), r, rcond=None)[0]
    fit = least_squares(residual, np.r_[b[:6], w], x_scale="jac", ftol=1e-10)
    assert fit.success and abs(fit.x[4]) < 1 and np.hypot(*fit.x[2:4]) < 0.94
    return np.r_[fit.x[0], *residual(fit.x, True), fit.fun@fit.fun]
