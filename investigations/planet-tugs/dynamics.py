"""Independent astrometry fit. Cartesian state at MJD 59000 in au and Julian years."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import pandas as pd
from orbit import CUT, K26, MJ, REF, ROOT, YR, fit, plate, remove, rss, unit

GM = (0.01720209895 * YR) ** 2
I = np.eye(3)


def initial(model=K26):
    b, c, mb, mc, m, px = model

    def state(elements):
        a, e, inc, w, o, tau, period = elements
        M = -2 * np.pi * tau
        E = M
        for _ in range(12):
            E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        i, w, o = np.radians([inc, w, o])
        rot = np.array(
            [
                [np.sin(o), np.cos(o) * np.cos(i)],
                [np.cos(o), -np.sin(o) * np.cos(i)],
                [0, np.sin(i)],
            ]
        ) @ np.array([[np.cos(w), -np.sin(w)], [np.sin(w), np.cos(w)]])
        r = a * rot @ np.array([np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)])
        v = (
            2
            * np.pi
            * a
            / (period * (1 - e * np.cos(E)))
            * rot
            @ np.array([-np.sin(E), np.sqrt(1 - e * e) * np.cos(E)])
        )
        return np.r_[r, v]

    C = state(c)
    B = state(b) + mc * MJ / (m + mc * MJ) * C
    return np.r_[B[:3], C[:3], B[3:], C[3:], m, mb, mc, px]


def integrate(p, t, rtol=2.0e-10):
    """Propagate star-relative coordinates and their first derivatives, including mass effects."""
    m, b, c = p[12:15] * [1, MJ, MJ]

    def rhs(_, z):
        w = z.reshape(12, 16)
        u, v = w[:3, 0], w[3:6, 0]

        def field(r):
            q = r @ r
            h = GM / q**1.5
            return h * r, h * (I - 3 * np.outer(r, r) / q)

        U, A = field(u)
        V, D = field(v)
        W, H = field(v - u)
        a = np.empty((6, 16))
        a[:3, 0] = -(m + b) * U + c * (W - V)
        a[3:, 0] = -(m + c) * V - b * (W + U)
        a[:3, 1:] = (-(m + b) * A - c * H) @ w[:3, 1:] + c * (H - D) @ w[3:6, 1:]
        a[3:, 1:] = b * (H - A) @ w[:3, 1:] + (-(m + c) * D - b * H) @ w[3:6, 1:]
        a[:3, 13:] += np.column_stack((-U, -MJ * U, MJ * (W - V)))
        a[3:, 13:] += np.column_stack((-V, -MJ * (W + U), -MJ * V))
        return np.concatenate((w[6:], a)).ravel()

    t = (np.asarray(t) - REF) / YR
    z0 = np.column_stack((p[:12], np.eye(12, 15))).ravel()
    arr = np.empty((len(t), 12, 16))
    for direction in [-1, 1]:
        ix = direction * t > 0
        if not ix.any():
            continue
        lim = direction * np.max(np.abs(t[ix]))
        r = solve_ivp(
            rhs,
            (0, lim),
            z0,
            method="DOP853",
            atol=rtol / 100,
            rtol=rtol,
            dense_output=True,
        )
        if not r.success:
            raise RuntimeError(r.message)
        arr[ix] = r.sol(t[ix]).T.reshape(-1, 12, 16)
    arr[t == 0] = z0.reshape(12, 16)
    return arr


def star(p, w):
    # Barycentric displacement and velocity of the host.
    m, mb, mc = p[12:15] * [1, MJ, MJ]
    total = m + mb + mc
    b = w[:, [0, 1, 2, 6, 7, 8]]
    c = w[:, [3, 4, 5, 9, 10, 11]]
    state = -(mb * b + mc * c) / total
    state[:, :, 13] -= state[:, :, 0] / total
    state[:, :, 14] -= MJ * (state[:, :, 0] + b[:, :, 0]) / total
    state[:, :, 15] -= MJ * (state[:, :, 0] + c[:, :, 0]) / total
    return state


def images(drop=False):
    a = pd.read_csv(ROOT / "gravity.csv")
    if drop:
        a = a[~a.mjd.between(59454, 59455)]
    return a.reset_index(drop=True)


HG_EPOCH = np.array([2016.2, 2016.7])
HIP_EPOCH = np.array([1991.2, 1991.3])
HG_PM = np.array([94.225, 0.146])


def hip_times():
    # Uniform 3.2 yr average about each catalogue coordinate epoch.
    return (
        51544.5 + YR * (HIP_EPOCH[:, None] - 2000 + np.linspace(-1.6, 1.6, 33)).ravel()
    )


def offset(p, d, w):
    # c and B alter both the EDR3 and Hipparcos positions. Estimate the
    # EDR3 displacement using the actual early scan geometry.
    z = star(p, w)[:, :2]
    early = d.mjd.to_numpy() < CUT
    u = unit(d)
    f = fit(plate(d)[early], np.einsum("ij,ijk->ik", u, z[: len(d)])[early])
    dt = (51544.5 - CUT) / YR + HG_EPOCH - 2000
    start = np.stack(
        [
            z[len(d) : len(d) + 33, 0].mean(axis=0),
            z[len(d) + 33 : len(d) + 66, 1].mean(axis=0),
        ]
    )
    diff = (f[:2] + dt[:, None] * f[2:4] - start) / (HG_EPOCH - HIP_EPOCH)[:, None]
    return np.column_stack((p[15] * diff, diff[:, 0]))


def long_motion(p, d):
    t = np.r_[d.mjd, hip_times()]
    w = integrate(p, t)
    y = star(p, w[: len(d)])[:, :2, 0]
    b = fit(
        plate(d)[:, :4],
        d.al.to_numpy() - p[15] * (d.par.to_numpy() + np.sum(y * unit(d), axis=1)),
    )
    return b[2:] + offset(p, d, w)[:, 0]


def orbit_fit(
    d=None,
    model=K26,
    drop=False,
    err=0.10,
    extra=0.05,
    start=None,
    fixed=None,
    starmass=1.29,
    verbose=False,
    exclude=None,
    system=0.0,
    baseline=None,
    rv=None,
    colour=False,
):
    """Profile sky origin and proper motion. Hold scale and masses fixed for image-only geometry."""
    pic = images(drop)
    seasons = np.floor((pic.mjd.to_numpy() - 51544.0) / YR + 2000).astype(int)
    if exclude is not None:
        pic = pic[seasons != exclude].reset_index(drop=True)
        seasons = seasons[seasons != exclude]
    gtime = [] if d is None else d.mjd
    t = np.r_[pic.mjd, gtime]
    q = len(pic)
    if baseline is not None:
        t = np.r_[t, hip_times()]
    if rv is not None:
        t = np.r_[t, rv.mjd]
    inds = (pic.body == "c").to_numpy().astype(int) * 3
    obs = pic[["east", "north"]].to_numpy()
    cov = np.zeros((q, 2, 2))
    cov[:, 0, 0] = pic.err_e**2 + extra**2
    cov[:, 1, 1] = pic.err_n**2 + extra**2
    cov[:, 0, 1] = cov[:, 1, 0] = pic.err_e * pic.err_n * pic["corr"]
    from scipy.linalg import block_diag

    # Shared east/north zero point for the interferometer in each year.
    corr = np.kron(np.equal.outer(seasons, seasons), np.eye(2))
    W = np.linalg.inv(np.linalg.cholesky(block_diag(*cov) + system**2 * corr))
    if d is not None:
        x = plate(d)[:, :4]
        if colour:
            x = np.column_stack((x, d.color))
        u = unit(d)
        pp = d.par.to_numpy()
        y = d.al.to_numpy()
    p0 = initial(model) if start is None else np.copy(start)
    fixed = {} if fixed is None else fixed
    for j, v in fixed.items():
        p0[j] = v
    free = [j for j in range(12 if d is None else 16) if j not in fixed]

    def unpack(v):
        p = p0.copy()
        p[free] = v
        return p

    cache = [None, None]

    def score(v):
        if np.array_equal(v, cache[0]):
            return cache[1]
        p = unpack(v)
        w = integrate(p, t)
        pred = w[np.arange(q)[:, None], inds[:, None] + np.arange(2)]
        res = p[15] * pred
        res[:, :, 0] -= obs
        z = W @ np.concatenate((res, pred[:, :, :1]), axis=2).reshape(q * 2, 17)
        if d is not None:
            s = star(p, w[q : q + len(d)])[:, :2, :]
            al = np.einsum("ij,ijk->ik", u, s)
            al[:, 0] += pp
            sky = np.column_stack((p[15] * al, al[:, 0]))
            sky[:, 0] -= y
            prior = np.zeros((1, 17))
            prior[0, [0, 13]] = [(p[12] - starmass) / 0.1, 10.0]
            X = x / err
            sky = sky / err
            if baseline is not None:
                pm, sig = baseline
                dr = offset(p, d, w[q:])
                dr[:, 0] -= pm
                X = np.vstack((X, np.eye(x.shape[1])[2:4] / sig))
                sky = np.vstack((sky, dr / sig))
            z = np.vstack((z, remove(X, sky), prior))
            if rv is not None:
                rvcols = np.column_stack(
                    (4740.47 * star(p, w[-len(rv) :])[:, 5, :], np.zeros(len(rv)))
                )
                rvcols[:, 0] -= rv.speed.to_numpy()
                sig = rv.error.to_numpy()[:, None]
                z = np.vstack((z, remove(1 / sig, rvcols / sig)))
        cache[:] = [v.copy(), z]
        return z

    lo = np.r_[np.full(12, -np.inf), 0.85, 0.0, 0.0, 21.0]
    hi = np.r_[np.full(12, np.inf), 1.75, 65.0, 40.0, 29.0]
    r = least_squares(
        lambda v: score(v)[:, 0],
        p0[free],
        jac=lambda v: score(v)[:, np.array(free) + 1],
        bounds=(lo[free], hi[free]),
        x_scale="jac",
        ftol=2e-10,
        xtol=1e-10,
        max_nfev=180,
    )
    if not r.success:
        raise RuntimeError(r.message)
    p = unpack(r.x)
    if verbose:
        print(
            "fit",
            r.nfev,
            r.fun @ r.fun,
            rss(r.fun[: q * 2]),
            p[12:],
            np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac)))[-4:],
        )
    return p, r


def elements(p):
    m, mb, mc = p[12:15] * [1, MJ, MJ]
    c = np.r_[p[3:6], p[9:12]]
    b = np.r_[p[:3], p[6:9]] - mc / (m + mc) * c

    def orbit(x, mu):
        r, v = x[:3], x[3:]
        h = np.cross(r, v)
        a = 1 / (2 / np.linalg.norm(r) - v @ v / mu)
        return np.array(
            [
                a,
                np.sqrt(1 - h @ h / (mu * a)),
                np.degrees(np.arccos(-h[2] / np.linalg.norm(h))),
                2 * np.pi * np.sqrt(a**3 / mu) if a > 0 else np.nan,
            ]
        )

    return orbit(b, GM * (m + mb + mc)), orbit(c, GM * (m + mc))
