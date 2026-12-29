"""Project fixed orbits onto independent line velocities, in m/s."""

import numpy as np
import pandas as pd
from orbit import (
    CUT,
    H23,
    K26,
    MJ,
    REF,
    YR,
    designs,
    fit,
    plate,
    relative,
    remove,
    rss,
    scale,
    unit,
)
from dynamics import integrate, star


def vr(t, model):
    b, c, mb, mc, m, px = model

    def comp(orb, mu):
        a, e, i, w, o, ta, T = orb
        M = 2 * np.pi * ((t - 59000) / 365.25 / T - ta)
        E = M.copy()
        for _ in range(10):
            E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        p, w = np.deg2rad([i, w])
        v = (
            2
            * np.pi
            * a
            * 4740.47
            * np.sin(p)
            / T
            * (np.sqrt(1 - e**2) * np.cos(E) * np.cos(w) - np.sin(E) * np.sin(w))
            / (1 - e * np.cos(E))
        )
        return -mu * v

    return np.column_stack(
        [comp(b, mb * MJ / (m + (mc + mb) * MJ)), comp(c, mc * MJ / (m + mc * MJ))]
    )


# ESA main two-body OrbitalAlternative. Epoch is J2017.5 plus 341.734 days.
ALT = (
    1.7026367153,
    0.5573250997,
    142.5147394,
    220.1312748,
    77.2527951,
    (51544.5 + 17.5 * YR + 341.7337217 - REF) / 5261.250324,
    5261.250324 / YR,
)


def nss(d):
    return (relative(d.mjd, *ALT) * unit(d)).sum(axis=1)


def nss_rv(t):
    # Star orbit. Assume negligible companion light. Spectroscopy resolves the node ambiguity.
    a, e, i, w, o, ta, T = ALT
    l = 2 * np.pi * ((t - REF) / YR / T - ta)
    E = l.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - l) / (1 - e * np.cos(E))
    u = np.deg2rad(w)
    return (
        2
        * np.pi
        * a
        / 24.5894581
        * 4740.47
        * np.sin(np.deg2rad(i))
        / T
        * (np.sqrt(1 - e**2) * np.cos(E) * np.cos(u) - np.sin(E) * np.sin(u))
        / (1 - e * np.cos(E))
    )


def nights(ledger, colour="all", sun=90, skip=False):
    z = ledger.loc[ledger.sun_alt <= sun].copy()
    cols = [c for c in z if c.startswith("v")]
    if colour == "blue":
        cols = cols[:12]
    if colour == "red":
        cols = cols[12:]
    z["speed"] = z[cols].median(axis=1)
    z["night"] = np.floor(z.mjd + 0.3).astype(int)
    n = z.groupby("night")[["speed", "mjd"]].median()
    n["count"] = z.groupby("night").size()
    n["scatter"] = z.groupby("night").speed.apply(scale)
    if skip:
        n = n[n.index != 58249]
    return n


def rvtest(n, p=None):
    t = n.mjd.to_numpy()
    y = n.speed.to_numpy()
    train = t < 58849
    pred = {}
    for name, model in [("Kral", K26), ("Hinkley", H23)]:
        q = vr(t, model)
        pred[name] = q.sum(axis=1)
        if name == "Kral":
            pred["B only"] = q[:, 0]
            pred["c only"] = q[:, 1]
            pred["constant"] = np.zeros(len(t))
            pred["reverse c"] = q[:, 0] - q[:, 1]
    pred["Gaia +"] = nss_rv(t)
    pred["Gaia -"] = -pred["Gaia +"]
    if p is not None:
        pred["joint sky"] = star(p, integrate(p, t))[:, 5, 0] * 4740.47
    a = pd.DataFrame(pred, index=n.index)
    # A 43 m/s floor, inflating further where intra-night scatter is larger.
    err = np.maximum(43.0, n.scatter.to_numpy())
    offset = np.average(
        y[train, None] - a.to_numpy()[train], axis=0, weights=1 / err[train] ** 2
    )
    a += offset
    rms = {}
    for name, j in [("training", train), ("late", ~train), ("2022", t > 59580)]:
        rms[name] = np.sqrt(((a.to_numpy()[j] - y[j, None]) ** 2).mean(axis=0))
    return a, pd.DataFrame(rms, index=a.columns)


def single(d, y, period, times=None, frame=False):
    # Profile an arbitrary projected ellipse at a fixed period.
    from scipy.optimize import least_squares

    dt = (d.mjd.to_numpy() - CUT) / YR
    u = unit(d)
    x = plate(d)

    def design(p):
        ecc, tau = p
        m = 2 * np.pi * (dt / period - tau)
        E = m.copy()
        for _ in range(14):
            E -= (E - ecc * np.sin(E) - m) / (1 - ecc * np.cos(E))
        a = np.column_stack((np.cos(E) - ecc, np.sqrt(1 - ecc * ecc) * np.sin(E)))
        return np.c_[x, (u[:, :, None] * a[:, None, :]).reshape(-1, 4)]

    def fun(p):
        return remove(design(p), y)

    trials = [
        least_squares(fun, [0.45, f], bounds=([0.0, -2], [0.88, 2]), ftol=1e-9)
        for f in np.arange(8) / 8
    ]
    best = min(trials, key=lambda r: r.cost)
    assert best.success
    X = design(best.x)
    mat = fit(X, y)[-4:].reshape(2, 2)
    s = np.linalg.svd(mat, compute_uv=False)
    out = np.array([np.sqrt(2 * best.cost / len(y)), *best.x, s[0]])
    if times is None and not frame:
        return out
    # Complete the two sky components of each orthogonal axis to 3D, up to node sign.
    px = fit(X, y)[4]
    a, V = np.linalg.eigh(s[0] ** 2 * np.eye(2) - mat.T @ mat)
    z = V[:, -1] * np.sqrt(a[-1]) / px
    if frame:
        return out, mat, z * px
    e, f = best.x
    M = 2 * np.pi * ((times - CUT) / YR / period - f)
    E = M.copy()
    for _ in range(14):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    v = (
        4740.47
        * 2
        * np.pi
        / period
        * (-z[0] * np.sin(E) + z[1] * np.sqrt(1 - e * e) * np.cos(E))
        / (1 - e * np.cos(E))
    )
    return out, v


def rivals(d, n):
    j = n.mjd.to_numpy() < 58849
    t = np.r_[n.mjd, 61632.0]
    y = n.speed.to_numpy()
    s = np.maximum(43.0, n.scatter.to_numpy())
    ans = []
    for period in [5.74, 6.28, 8.0, 10.0, 12.0, ALT[-1], 20.0, 30.5, 40.0]:
        o, v = single(d, d.al.to_numpy(), period, t)

        def resid(sign):
            r = y - sign * v[:-1]
            return r - np.average(r[j], weights=s[j] ** -2)

        sign = min([1, -1], key=lambda a: rss(resid(a)[j] / s[j]))
        r = resid(sign)
        fake = single(d, designs(d).sum(axis=1), period)
        ans.append(
            [
                period,
                *o,
                fake[0],
                np.sqrt(np.mean(r[~j] ** 2)),
                sign * (v[-1] - np.median(v[-9:-1])),
                rss(r[j] / s[j]),
            ]
        )
    return np.array(ans)


def joint_singles(
    d,
    n,
    baseline,
    periods=(5.74, 6.28, 8.0, 10.0, 12.0, ALT[-1], 20.0, 30.5, 40.0),
    reference=None,
):
    """Retrospective one-orbit competitors using the host alone. Both node choices."""
    from scipy.optimize import least_squares
    from scipy.spatial.transform import Rotation
    from dynamics import hip_times, HG_EPOCH, HIP_EPOCH

    y = d.al.to_numpy()
    x = plate(d)
    u = unit(d)
    early = d.mjd.to_numpy() < CUT
    pm, sigma = baseline
    X = np.vstack([x / 0.1, np.eye(5)[2:4] / sigma])
    pinv = np.linalg.pinv(X)
    loc = np.linalg.pinv(x[early])
    sep = HG_EPOCH - HIP_EPOCH
    dt = (51544.5 - CUT) / YR + HG_EPOCH - 2000
    gs, sp = len(y), len(n)
    if reference is None:
        reference = n
    oct22 = reference.mjd[reference.mjd > 59580].to_numpy()
    assert len(oct22) == 8
    t = (np.r_[d.mjd, hip_times(), n.mjd, oct22, 61632.0] - CUT) / YR
    err = np.maximum(n.scatter.to_numpy(), 43.0)
    obs = n.speed.to_numpy()

    def score(p, T, output=False):
        e, tau, axis, *rot = p
        frame = Rotation.from_rotvec(rot).as_matrix()[:, :2]
        M = 2 * np.pi * (t / T - tau)
        E = M.copy()
        for _ in range(14):
            E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        C, S = np.cos(E), np.sin(E)
        h = np.sqrt(1 - e**2)
        xy = axis * (np.column_stack((C - e, h * S)) @ frame[:2].T)
        along = (u * xy[:gs]).sum(axis=1)
        f = loc @ along[early]
        hip = xy[gs : gs + 66].reshape(2, 33, 2).mean(axis=1).diagonal()
        bias = (f[:2] + dt * f[2:4] - hip) / sep
        b = np.r_[(y - along) / 0.1, (pm - bias) / sigma]
        coeff = pinv @ b
        vel = (
            axis
            * 4740.47
            * 2
            * np.pi
            / T
            * (-S * frame[2, 0] + h * C * frame[2, 1])
            / (1 - e * C)
            / coeff[4]
        )
        vel = vel[-sp - 9 :]
        dv = obs - vel[:-9]
        z = np.r_[b - X @ coeff, (dv - np.average(dv, weights=err**-2)) / err]
        if output:
            return np.array(
                [
                    T,
                    rss(z),
                    rss(z[:gs]),
                    rss(z[gs : gs + 2]),
                    rss(z[gs + 2 :]),
                    e,
                    axis,
                    vel[-1] - np.median(vel[-9:-1]),
                ]
            )
        return z

    res = []
    for T in periods:
        out, mat, z = single(d, y, T, frame=True)
        trials = []
        for sign in [-1.0, 1.0]:
            r = np.vstack((mat, sign * z)) / out[3]
            frame = np.c_[r, np.cross(*r.T)]
            assert np.allclose(frame.T @ frame, np.eye(3), atol=1e-7)
            p = np.r_[out[1:], Rotation.from_matrix(frame).as_rotvec()]
            fit1 = least_squares(
                score,
                p,
                args=(T,),
                bounds=([0, -3, 0.01, -8, -8, -8], [0.88, 3, 20, 8, 8, 8]),
                max_nfev=300,
            )
            if fit1.success:
                trials.append(score(fit1.x, T, True))
        res.append(min(trials, key=lambda w: w[1]))
    return np.array(res)
