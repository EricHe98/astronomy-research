"""Per-sector pixel Fourier maps in the sky coordinates of the TESS cutout."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.linalg import qr
from scipy.optimize import minimize
from obtain import C, RA, DEC, group, path, digest, GROUPS

F = 7.00612
PER = 32.83016
T0 = 1340.66829
ARC = 21.0
CONTROL = np.array([0.549783, 0.63311, 1.099566, 1.26622, 0.762049, 1.24940])
NEAR = np.r_[np.linspace(5.51, 6.94, 70), np.linspace(7.07, 8.50, 70)]
Y, X = np.mgrid[-8:9, -8:9].reshape(2, -1)


def data(s):
    with fits.open(path(s)) as h:
        d = h[1].data
        f = d["FLUX"].reshape(len(d), -1)
        dt = h[1].header["TIMEDEL"]
        w = WCS(h[2].header)
        u, v = w.all_pix2world(X + 8, Y + 8, 0)
        xy = (
            np.stack([(u - RA) * np.cos(np.deg2rad(DEC)), v - DEC], axis=1) * 3600 / ARC
        )
        use = (
            (d["QUALITY"] == 0)
            & np.isfinite(d["TIME"])
            & (np.mean(np.isfinite(f), 1) > 0.9)
        )
        t = d["TIME"][use].astype(float)
        y = f[use].astype(float)
        return t, y, xy, dt, digest(h, s)


def prep(t, y, xy, pointing=True):
    med = np.nanmedian(y, 0)
    ok = np.isfinite(y).all(axis=0) & (med > 1.0)
    y = y[:, ok] - med[ok]
    m = np.where(ok, med, np.nanmedian(med[ok])).reshape(17, 17)
    # Fit pointing only on the outskirts to keep a central varying source.
    base = np.c_[np.ones(len(med)), xy]
    if pointing:
        dy, dx = np.gradient(m)
        base = np.c_[base, dx.ravel(), dy.ravel()]
    base = base[ok]
    sky = np.linalg.norm(xy[ok], axis=1) > 5.6
    coeff = y[:, sky] @ np.linalg.pinv(base[sky]).T
    y -= coeff @ base.T
    # Robust frame rejection for image jumps. No target brightness clipping.
    noise = np.median(abs(y[:, sky] - np.median(y[:, sky], axis=0)), axis=1)
    n0 = np.median(noise)
    sel = noise < n0 + 10 * 1.4826 * np.median(abs(noise - n0))
    return t[sel], y[sel], ok


def phase(t):
    return ((t - T0) / PER + 0.5) % 1 - 0.5


def maps(t, y, dt, fr, step):
    # Continuous linear baseline plus a separate intercept across gaps.
    knots = np.arange(t.min(), t.max(), step)
    B = np.maximum(0.0, 1 - abs(t[:, None] - np.r_[knots, knots[-1] + step]) / step)
    jumps = np.flatnonzero(np.diff(t) > 0.20)
    if jumps.size:
        B = np.c_[B, t[:, None] > t[jumps]]
    Q, R, _ = qr(B, mode="economic", pivoting=True)
    Q = Q[:, abs(np.diag(R)) > 1.0e-7]
    # Independent two-column fits, each conditional on the same nuisance design.
    a = 2 * np.pi * (t[:, None] - T0) * fr
    A = np.stack([np.cos(a), np.sin(a)], axis=2).reshape(len(a), -1)
    A -= Q @ (Q.T @ A)
    b = A.reshape(len(t), -1, 2)
    gram = np.einsum("nki,nkj->kij", b, b)
    yr = (A.T @ y).reshape(len(fr), 2, -1)
    return np.linalg.solve(gram, yr) / np.sinc(dt * fr)[:, None, None]


def summary(s, kind="controls"):
    t, y, xy, dt, sha = data(s)
    t, y, ok = prep(t, y, xy, pointing=kind != "plain")
    ph = abs(phase(t))
    if kind == "controls":
        # Local trough signature against the two neighbouring shoulders.
        fl = ph < 0.021
        side = (ph > 0.041) & (ph < 0.085)
        cyc = np.round((t - T0) / PER)
        depth = np.zeros((1, 2, y.shape[1]))
        use = False
        # For a position check use the last qualifying trough in a sector.
        # The amplitude comparison in waves.baseline uses every eligible trough.
        for c in np.unique(cyc):
            sel = cyc == c
            if (sel & fl).sum() >= 8 and (side & sel).sum() >= 16:
                depth[0, 0] = np.mean(y[sel & side], 0) - np.mean(y[sel & fl], 0)
                use = True
        m = np.concatenate(
            [
                maps(t, y, dt, CONTROL, 3.0),
                depth,
                maps(t, y, dt, np.array([0.73104]), 3.0),
            ]
        )
        n = len(t)
    else:
        if kind == "away":
            keep = ph > 0.10
            t, y = t[keep], y[keep]
        n = len(t)
        fr = (
            np.r_[F, 14.01223, NEAR, NEAR * 2]
            if kind == "fast"
            else np.array([F, 14.01223])
        )
        m = maps(t, y, dt, fr, 0.29)
        use = True
    out = np.zeros((*m.shape[:2], len(ok)), np.float32)
    out[:, :, ok] = m
    return dict(
        xy=xy,
        ok=ok,
        dt=dt,
        sha=sha,
        n=n,
        weight=n * dt,
        sector=s,
        season=group(s),
        m=out,
        use=use,
    )


def compute(S, kind):
    for s in S:
        p = C / f"{kind}-{s}.npz"
        if not p.exists():
            obs = summary(s, kind)
            np.savez_compressed(p, **obs)
            print(kind, s, obs["n"], obs["use"], flush=True)
    return [dict(np.load(C / f"{kind}-{s}.npz")) for s in S]


def grid(box=5.8, step=0.2):
    a = np.arange(-box, box + 0.001, step)
    return np.stack(np.meshgrid(a, a), -1).reshape(-1, 2)


def response(xy, points, width=0.8):
    # Unit-norm template. The coefficients have units of electrons per second.
    r2 = np.square(xy).sum(1) + np.square(points).sum(1)[:, None] - 2 * points @ xy.T
    b = np.exp(-r2 / (2 * width**2))
    b -= np.mean(b, axis=1, keepdims=True)
    return b / np.linalg.norm(b, axis=1, keepdims=True)


def project_maps(obs, points, ix, weight=None, width=0.8):
    # Coherent by season. The phase is free between seasons.
    a = []
    for o in obs:
        k = o["ok"]
        r = response(o["xy"][k], points, width)
        m = o["m"][ix][:, :, k]
        a.append((m.reshape(-1, k.sum()) @ r.T).reshape(len(ix), 2, -1))
    if weight is None:
        weight = np.array([o["weight"] for o in obs])
    return np.average(a, axis=0, weights=weight)


def find(obs, ix, width=0.8, box=5.8):
    def value(p):
        return np.sum(project_maps(obs, p, ix, width=width) ** 2, axis=(0, 1))

    g = grid(box)
    seed = g[np.argmax(value(g))].clip(-box, box)
    fit = minimize(
        lambda p: -value(p[None, :])[0],
        seed,
        bounds=[(-box, box)] * 2,
        method="Nelder-Mead",
        options=dict(
            xatol=1e-5,
            fatol=1e-12,
            initial_simplex=seed + np.array([[0.0, 0.0], [0.05, 0.0], [0.0, 0.05]]),
        ),
    )
    assert fit.success
    return fit.x * ARC, (-fit.fun) ** 0.5


if __name__ == "__main__":
    obs = compute(GROUPS[0] + GROUPS[1], "controls")
    for k in [[0, 2], [2], [1, 3], [3], [4], [5], [6]]:
        for z in [[0, 1], [0], [1]]:
            part = [o for o in obs if o["season"] in z and (k != [6] or o["use"])]
            print(k, z, len(part), find(part, k))
