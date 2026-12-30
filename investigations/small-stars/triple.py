"""Retrospective three-star fits to the continuum-divided detector pixels."""

import numpy as np
from extract import small, library
from lines import TARGET
from orbit import projected
from obtain import stars
from functools import lru_cache

target = small
CONFIG = ((6600, 4.0, 20), (4200, 4.5, 14), (5800, 4.5, 14))


@lru_cache(48)
def grid(j, params):
    x = target()[1][:, j, 0]
    g = np.arange(np.floor(x.min()) - 235, np.ceil(x.max()) + 236)
    t = library(g, *params)
    return g[0], t, np.gradient(t)


def cache(config=CONFIG):
    m, p = target()
    data = []
    for night in p:
        for j, (x, y, w) in enumerate(night):
            ok = w > 0
            if ok.sum() < 50:
                data.append(None)
                continue
            base = [grid(j, q) for q in config]
            offset = base[0][0]
            X = x[ok] - offset
            t, dt = np.array([a[1] for a in base]), np.array([a[2] for a in base])
            data.append((X, y[ok], np.sqrt(w[ok]), t, dt))
    return data


def solve(data, design, start, keep=None, niter=10):
    # Design maps system parameters to three independent velocities per epoch.
    a = start.copy()
    if keep is None:
        keep = np.ones((len(design), 3), bool)
    idx = np.flatnonzero(keep.ravel())
    for it in range(niter):
        vel = design @ a
        chi = np.zeros_like(keep, float)
        H = np.zeros((len(keep), 3, 3, 3))
        h = np.zeros((len(keep), 3, 3))
        scale = np.zeros((len(keep), 3, 4))
        for l in idx:
            if data[l] is None:
                continue
            i, j = divmod(l, 3)
            x, y, s, t, dt = data[l]
            # Uniform 1 km/s grid interpolated with a differentiable cubic.
            xx = x - vel[i, :, None]
            k = xx.astype(int)
            f = xx - k
            r = np.arange(3)[:, None]
            v = t[r, k]
            d = dt[r, k]
            b = t[r, k + 1] - v
            b1 = b - d
            b2 = dt[r, k + 1] - d
            c = 3 * b1 - b2
            e = b2 - 2 * b1
            z = v + f * (d + f * (c + f * e))
            dz = -(d + f * (2 * c + 3 * f * e))
            X = np.vstack((z * s, s))
            inv = np.linalg.pinv(X @ X.T, rcond=1e-9)
            w = inv @ (X @ (s * y))
            res = y * s - w @ X
            D = dz * (s * w[:3, None])
            D -= ((D @ X.T) @ inv) @ X
            scale[i, j] = w
            chi[i, j] = res @ res
            H[i, j] = D @ D.T
            h[i, j] = D @ res
        P = design.transpose(0, 2, 1)
        normal = (P @ H.sum(1) @ design).sum(0)
        cov = np.linalg.pinv(normal, rcond=1e-9)
        step = cov @ np.einsum("nij,nj->i", P, h.sum(1))
        if np.max(abs(step)) < 0.0001 or it == niter - 1:
            break
        a += step * min(1.0, 3 / np.max(abs(step)))
    return a, chi, scale, cov, vel, H, h


def matrix():
    m = target()[0]
    u = projected(m[:, 0], stars().loc[TARGET])
    P = np.zeros((len(u), 3, 5))
    P[:, :, :3] = np.eye(3)
    P[:, 0, 3] = u
    P[:, 1, 4] = -u
    return P


START = np.array([-12.0, -12.0, -10.0, 49.0, 113.0])


def show(q):
    a, ci, sc, cov, v, *_ = q
    print(
        "%.2f" % ci.sum(),
        a.round(3),
        np.sqrt(cov.diagonal()).round(3),
        np.median(sc[ci > 0], axis=0).round(3),
        flush=True,
    )


def summarize():
    d = cache()
    P = matrix()
    m, _ = target()
    u = P[:, 0, 3]
    allq = solve(d, P, START)
    a = allq[0]
    show(allq)

    def run(keeps):
        return np.array([solve(d, P, a, mask)[0] for mask in keeps])

    def report(x):
        print(np.round(x, 3))
        print("jackknife", np.round(x.std(0) * np.sqrt(len(x) - 1), 3))

    plates = np.unique(m[:, 2])
    print("Omit plate")
    report(run([np.repeat((m[:, 2] != p)[:, None], 3, 1) for p in plates]))
    print("One detector")
    chip = run([np.tile(np.arange(3) == j, (len(m), 1)) for j in range(3)])
    print(chip.round(3))
    print("velocity zero and phase stresses")
    phase = np.cos(
        2
        * np.pi
        * (m[:, 0] - 2454833 - stars().loc[TARGET].epoch)
        / stars().loc[TARGET].period
    )
    Q = np.zeros((len(m), 3, 3))
    Q[:, 0, 0] = phase
    Q[:, 1, 1] = phase
    Q[:, 2, 2] = u
    r = solve(d, np.concatenate([P, Q], axis=-1), np.r_[a, 0.0, 0.0, 0.0])
    show(r)
    print("common zero")
    Q = P[:, :, [0, 2, 3, 4]].copy()
    Q[:, 1, 0] = 1.0
    show(solve(d, Q, a[[0, 2, 3, 4]]))
    print("Template stresses")
    temps = []
    for ta, tb, tc, sa, sb, sc in (
        (6200, 3700, 4800, 16, 5, 6),
        (6600, 3900, 5500, 18, 6, 6),
        (7000, 4200, 5800, 20, 7, 14),
        (7400, 4500, 5500, 22, 12, 10),
        (6200, 4500, 5800, 22, 18, 18),
    ):
        fit = solve(cache(((ta, 4.0, sa), (tb, 4.5, sb), (tc, 4.5, sc))), P, a)
        temps.append(fit[0])
        show(fit)
    return a, chip, np.array(temps), r[0]


def separate():
    # Diagnostic local RV fits. Initial guesses come from the orbit, thus not
    # blind velocities. Allow all three to move separately at every visit.
    m, b = target()
    P = matrix()
    d = cache()
    q = solve(d, P, START)
    rows = []
    for i, v in enumerate(q[4]):
        a, chi, w, cov, *_ = solve(d[i * 3 : i * 3 + 3], np.eye(3)[None], v, niter=20)
        rows.append(
            np.r_[
                m[i],
                P[i, 0, 3],
                v,
                a,
                np.sqrt(cov.diagonal()),
                np.median(w[0, chi[0] > 0, :3], axis=0),
            ]
        )
    return np.array(rows)


def table():
    import pandas as pd

    return pd.DataFrame(
        separate(),
        columns="bjd_tdb bc_kms plate fiber seconds phase_factor model_A model_B model_C local_A local_B local_C formal_A formal_B formal_C scale_A scale_B scale_C".split(),
    )
