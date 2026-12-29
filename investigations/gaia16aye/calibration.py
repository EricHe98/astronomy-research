"""Regularized ground-photometry replay. Optional finite-disc check with VBMicrolensing."""

import io
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from lens import ERR, PAPER, binary, cmplx, delta, geometry, predict, scale


def table():
    text = (Path("../../data/cache") / "cds78").read_text(encoding="utf8")
    s = (
        text.split("#Table")[1]
        .split("-------------\t------\t------\t-\t-")[1]
        .split("#")[0]
    )
    data = np.loadtxt(io.StringIO(s), usecols=[0, 1, 2, 4])
    assert data.shape == (590, 4)
    data[:, 0] -= 2450000
    return data


def finite(t, offset, p, tol=1.0e-4, centroids=False, ld=0):
    import VBMicrolensing

    vb = VBMicrolensing.VBMicrolensing()
    vb.Tol = tol
    vb.astrometry = centroids
    vb.a1 = ld
    u, r, proj = geometry(t, offset, p)
    sep = cmplx(r)
    axis = sep / abs(sep)
    w = cmplx(u) / axis
    rho = 10 ** p[5]
    mags = []
    pos = []
    for s, z in zip(abs(sep), w):
        mags.append(vb.BinaryMag2(s, p[6], z.real, z.imag, rho))
        if centroids:
            pos.append(complex(vb.astrox1, vb.astrox2))
    if not centroids:
        return np.array(mags)
    d = (np.array(pos) - w) * axis
    return np.array(mags), np.c_[d.real, d.imag] @ proj.T


def fluxfit(mag, err, ampl):
    y = 10 ** ((15 - mag) / 2.5)
    w = 1 / (y * err * np.log(10) * 0.4)
    a = np.c_[ampl, np.ones_like(y)]
    v = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)[0]
    return v, (a @ v - y) * w


def train(data, full=False, verbose=False, x0=None):
    t, m, e, site = data.T
    # Keep the rounded solution near its published branch. A small
    # regularizer on excursions stabilizes the sparse caustic sampling.
    keep = (site > 1) & (site < 8)
    if not full:
        for cross in [7602, 7614, 7649, 7714]:
            keep &= abs(t - cross) > 2
    t, m, e, site = data[keep].T
    print("ground", len(t), np.unique(site, return_counts=True))
    dp = delta(t)

    def obj(x):
        p = PAPER + x * ERR
        a = finite(t, dp, p) if full else predict(t, dp, p)[0]
        return np.concatenate(
            [x]
            + [
                fluxfit(m[site == i], np.hypot(e[site == i], 0.01), a[site == i])[1]
                for i in np.unique(site)
            ]
        )

    if x0 is None:
        x0 = np.zeros(13)
    result = least_squares(
        obj,
        x0,
        x_scale="jac",
        max_nfev=100,
        diff_step=1.0e-4 if full else 1.0e-5,
        ftol=1.0e-7,
        verbose=int(verbose),
    )
    print(result.message, result.nfev, result.cost, result.x.round(5), flush=True)
    p = PAPER + ERR * result.x
    print("model", p.round(7), scale(p), binary(t, p)[1])
    return result


# Ground-only smooth optimization and optional all-ground finite-disc sensitivity.
SMOOTH = PAPER + ERR * np.array(
    [
        -0.29529513007719743,
        -0.2678428291486441,
        -1.5813152230313932,
        1.133715021972006,
        0.13167095195704903,
        -0.05473747527896322,
        -1.0139769732792463,
        -0.4240619410220469,
        0.5641363420181125,
        -0.3271898629650809,
        -0.3964937295016978,
        0.12307272066102491,
        -0.2809178554007772,
    ]
)
ALL = PAPER + ERR * np.array(
    [
        0.6487498424212246,
        -0.6103126002427324,
        -2.714497000126366,
        0.6468954166288139,
        -0.9491089407068546,
        -4.80519533304651,
        0.11519244481910569,
        0.12979626623780444,
        1.024952126191714,
        0.7289785072399757,
        0.6626100071649134,
        0.8146528679536196,
        -0.410283608717923,
    ]
)


def limit():
    from lens import images

    u = np.array([[0.13, 0.34], [0.2, -0.5], [1.6, 0.7], [4.0, 1.0]])
    mag, shift, n = images(u, np.tile([0.0001, 0.0], (4, 1)), 0.639)
    v = (u * u).sum(axis=1)
    assert np.all(n == 3)
    np.testing.assert_allclose(shift, u / (v + 2)[:, None], atol=1e-8)
    np.testing.assert_allclose(mag, (v + 2) / np.sqrt(v * (v + 4)), atol=1e-8)
