"""Remove an unknown bright-star spectrum in its own rest frame before stacking."""

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu
from orbit import projected, primary, search, shuffled, interp, KGRID
from extract import ccf, template, correlation, pixels
from obtain import stars, C

TARG = 10020423


def project(arr, va, h=6.0):
    # Cubic B-splines shared only in A's rest frame. Unconstrained knots in
    # gaps get a tiny diagonal regularizer. No secondary velocity is used.
    x, y, w = arr.transpose(1, 0, 2)
    z = (x - va[:, None]).ravel()
    z = (z - z.min()) / h
    j = z.astype(int)
    f = z - j
    val = (
        np.column_stack(
            [
                (1 - f) ** 3,
                4 - 6 * f * f + 3 * f**3,
                1 + 3 * f + 3 * f * f - 3 * f**3,
                f**3,
            ]
        )
        / 6
    )
    n = j.max() + 4
    X = coo_matrix(
        (
            val.ravel(),
            (np.repeat(np.arange(len(j)), 4), (j[:, None] + np.arange(4)).ravel()),
        ),
        shape=(len(j), n),
    ).tocsr()
    W = X.T.multiply(w.ravel()).tocsr()
    A = splu((W @ X + 1e-5 * eye(n)).tocsc())

    def remove(a):
        return a - (X @ A.solve(W @ a.ravel())).reshape(a.shape)

    return remove


def profiles(b, va, extra=None, t=3300, g=5, spin=3, h=6.0):
    d = []
    for j in range(3):
        a = b[:, j]
        remove = project(a, va, h)
        r = remove(a[:, 1])
        z = np.array([ccf(x, y, w, t, g, spin) for (x, _, w), y in zip(a, r)])
        if extra is not None:
            e = remove(extra[:, j])
            dot = np.array([ccf(x, y, w, t, g, spin)[0] for (x, _, w), y in zip(a, e)])
            z = np.concatenate((z, dot[:, None]), axis=1)
        d.append(z)
    return np.array(d).transpose(2, 0, 1, 3)


def motion(m, b, s):
    u = projected(m[:, 0], s)
    c = correlation(b, 5500, 4.5, 7).sum(1)
    return u, primary(c, u), c


def field(j):
    m, b = pixels(-j, "field")
    u = projected(m[:, 0], stars().loc[TARG])
    # Dilute real field spectra and add a known, moving primary. Keep sky
    # residuals in their observed frame. Add counting noise only as needed.
    rng = np.random.default_rng(85136 + j)
    g = -35 + 7 * j
    ka, kb = 22 + 2 * j, 51 + 7 * j
    extra = []
    for i, z in enumerate(u):
        extra.append([])
        for x, y, w in b[i]:
            original = w.copy()
            np.minimum(w, 15.0**2, out=w)
            y *= 0.25
            y += rng.normal(size=len(y)) * np.sqrt(
                1 / np.maximum(1, w) - 0.25**2 / np.maximum(1, original)
            )
            y += 0.75 * template(x - g - ka * z, 5800, 4.5, 10)
            extra[-1].append(template(x - g + kb * z, 3500, 5, 6))
    a = motion(m, b, stars().loc[TARG])[1]
    p = profiles(b, a[0] + a[1] * u, np.array(extra))
    return np.r_[g, ka, kb, a], u, p.sum(axis=1)
