"""Sky and clock projections. Time is JD - 2400000. Lengths are AU or mas."""

import numpy as np

EPOCH = 57936.875
RAD = np.pi / 180.0
TAU = np.pi * 2
AU = 1731.45684
LIGHT = 499.004784


def elements(p, e, w, tp, i=90, node=0, K=1, plx=1):
    return np.array([p, e, RAD * w, TAU * (EPOCH - tp) / p, RAD * i, RAD * node, K, plx])


def orbit(t, z):
    p, e, w, m = np.moveaxis(np.asarray(z)[..., :4], -1, 0)[..., None]
    M = m + TAU * (t - EPOCH) / p
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(10):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = np.cos(E) - e
    y = np.sqrt(1 - e**2) * np.sin(E)
    return x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)


def projected(z):
    return z[..., 6] * z[..., 0] * np.sqrt(1 - z[..., 1] ** 2) / (TAU * AU)


def sky(x, z):
    U, V = orbit(x[:, 0], z)
    theta = x[:, 1] * RAD - z[..., 5, None]
    return (U * np.cos(theta) + V * np.cos(z[..., 4, None]) * np.sin(theta)) * (
        projected(z) * z[..., 7] / np.sin(z[..., 4])
    )[..., None]


def delay(t, z):
    return orbit(t, z)[1] * (LIGHT * projected(z))[..., None]


def select(a, bright=False, allccd=False):
    x = np.array(a).copy()
    if allccd:
        x[:, 3:5] = x[:, 6:8]
    else:
        x = x[x[:, 5] >= 3]
    x[:, 4] = np.hypot(x[:, 4], 0.25 if bright else 0.045)
    return x


def plate(x):
    t, th, par = x[:, :3].T
    n, e = np.cos(th * RAD), np.sin(th * RAD)
    yr = (t - EPOCH) / 365.25
    return np.c_[n, e, yr * n, yr * e, par]


def fit(x, extra=None, sub=0.0):
    A = plate(x)
    if extra is not None:
        A = np.column_stack((A, extra))
    B = A / x[:, 4, None]
    y = (x[:, 3] - sub) / x[:, 4]
    v = np.linalg.lstsq(B, y, rcond=None)[0]
    r = y - B @ v
    return r @ r, v, r


def scan(x):
    A = plate(x) / x[:, 4, None]
    q = np.linalg.qr(A)[0]
    y = x[:, 3] / x[:, 4]
    r = y - q @ (q.T @ y)
    f = np.linspace(1 / 3500, 1 / 100, 2600)
    ph = TAU * f[:, None] * (x[:, 0] - EPOCH)
    H = np.stack([np.sin(ph), np.cos(ph)], axis=-1) / x[:, 4, None]
    B = np.concatenate([H * A[None, :, j, None] * x[None, :, 4, None] for j in [0, 1]], axis=-1)
    B -= q @ (q.T @ B)
    L = B.swapaxes(1, 2)
    h = L @ r
    gain = np.sum(h * np.linalg.solve(L @ B, h[..., None])[..., 0], axis=1)
    j = np.argmax(gain)
    return 1 / f[j], gain[j], r @ r


def ti(x, z):
    U, V = orbit(x[:, 0], z)
    n, e = plate(x)[:, :2].T
    return np.stack([U * n, U * e, V * n, V * e], axis=-1)


def orient(x, z):
    chisq, b, r = fit(x, ti(x, z))
    M = b[5:].reshape(2, 2)
    a = np.linalg.svd(M, compute_uv=False)[0]
    inc = np.arccos(np.clip(np.linalg.det(M) / a**2, -1.0, 1.0)) / RAD
    return np.array([chisq, b[4], a, inc])


BH3 = elements(4253.1, 0.7291, 77.34, 58177.39, 110.580, 136.236, 56.85, 1.6933)
