"""Translate patches without a radius, direction or speed prior. West and north are positive."""

import numpy as np
import pandas as pd
from scipy import ndimage as nd
from scipy.optimize import minimize

R = 635
V = 0.05
H = 20


def cut(img, pts, h=H):
    j, i = np.mgrid[-h : h + 1, -h : h + 1]
    x, y = pts.astype(int).T
    return img[R + y[:, None, None] + j, R + x[:, None, None] + i]


def pick(a, c):
    f = nd.gaussian_filter(np.nan_to_num(a), 1.1)
    g = nd.gaussian_filter(np.nan_to_num(c + 0.001), 1.1)
    v, u = np.mgrid[-R : R + 1, -R : R + 1]
    r = np.hypot(u, v)
    # 2003 F550M marks stars and diffraction spikes; reject point sources and their wings.
    star = (g > 0.026) | (nd.gaussian_filter(g, 2.8) > 0.026)
    b = nd.distance_transform_edt(~star)
    score = f - nd.gaussian_filter(f, 5)
    ok = (
        (r > 120)
        & (r < 440)
        & (b >= 9)
        & (score > 0.031)
        & (f > 0.055)
        & (f > 6 * np.maximum(g, 0.003))
    )
    cand = (f == nd.maximum_filter(f, 7)) & ok
    pt = np.argwhere(cand)
    sel = []
    for y, x in pt[np.argsort(-score[cand], kind="stable")]:
        if all((y - i) ** 2 + (x - j) ** 2 >= 16**2 for i, j in sel):
            sel.append((y, x))
    return np.array(sel)[:, ::-1] - R


def info(p):
    x, y = p.T
    rad = np.hypot(x, y) * V
    pa = np.degrees(np.arctan2(-x, y)) % 360
    return pd.DataFrame(
        {
            "x": x,
            "y": y,
            "r": rad,
            "pa": pa,
            "slow": (pa >= 90) & (pa < 230),
            "sector": np.floor(pa / 20).astype(int),
        }
    )


def filt(cube, s=1.0, width=5.0):
    u = np.nan_to_num(cube).astype(float)
    return nd.gaussian_filter(u, (0, s, s)) - nd.gaussian_filter(u, (0, width, width))


def shift(im, other, off=(0, 0), r=7, span=5):
    # Search all integer shifts before refining an interpolation of the correlation surface.
    tx, ty = np.rint(off).astype(int)
    y, x = np.mgrid[-r : r + 1, -r : r + 1]
    y += H + ty
    x += H + tx
    w = np.exp(-((x - H - tx) ** 2 + (y - H - ty) ** 2) / (2 * (0.65 * r) ** 2))
    z = im[y, x]
    w /= w.sum()
    a = z - (z * w).sum()
    var = (a * a * w).sum()
    from numpy.lib.stride_tricks import sliding_window_view

    v = other[y.min() - span : y.max() + span + 1, x.min() - span : x.max() + span + 1]
    windows = sliding_window_view(v, w.shape).reshape(-1, w.size)
    b = windows - windows @ w.flatten()[:, None]
    dot = b @ (a * w).ravel()
    norm = (b * b) @ w.ravel()
    surface = (dot / np.sqrt(np.maximum(norm * var, 1e-24))).reshape(
        (2 * span + 1,) * 2
    )
    j, i = np.unravel_index(surface.argmax(), surface.shape)
    co = nd.spline_filter(surface)

    def loss(q):
        return -nd.map_coordinates(
            co, np.array([[q[1]], [q[0]]]), order=3, prefilter=False
        )[0]

    res = minimize(
        loss,
        np.array([i, j], float),
        bounds=[(max(0, t - 0.85), min(2 * span, t + 0.85)) for t in (i, j)],
        method="L-BFGS-B",
    )
    return (
        *list(res.x - span),
        -res.fun,
        np.sqrt(var),
        np.sqrt(norm[j * (2 * span + 1) + i]),
    )


def measure(a, b, offset=None, r=7, s=1.0, span=5):
    n = len(a)
    if offset is None:
        offset = np.zeros((n, 2))
    first, second = filt(a, s), filt(b, s)
    out = []
    for l, (u, v, k) in enumerate(zip(first, second, offset, strict=True)):
        valid = np.isfinite(a[l]) & np.isfinite(b[l])
        ok = valid[H - 13 : H + 14, H - 13 : H + 14].mean()
        if ok < 0.985:
            out.append([np.nan] * 5 + [ok])
            continue
        out.append([*shift(u, v, k, r, span), ok])
    return pd.DataFrame(out, columns=["dx", "dy", "rho", "s0", "s1", "cov"])


def motion(d, dt):
    x, y = d[["x", "y"]].values.T
    m, n = d[["dx", "dy"]].values.T
    return d.assign(
        rad=(x * m + y * n) / np.hypot(x, y) * 50 / dt,
        tan=(x * n - y * m) / np.hypot(x, y) * 50 / dt,
        rate=(x * m + y * n) / (x * x + y * y) * 1000 / dt,
        speed=np.hypot(m, n) * 50 / dt,
    )
