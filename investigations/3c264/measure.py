"""Local core registration and galaxy suppression. Coordinates are arcsec."""

import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates, gaussian_filter

PA = np.deg2rad(40.43)


def local(im, center, mat, radius=0.45, method="primary"):
    # Center the resolution core, suppressing host and the extension toward A.
    y, x = np.indices(im.shape)
    pix = np.sqrt(-np.linalg.det(mat))
    sm = gaussian_filter(im, 0.6)
    w = np.hypot(x - center[0], y - center[1]) < radius / pix
    iy, ix = np.unravel_index(np.where(w, sm, -np.inf).argmax(), im.shape)
    k = np.hypot(x - ix, y - iy) * pix <= (0.185 if method == "wings" else 0.111)
    p, q = x[k] - ix, y[k] - iy
    f = im[k]
    # Bright flat-topped 2014 reference uses a censored fit to wings.
    if method == "wings":
        use = f < 0.68 * f.max()
        p, q, f = p[use], q[use], f[use]

    def fun(b):
        u, v, R, amp, base, sx, sy = b
        return (
            base
            + sx * p
            + sy * q
            + amp * (1.0 + ((p - u) ** 2 + (q - v) ** 2) / (4 * R * R)) ** (-2.1)
            - f
        )

    h = np.ptp(f)
    sol = least_squares(
        fun,
        [0, 0, 0.035 / pix, h, np.median(f), 0, 0],
        bounds=(
            [-1.35, -1.35, 0.3, 0.1 * h, -np.inf, -np.inf, -np.inf],
            [1.35, 1.35, 0.09 / pix, 16 * h, np.inf, np.inf, np.inf],
        ),
        loss="soft_l1",
        f_scale=0.05 * h,
    )
    assert sol.success
    return sol.x[:2] + [ix, iy], sol.x[2] * pix


def grid(t, step=0.005):
    return np.linspace(*t, int(np.rint((t[1] - t[0]) / step)) + 1)


def coords(angle):
    return np.array([[np.sin(angle), -np.cos(angle)], [np.cos(angle), np.sin(angle)]])


def rotate(im, center, mat, X, Y, pa=PA):
    trans = np.linalg.solve(mat, coords(pa))
    xx, yy = (trans @ np.array([X.ravel(), Y.ravel()])).reshape(2, *X.shape) + center[
        :, None, None
    ]
    assert (
        xx.min() >= 1
        and yy.min() >= 1
        and xx.max() < im.shape[1] - 2
        and yy.max() < im.shape[0] - 2
    )
    return map_coordinates(im, [yy, xx], order=3) / abs(np.linalg.det(mat))


def brackets(im, center, mat, X, Y, pa=PA):
    a = rotate(im, center, mat, X, Y, pa)
    b = rotate(im, center, mat, -X, -Y, pa)
    return a - b


def prepare(stamp, k, method=None):
    im, c, mat, h = stamp
    if method is None:
        method = "wings" if k == "14v" else "primary"
    p, sig = local(im, c, mat, method=method)
    factor = (
        h["PHOTFLAM"] * h["PHOTPLAM"] ** 2 / 2.99792458e18 * 1.0e29
        if h["INSTRUME"] != "NIRCAM"
        else 1.0e12 * abs(np.linalg.det(mat)) * (np.pi / (180 * 3600)) ** 2
    )
    return im * factor, p, mat, sig


def cut(list_of_stamps, x, y, pa=PA, mode="opposite"):
    X, Y = np.meshgrid(x, y)

    def profile(s):
        im, p, mat, r = s
        if mode == "raw":
            return rotate(im, p, mat, X, Y, pa)
        return brackets(im, p, mat, X, Y, pa)

    return np.mean([profile(s) for s in list_of_stamps], axis=0)


def instruments(block):
    zs = {}
    for k, value in block.items():
        key = k[:3] if k[2] == "p" else k
        zs.setdefault(key, []).append(prepare(value, k))
    return zs


def strip(s, pa=PA, mode="opposite", half=0.10):
    x = grid((0.155, 0.710))
    y = grid((-0.23, 0.23))
    z = cut(s, x, y, pa, mode)
    outer = (np.abs(y) >= 0.165 - 1.0e-6) & (np.abs(y) <= 0.225 + 1.0e-6)
    return x, (z[np.abs(y) <= half + 0.0001].mean(0) - z[outer].mean(0)) * 2 * half


def moments(s, pa=PA, mode="opposite", half=0.1, dx=0):
    x, z = strip(s, pa, mode, half)
    # Excess light above chord joining jet shoulders
    r = np.array([0.27 - dx, 0.585 + dx])
    level = [np.mean(z[abs(x - q) < 0.0201]) for q in r]
    m = (x > r[0] + 1e-5) & (x < r[1] - 1e-5)
    p = z[m] - np.interp(x[m], r, level)
    t = x[m]
    f = p.sum() * 0.005
    u = p @ t / p.sum()
    var = p @ (t - u) ** 2 / p.sum()
    return np.array(
        [f, u * 1e3, np.sqrt(max(0, var)) * 1e3, p.max(), t[np.argmax(p)] * 1e3]
    )


def single(s, mode="linear", lo=0.25, hi=0.60):
    from knots import fit

    x = grid((lo, hi), 0.025)
    y = grid((-0.15, 0.15), 0.025)
    X, Y = np.meshgrid(x, y)
    a, b, c, p = fit(X, Y, cut(s, x, y), 1, mode=mode)
    return np.r_[a[0], b[0], c]


def net(s, pa=PA, dx=0, r=0.1625, dy=0.205):
    # Same-length side strips provide a background with the aperture's x weighting.
    x = grid((0.17, 0.72))
    y = grid((-0.275, 0.275))
    X, Y = np.meshgrid(x, y)
    z = cut(s, x, y, pa)
    bg = z[(np.abs(y) > dy - 0.029) & (np.abs(y) < dy + 0.029)].mean(0)
    m = np.hypot(X - 0.42 - dx, Y) < r
    return np.array([z[m].sum(), (z - bg)[m].sum()]) * 25.0e-6
