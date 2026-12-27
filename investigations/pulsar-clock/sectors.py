"""Integrated TESS models and independent window checks."""

import numpy as np
from timing import DAY, ORB, T0, clocks, orbit, phase, regress, trig

H = clocks()["printed"]
LINE = (T0, H[1], 0.0)
HS = (0, 1, 2, -1)


def extraction(s):
    import obtain

    if s == 104:
        t, y, p, dt, digest, n = obtain.short()
    else:
        t, im, x0, y0, dt, digest, n = obtain.pixels(s)
        y = aperture(im, x0, y0)
    return t, y, dt, digest, n


def aperture(im, x0, y0):
    yy, xx = np.indices(im.shape[1:])
    rr = np.hypot(xx - x0, yy - y0)
    w = np.exp(-0.5 * (rr / 0.7) ** 2)
    w /= w.sum()
    sky = np.median(im[:, rr >= 3.5], axis=1)
    return ((im - sky[:, None, None]) * w).sum((1, 2)) / (w * w).sum()


def matrix(t, c, dt, hs=HS):
    a = phase(t, c)
    b = orbit(t)
    return np.column_stack([trig(a - h * b) * np.sinc(dt * (1 / c[1] - h / ORB) / DAY) for h in hs])


def baseline(t):
    b = orbit(t)
    return np.column_stack([trig(b * j) for j in range(1, 5)])


def center(t, y):
    # Project out quarter-day levels, including trends shared by the field.
    g = np.unique(np.floor(4 * t), return_inverse=True)[1]
    z = np.zeros((g.max() + 1,) + y.shape[1:])
    np.add.at(z, g, y)
    return y - z[g] / np.bincount(g)[g].reshape((-1,) + (1,) * (y.ndim - 1))


def keep(t, y):
    r = center(t, y)
    return np.abs(r) < 8 * 1.4826 * np.median(np.abs(r))


def solve(t, y, dt, c=H, hs=HS, errors=True):
    a = center(t, baseline(t))
    u = center(t, matrix(t, c, dt, hs))
    v = center(t, y)
    x = np.column_stack([a, u])
    b, resid = regress(x, v)
    p = len(hs) * 2
    gain = regress(a, v)[1] - resid
    if not errors:
        return b[-p:], gain
    # Complete day deletions. Centering groups are nested within days.
    g = np.unique(np.floor(t), return_inverse=True)[1]
    xx, xy = x.T @ x, x.T @ v
    bs = []
    for k in np.unique(g):
        z = x[g == k]
        bs.append(np.linalg.solve(xx - z.T @ z, xy - z.T @ v[g == k])[-p:])
    bs = np.array(bs)
    cov = np.cov(bs.T, ddof=0) * (len(bs) - 1)
    return b[-p:], cov, gain, resid


def polar(b):
    a = b[::2] + 1j * b[1::2]
    return np.abs(a), np.angle(a) / (2 * np.pi)


def images(s):
    """Block sufficient statistics for two independent frequency maps."""
    import obtain

    t, im, x, y, dt, sha, n = obtain.pixels(s)
    y0 = aperture(im, x, y)
    ok = keep(t, y0)
    t, im = t[ok], im[ok]
    yy, xx = np.indices(im.shape[1:])
    r = np.hypot(xx - x, yy - y)
    diff = im - np.median(im[:, r >= 3.5], axis=1)[:, None, None]
    v = center(t, diff.reshape(len(t), -1))
    a = center(t, np.column_stack([baseline(t), matrix(t, H, dt)]))
    g = np.floor(t)
    xxs = []
    xys = []
    for day in np.unique(g):
        d = a[g == day]
        xxs.append(d.T @ d)
        xys.append(d.T @ v[g == day])
    # An independent extraction for spatial sensitivity, no Gaussian weights.
    alt = diff[:, r < 1.4].sum(1)
    return {
        f"map{s}": np.asarray(xys),
        f"gram{s}": np.asarray(xxs),
        f"pos{s}": np.array([x, y, dt]),
        f"digest{s}": np.array([sha]),
        f"ap{s}": np.vstack([t, y0[ok], alt]),
    }


def sectors():
    import obtain

    data = {}
    for s in [13, 27, 67, 94, 104]:
        t, y, dt, digest, n = extraction(s)
        data[f"t{s}"] = t
        data[f"y{s}"] = y
        data[f"m{s}"] = np.array([str(dt), digest, str(n)])
    for s in [67, 94, 104]:
        data.update(images(s))
    data["pdc"] = obtain.short()[2]
    np.savez_compressed("tess.npz", **data)


def series(data, s):
    t, y, m = (data[f"{k}{s}"] for k in "tym")
    k = keep(t, y)
    return t[k], y[k], float(m[0])
