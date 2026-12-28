"""Timing diagnostics on one fixed set of samples per sector."""

import numpy as np

from pulse import MIN, T0, W, box, events, harmonics


def design(curve, rot=11):
    t, y, dt = curve
    pieces = []
    for n, c, idx, h, counts, ok in events(t, dt):
        if ok:
            q = np.linalg.qr(np.vander(h, 4))[0]
            pieces.append((h * W, q, y[idx], harmonics(t[idx], n=rot), n))

    def remove(a):
        return np.vstack(
            [v - q @ (q.T @ v) for v, (_, q, *_) in zip(a, pieces, strict=True)]
        )

    t0 = np.concatenate([r[0] for r in pieces])
    a = remove([r[3] for r in pieces])
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    u = u[:, s > 1e-8 * s[0]]

    def project(arr):
        m = remove(np.split(arr, np.cumsum([len(r[0]) for r in pieces])[:-1]))
        return m - u @ (u.T @ m)

    residual = project(np.concatenate([r[2] for r in pieces])[:, None])[:, 0]
    return t0, dt, residual, project


def surface(curves):
    """Common amplitude, profile chi-square gain against a smooth light curve.
    The scale is descriptive. Points are correlated and this grid is searched.
    """
    c, d = np.meshgrid(np.arange(-45, 46), np.arange(42, 105, 2))
    den = np.zeros(c.size)
    num = np.zeros(c.size)
    for curve in curves.values():
        t, dt, r, proj = design(curve)
        scale = np.median(abs(np.diff(curve[1]))) / 0.95387255
        for j in range(0, c.size, 100):
            k = slice(j, j + 100)
            v = proj(box(t[:, None] - c.ravel()[k] / MIN, d.ravel()[k] / MIN, dt))
            den[k] += np.sum(v * v, axis=0) / scale**2
            num[k] += v.T @ r / scale**2
    gain = (np.maximum(num, 0) ** 2 / den).reshape(c.shape)
    peak = np.unravel_index(gain.argmax(), gain.shape)
    return c, d, (num / den).reshape(c.shape), gain, peak


def report(curves):
    c, d, a, g, i = surface(curves)
    print("center and width min, amplitude ppm, gain", c[i], d[i], a[i], g[i])
    print("central", a[(c == 0) & (d == 72)], g[(c == 0) & (d == 72)])


def edge(z, width=25, epoch=T0):
    data = []
    for s, (t, y, dt) in z.items():
        for n, c, idx, h, ns, ok in events(t, dt, t0=epoch):
            if not ok:
                continue
            v = []
            for sign in [1, -1]:
                dx = (t[idx] - c + sign * W / 2) * 1440 * sign
                g = np.abs(dx) < width
                d = dx[g] / width
                x = np.array(
                    [np.ones(len(d)), d, np.clip(dx[g] / (dt * 1440) + 0.5, 0, 1)]
                ).T
                if min((d > 0).sum(), (d < 0).sum()) >= 0.65 * width / (dt * 1440):
                    v.append(np.linalg.lstsq(x, y[idx][g], rcond=None)[0][-1])
            if len(v) == 2:
                data.append([s, n, *v])
    return np.array(data)
