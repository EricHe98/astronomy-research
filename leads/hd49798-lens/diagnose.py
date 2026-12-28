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


def orbital_fit(curves, order):
    """Retrospective whole-sector fit. Let all 16 rotation terms drift linearly."""
    from physics import predict, profile
    from pulse import SPIN, P
    from testclock import offsets

    phases = np.r_[0, P / 2, offsets()]
    numerator, denominator = [], []
    template = profile()
    for t, y, dt in curves.values():
        assert abs(dt * 86400 - 120) < 0.01
        v = t - t.mean()
        m = harmonics(t, SPIN, 16)
        x = [harmonics(t, P, order), m, m * (v / np.ptp(t))[:, None]]
        chunk = np.floor((t - t.min()) / 2)
        for k in np.unique(chunk):
            g = chunk == k
            x.append(g[:, None] * np.vander(t - t[g].mean(), 3))
        q, s, _ = np.linalg.svd(np.column_stack(x), full_matrices=False)
        q = q[:, s > s[0] * 1e-8]
        h = np.column_stack([predict(t, template, T0 + d) for d in phases])
        r = h - q @ (q.T @ h)
        numerator.append((y - q @ (q.T @ y)) @ r)
        denominator.append(np.sum(r * r, axis=0))
    return np.sum(numerator, axis=0) / np.sum(denominator, axis=0), np.array(
        numerator
    ) / denominator


def phase_injections(curves):
    """Place a finite-source lens on the actual, untouched off-phase backgrounds.
    Refit after each block deletion. The off-phase scale always comes from real data.
    """
    from physics import predict, profile
    from pulse import combine, fit
    from testclock import offsets

    template = profile()
    rows = []
    for off in offsets():
        epoch = T0 + off
        scores = []
        omitted = []
        for j, (t, y, dt) in enumerate(curves.values()):
            signal = predict(t, template, epoch)
            trials = [(t, y, dt), (t, y + signal, dt)]
            scores.append([fit(q, epoch) for q in trials])
            crossings = [(n, c) for n, c, *_, ok in events(t, dt, t0=epoch) if ok]
            for side in [True, False]:
                drop = [n for n, c in crossings if (c < t[[0, -1]].mean()) == side]
                if drop:
                    omitted.append((j, [fit(q, epoch, drop=drop) for q in trials]))
        a = np.array(scores).transpose(1, 0, 2)
        temp = np.tile(a, (len(omitted), 1, 1, 1))
        for i, (j, s) in enumerate(omitted):
            temp[i, :, j] = s
        rows.append(
            [combine(a), np.std(combine(temp), axis=0) * np.sqrt(len(omitted) - 1)]
        )
    return np.stack(rows)
