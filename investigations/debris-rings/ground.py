import numpy as np
from search import base, waves, Search

P = np.array([10.02045216, 11.36979825, 7.644432])
EP = np.array([4294.82734316, 4295.16877910, 4295.06097633])


def coefficients(d, period=P[1]):
    t, y, n = d.T
    w = np.sqrt(n)
    x = np.column_stack(
        [waves(t, 24 / period, 6), base(t), waves(t, 24 / P[0]), waves(t, 24 / P[2])]
    )
    c = np.linalg.lstsq(x * w[:, None], y * w, rcond=None)[0]
    return c[:12], y - x[:, 12:] @ c[12:]


def template(d, period=P[1]):
    c, _ = coefficients(d, period)
    return c / np.hypot(c[0], c[6]), d[0, 0]


def pred(t, fit, period=P[1]):
    c, start = fit
    return waves(np.r_[start, t], 24 / period, 6)[1:] @ c


def decode(rows, stars, loose=False):
    t, nid, band, flags, see = rows.T[:5]
    good = (flags == 0) & (see <= 4)
    m, e, f, r = stars.transpose(2, 0, 1)
    ok = (e <= 0.10) & (r < 2) & (f == 0)
    if loose:
        good = t > 0
        ok = (r < 2) & (e < 0.3) & (f >= 0)
    delta = np.zeros_like(m)
    for b in [1, 2, 3]:
        i = band == b
        ref = np.nanmedian(np.where(ok[i] & good[i, None], m[i], np.nan), 0)
        delta[i] = m[i] - ref
    # Exclude target from all baselines and omit each control from its own.
    diff = np.zeros_like(delta)
    for j in range(m.shape[1]):
        pick = np.arange(m.shape[1]) > 0
        pick[j] = False
        zp = np.nanmedian(np.where(ok[:, pick], delta[:, pick], np.nan), axis=1)
        diff[:, j] = delta[:, j] - zp
    flux = np.where(good[:, None] & ok, 100 * (10 ** (-0.4 * diff) - 1), np.nan)
    return flux


def between(t, sec):
    lo, hi = {108: (4290, 4318.45), 109: (4318.45, 4346), 110: (4346, 4403)}[sec]
    return (t >= lo) & (t < hi)


def center(x, groups):
    y = x.copy()
    for j in np.unique(groups):
        k = groups == j
        y[k] -= np.mean(x[k], axis=0)
    return y


def regression(x, y, b):
    x = center(x, b)
    z = center(y, b)
    power = (x * x).sum(0)
    if np.any(power < 1e-12):
        raise ValueError("No model leverage within filters")
    coef = x.T @ z / power
    return coef, (x.T @ z) * coef


def jack(x, y, b, night):
    amp, gain = regression(x, y, b)
    a = np.unique(night)
    jk = np.array(
        [regression(x[night != v], y[night != v], b[night != v])[0] for v in a]
    )
    return amp, jk.std() * np.sqrt(len(a) - 1), gain, jk.min(), jk.max()


def test(rows, y, fit, sec, scramble=True, period=P[1]):
    t, n, b = rows.T[:3]
    use = between(t, sec) & np.isfinite(y)
    t, n, b, y = (a[use] for a in [t, n, b, y])
    x = pred(t, fit, period)
    if len(np.unique(n)) < 3 or np.sum(center(x, b) ** 2) < 1e-10:
        raise ValueError("Insufficient nightly or phase coverage")
    vals = jack(x, y, b, n)
    ans = [len(t), len(np.unique(n)), *vals]
    if scramble:
        _, idx = np.unique(n, return_inverse=True)
        rng = np.random.default_rng(60908 + sec)
        sh = rng.uniform(0, period / 24, (max(idx) + 1, 8192))
        rx = pred((t[:, None] + sh[idx]).ravel(), fit, period).reshape(len(t), -1)
        sim, g = regression(rx, y, b)
        ans += [np.sum((sim > 0) & (g >= vals[2]))]
    return np.array(ans)


def amplitude(rows, y, fit, sec):
    """Rival fits. Each period gets both quadratures and a per-filter constant."""
    t, n, b = rows.T[:3]
    k = between(t, sec) & np.isfinite(y)
    t, n, b, y = (q[k] for q in (t, n, b, y))
    z = center(y, b)

    def solve(X):
        Z = center(X, b)
        coef = np.linalg.lstsq(Z, z, rcond=None)[0]
        return np.sum((z - Z @ coef) ** 2), coef

    def pair(period):
        phase = (t - EP[1]) * 2 * np.pi * 24 / period
        return np.column_stack([np.cos(phase), np.sin(phase)])

    x = pred(t, fit)
    costs = [
        solve(pair(p))[0]
        for p in (P[1], 11.162, 11.17, 11.549, 7.64, 24 / (24 / P[1] + 1))
    ]
    q, _ = solve(x[:, None])
    v, w = solve(np.column_stack([x, -np.cos((t - EP[0]) * 2 * np.pi * 24 / P[0])]))
    return np.array([z @ z, *costs, q, v, w[1]]) / (np.r_[[z @ z] * 9, 1])


def alias(rows, y, fits):
    """Compare the power of a true daily alias in the same ground window."""
    t, n, b = rows.T[:3]
    m = between(t, 109)
    k = (between(t, 108) | m) & np.isfinite(y)
    t, n, b, y, m = (q[k] for q in (t, n, b, y, m))
    group = b + 3 * m
    f = np.linspace(24 / 14, 4, 4001)
    phase = (t[:, None] - EP[1]) * 2 * np.pi * f
    X = center(np.cos(phase), group)
    Y = center(np.sin(phase), group)
    xx = (X * X).sum(0)
    xy = (X * Y).sum(0)
    yy = (Y * Y).sum(0)

    def power(z):
        z = center(z, group)
        dx, dy = z @ X, z @ Y
        return (yy * dx**2 + xx * dy**2 - 2 * xy * dx * dy) / (
            (xx * yy - xy**2) * (z @ z)
        )

    model = np.zeros(len(y))
    for flag, fit in enumerate(fits):
        i = m == flag
        u = pred(t[i], fit)
        model[i] = u * regression(u, y[i], b[i])[0]
    return 24 / f, power(y), power(model), power(y - model)


def temporal(rows, y, sec, source):
    """Separate phase wandering from a month with no detectable variation.
    Date and filter baselines only. Profile phase but keep period fixed.
    """
    t, night, b = rows.T[:3]
    keep = between(t, sec) & np.isfinite(y)
    t, night, b, y = (a[keep] for a in [t, night, b, y])
    phase = (np.arange(401) - 200) / 400
    X = pred((t[:, None] - phase * P[1] / 24).ravel(), source).reshape(len(t), -1)
    amp, gain = regression(X, y, b)
    j = np.argmax(np.where(amp > 0, gain, -np.inf))
    z = center(y, b)
    return phase[j], amp[j], gain[j] / (z @ z), gain[200] / (z @ z)


def shorter(rows, y, fit, sec):
    """Does the short frequency explain anything left after the TESS waveform?"""
    t, n, b = rows.T[:3]
    use = between(t, sec) & np.isfinite(y)
    t, n, b, y = (a[use] for a in [t, n, b, y])
    z = pred(t, fit)

    def measure(f):
        X = np.column_stack([z, waves(t, f, 1)])

        def solve(mask):
            c = np.linalg.lstsq(
                center(X[mask], b[mask]), center(y[mask], b[mask]), rcond=None
            )[0]
            return c[1:]

        c = solve(np.ones(len(t), bool))
        err = np.std([solve(n != r) for r in np.unique(n)], axis=0) * np.sqrt(
            len(np.unique(n)) - 1
        )
        return [np.linalg.norm(c), *err]

    return np.array([measure(24 / p) for p in [7.64, 7.7064]])


def late(rows, y):
    """Exploratory 6 to 14 hour scan after the fixed forecast.
    Flip the whole night, refit band means at every frequency.
    """
    t, n, b = rows.T[:3]
    k = between(t, 110) & np.isfinite(y)
    t, n, b, y = (a[k] for a in (t, n, b, y))
    z = center(y, b)
    fs = np.linspace(24 / 14, 4, 1 + int(np.ceil((4 - 24 / 14) * np.ptp(t) * 10)))
    theta = (t[None, :] - t.min()) * (2 * np.pi * fs[:, None])
    X = np.stack([np.cos(theta), np.sin(theta)], axis=2)
    X = center(X.transpose(1, 0, 2), b).transpose(1, 0, 2)
    M = np.linalg.qr(X, mode="reduced")[0].transpose(0, 2, 1).reshape(-1, len(z))

    def statistic(v):
        return ((M @ v).reshape(len(fs), 2, -1) ** 2).sum(1) / (v * v).sum(0)

    score = statistic(z)[:, 0]
    order = []
    for j in np.argsort(-score):
        if not order or all(abs(fs[j] - fs[i]) > 1 / np.ptp(t) for i in order):
            order.append(j)
        if len(order) == 5:
            break
    _, idx = np.unique(n, return_inverse=True)
    rng = np.random.default_rng(28122026)
    top = []
    for _ in range(32):
        signs = rng.choice([-1.0, 1.0], size=(np.max(idx) + 1, 256))
        top.extend(statistic(center(z[:, None] * signs[idx], b)).max(0))
    return np.column_stack(
        [24 / fs[order], score[order], [(top >= q).sum() for q in score[order]]]
    )


def continued(a, y, fit):
    """Can poor phase coverage alone hide the October wave? Conditional
    sign stress with independent whole nights for October and the extension.
    No fitted shape is counted as new evidence.
    """
    t, n, b = a.T[:3]
    rng = np.random.default_rng(35079)

    def project(sec):
        q = between(t, sec) & np.isfinite(y)
        z = center(y[q], b[q])
        x = center(pred(t[q], fit), b[q])
        scale = x @ z / (x @ x)
        # Inspect fluctuations in the recovered coefficient, keeping the
        # measured October residuals and the complete late scatter.
        resid = z - x * scale if sec == 109 else z
        _, inv = np.unique(n[q], return_inverse=True)
        g = np.bincount(inv, weights=x * resid) / (x @ x)
        r = g @ rng.choice([-1.0, 1.0], size=(len(g), 32768))
        return scale, r, np.sqrt(np.mean(x * x))

    s, e, r = project(109)
    v, l, w = project(110)
    diff = s - v + e - l
    return [r, w, s, v, np.std(e - l), np.sum(diff <= 0)]


def race(sep, october, rows, y):
    """Equal-complexity retrospective comparison. Learn every competing
    profile on TESS September and carry it to both October telescopes.
    Only the scale, slow trends and contaminating frequencies are refit.
    Negative coefficients count against the forecast.
    """
    t, n, b = rows.T[:3]
    keep = between(t, 109) & np.isfinite(y)
    z = center(y[keep], b[keep])
    s = Search(october, 24 / P[[0, 2]])
    out = []

    def fraction(x, u):
        return (x @ u) * abs(x @ u) / ((x @ x) * (u @ u))

    for p in [11.162, 11.17, 11.35, P[1], 11.46, 11.549]:
        fit = template(sep, p)
        a = s.remove(s.w * pred(s.t, fit, p))
        x = center(pred(t[keep], fit, p), b[keep])
        out.append([p, fraction(a, s.r), fraction(x, z)])
    return np.array(out)
