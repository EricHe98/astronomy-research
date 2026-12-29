"""Fold the 19-day orbit and measure the six-hour coefficients in detector flux."""

from scipy.ndimage import median_filter
from timing import np, ls, TAU, orbit, wave

PAB = 19.2654
F = 1 / 0.252527


def phi(t):
    return ((t + 2457000.0 - 2443158.705) / PAB + 0.5) % 1 - 0.5


def away(t, x=1):
    a = phi(t)
    return (abs(a) > 0.08 * x) & (abs(a - 0.36) > 0.07 * x)


def design(t, f, h=3, order=3):
    u = t - t.mean()
    return np.column_stack([np.vander(u, order + 1, increasing=True), wave(t, f, h)])


def chunks(t, span):
    g = ((t - t.min()) / span).astype(int)
    for i in np.unique(g):
        yield np.where(g == i)[0]


def part(t, y, f, span=2, h=3, order=3):
    out = []
    for j in chunks(t, span):
        if np.ptp(t[j]) < 0.45 * span or len(j) < max(18, h * 2 + order + 5):
            continue
        X = design(t[j], f, h, order)
        b = ls(X, y[j])
        r = y[j] - X @ b
        sig = np.sqrt(np.diag(np.linalg.inv(X.T @ X)))[order + 1] * np.std(r, axis=0)
        out.append(
            (
                np.mean(t[j]),
                b[order + 1],
                b[order + h + 1],
                sig,
                b[order + 2],
                b[order + h + 2],
            )
        )
    return np.array(out)


def forward(t, delta=0):
    return np.column_stack(
        [
            orbit(t, 19.2654, 1424.97 - 7000, 0.27, 314, 181),
            orbit(t, 96.56, 1183.4 - 7000 + delta, 0.815, 252, 208),
        ]
    )


def clocks(x, ap=2, span=2, mask=1, f=F, h=3, order=3):
    z = []
    for sec in np.unique(x[:, 1]):
        t, y = x[x[:, 1] == sec][:, [0, ap]].T
        k = away(t, mask)
        d = part(t[k], y[k], f, span, h, order)
        z.append(np.c_[d, sec + 0 * d[:, 0]])
    return np.vstack(z)


def campaign(s):
    return np.searchsorted([10, 50, 80], s)


def scrub(x):
    # Exclude severe isolated jumps, mainly early-sector pointing excursions.
    m = np.ones(len(x), bool)
    for s in np.unique(x[:, 1]):
        k = x[:, 1] == s
        y = x[k, 2]
        m[k] = np.abs(y - median_filter(y, 5, mode="nearest")) < 0.025 * np.median(y)
    return x[m]


def ep(t):
    # A is in front at l=0. Test the two minima with identical coverage rules.
    epochs = np.rint((t + 2457000 - 2443158.705) / PAB)
    for E in np.unique(epochs):
        for phase in [0, 0.36]:
            t0 = 2443158.705 + (E + phase) * PAB - 2457000
            k = abs(t - t0) < 0.9
            if k.sum() > 20 and np.ptp(t[k]) > 1.1:
                yield int(E), int(phase > 0), t0, k


def amp(t, y, t0, w=0.375, order=4, h=3):
    k = abs(t - t0) < w
    if k.sum() < 22 or np.ptp(t[k]) < w * 1.55:
        return
    X = design(t[k], F, h, order)
    b = ls(X, y[k])[order + 1 :]
    return b[:h] + 1j * b[h:]


def table(x, ap=2, width=0.375, order=4, center=0.25):
    result = []
    for s in np.unique(x[:, 1]):
        t, y = x[x[:, 1] == s][:, [0, ap]].T
        m = away(t)
        arr = part(t[m], y[m], F)
        v = arr[:, 1] + 1j * arr[:, 2]
        v2 = arr[:, 4] + 1j * arr[:, 5]
        good = arr[:, 3] < 0.15 * np.median(abs(v))
        c = v[good].mean()
        c2 = v2[good].mean()
        for E, l, t0, k in ep(t):
            T = t0 + center
            a = amp(t, y, T, w=width, order=order)
            if a is None:
                continue
            depth = np.median(y[m]) - np.median(y[abs(t - T) < 0.16])
            z = a[0] / c
            # pulsation phase at center
            phase = (F * T - np.angle(c) / TAU) % 1
            result.append(
                [
                    s,
                    E,
                    l,
                    T,
                    depth,
                    np.median(y[m]),
                    abs(c),
                    abs(z),
                    z.real,
                    z.imag,
                    phase,
                    abs(a[1] / c2),
                    (a[1] / c2).real,
                    np.angle(z) * 86400 / (TAU * F),
                ]
            )
    return np.array(result)


def delaydata(x, ap=2, span=2, mask=1, order=3, f=F, h=3):
    d = clocks(scrub(x), ap, span, mask, f, h, order)
    t, a, b, e, c, q, s = d.T
    w = a + 1j * b
    # Conditioning on a per-sector amplitude scale. Exclude only grossly noisy phase measurements.
    med = np.array([np.median(abs(w[s == j])) for j in s])
    ok = e < med * 0.15
    ref = np.array([np.mean(w[(campaign(s) == j) & ok]) for j in campaign(s)])
    lag = np.angle(w / ref) * 86400 / (TAU * f)
    se = e / med * 86400 / (TAU * f)
    return np.c_[t, s, lag, se, abs(w), forward(t), ok]


def timing(z, how="common", dt=0, floor=180, full=False):
    t, s, y, err, amp, A, C, ok = z[z[:, -1] == 1].T
    C = forward(t, dt)[:, 1]
    g = campaign(s)
    era = g[:, None] == np.unique(g)
    B = (
        np.c_[era, t - t.mean()]
        if how == "common"
        else np.c_[era, era * (t - t.mean())[:, None]]
    )
    sig = np.hypot(floor, err)
    q = np.linalg.qr(B / sig[:, None])[0]

    def res(v):
        r = v / sig
        return r - q @ (q.T @ r)

    d = np.c_[res(A), res(C)]
    spans = d @ np.array(
        [[1, -169 / 181, 0, 0, 0, 0, 0, 0], [0, 0, 1, -1, -2, -3, -4, -5]]
    )
    l = res(y)
    r = d.T @ l / (d**2).sum(axis=0)
    sd = np.sqrt(
        np.sum((l[:, None] - d * r) ** 2, axis=0)
        / (len(t) - B.shape[1] - 1)
        / (d**2).sum(axis=0)
    )
    gain = 2 * l @ spans - (spans**2).sum(axis=0)
    if not full:
        return np.r_[len(l), r[0], sd[0], r[1], sd[1], l @ l, gain[:5]]
    return t, s, y, sig, B, q, d, spans, l


def scrambled(z, n=10000, seed=5980, how="common", size=2, floor=180):
    t, s, y, sig, B, Q, d, X, l = timing(z, how=how, floor=floor, full=True)
    obs = 2 * l @ X - (X**2).sum(axis=0)
    rng = np.random.default_rng(seed)
    L = np.empty((n, len(t)))
    g = campaign(s)
    for j in np.unique(g):
        k = np.where(g == j)[0]
        a = len(k)
        b = -(-a // size)
        V = np.argsort(rng.random((n, b)), axis=1)
        ii = (size * V[:, :, None] + np.arange(size)).reshape(n, -1)
        ii = ii[ii < a].reshape(n, -1)
        # random block boundary
        L[:, k] = l[k[(ii + rng.integers(a, size=(n, 1))) % a]]
    gains = 2 * L @ X - (X**2).sum(axis=0)
    recovery = []
    for axis in range(X.shape[1]):
        gain = gains + 2 * X[:, axis] @ X
        recovery.append(
            [
                np.mean(gain.argmax(axis=1) == axis),
                np.mean(
                    (gain.argmax(axis=1) == axis)
                    & (gain[:, axis] > np.quantile(gains.max(axis=1), 0.99))
                ),
            ]
        )
    return (
        obs,
        np.sum(gains.max(axis=1) >= obs[0]),
        np.quantile(gains.max(axis=1), [0.95, 0.99]),
        np.array(recovery),
    )
