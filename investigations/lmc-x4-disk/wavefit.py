"""Local nuisance fits and common traveling waves. Time in reduced BJD."""

from clock import (
    ROOT,
    np,
    TWOPI,
    slow,
    orbit,
    blind_period,
    BLOCKS,
    CAMPAIGN,
    phase,
    wrap,
    xray,
    block,
)


def load(name="early"):
    with np.load(ROOT / (name + ".npz")) as a:
        t = 58000 + a["dt"] * 1e-6
        return {
            s: (
                t[a["s"] == s],
                a["flux"][a["s"] == s] * 1.0e-3,
                a["pc"][a["s"] == s] * 1.0e-4,
            )
            for s in np.unique(a["s"]).tolist()
        }


def trig(cycles):
    a = TWOPI * np.asarray(cycles)
    return np.stack((np.cos(a), np.sin(a)), axis=-1).reshape(len(a), -1)


def proj(x):
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, s > s.max() * 1.0e-8]


def subtract(u, y):
    return y - u @ (u.T @ y)


def nuisance(t, c, npc=6, cut=0.33):
    z = (t - t.min()) / (t.max() - t.min())
    m = int(np.floor(2 * cut * np.ptp(t)))
    return np.c_[
        np.cos(np.pi * z[:, None] * np.arange(m + 1)),
        c[:, -npc:] if npc else np.empty((len(t), 0)),
    ]


def ordinary(t, n=6):
    return trig(orbit(t)[:, None] * np.arange(1, n + 1))


def sides(t, phase=None, signs=(1, -1), harm=(1, 2)):
    phi = slow(t) if phase is None else phase
    return trig(
        np.column_stack([k * orbit(t) + sig * phi for sig in signs for k in harm])
    )


def initial(series):
    parts = []
    for s, (t, y, c) in series.items():
        x = proj(nuisance(t, c))
        f = subtract(x, y[:, 0])
        parts.append(np.c_[t, f])
    t, y = np.vstack(parts).T
    return blind_period(t, y, np.ones_like(y), 0.45, 2, 10000)


def column(z):
    return z[::2] + 1j * z[1::2]


def prep(t, f, c, npc=6, cut=0.33):
    z = nuisance(t, c, npc, cut)
    a = ordinary(t)
    x = np.c_[z, a]
    b = np.linalg.lstsq(x, f, rcond=None)[0]
    return column(b[-12:]), f - x @ b, proj(x)


def periodscan(series, n=361):
    # Full grid, projected per-sector constant orbit. Same sampling, both directions.
    freq = np.linspace(1 / 45, 1 / 20, n)
    ans = []
    for s, (t, y, c) in series.items():
        b, r, u = prep(t, y[:, 0], c)
        orb = orbit(t)
        z = []
        for k in (1, 2):
            a = TWOPI * (k * orb[:, None] + t[:, None] * np.r_[freq, -freq])
            x = subtract(u, np.cos(a))
            w = subtract(u, np.sin(a))
            z.append(
                [
                    np.sum(x * x, axis=0),
                    np.sum(w * w, axis=0),
                    np.sum(x * w, axis=0),
                    r @ x,
                    r @ w,
                ]
            )
        ans.append(z)
    xx, ww, xw, xy, wy = np.array(ans).sum(axis=0).transpose(1, 0, 2)
    a = (ww * xy**2 - 2 * xw * xy * wy + xx * wy**2) / (xx * ww - xw * xw)
    return 1 / freq, a.reshape((2, 2, -1))


def vec(z):
    return np.stack((z.real, z.imag), axis=-1).reshape(*z.shape[:-1], -1)


def rotate(delay):
    return np.exp(1j * TWOPI * np.asarray(delay)[..., None] * np.array([1, 1, -1, -1]))


def sector(t, y, c, ap=0, npc=6, cut=0.33, cubic=True, **kwargs):
    o = orbit(t, cubic)
    X = np.c_[nuisance(t, c, npc, cut), trig(o[:, None] * np.arange(1, 7))]
    V = trig(o[:, None] * [1, 2, 1, 2] + slow(t)[:, None] * [1, 1, -1, -1])
    Q = proj(X)
    Z = subtract(Q, V)
    r = subtract(Q, y[:, ap])
    b = column(np.linalg.lstsq(np.c_[X, V], y[:, ap], rcond=None)[0][-20:-8])
    A = abs(b[1])
    return b / A, Z, r / A, A


def solve(q):
    return column(np.linalg.lstsq(q[:, :-1], q[:, -1], rcond=None)[0])


def summary(data, **kw):
    rows = {s: sector(*d, **kw) for s, d in data.items()}
    groups = [
        np.vstack([np.c_[z, r] for s, (b, z, r, A) in rows.items() if block(s) == i])
        for i in sorted({block(s) for s in rows})
    ]
    co = np.array([solve(g) for g in groups])
    return rows, groups, co


def dial(co):
    return phase(co[..., :2] * [1, -1])


def refclock():
    t = np.array([(a + b) * 0.5 for l, h, a, b in BLOCKS])
    return slow(t) - (t - 50075.472) / 30.36


def predictions(co, x):
    # Clock hands give the argument of cos + i sin. A later maximum increases phase.
    y = dial(co)[:8]

    def train(shift):
        return wrap(shift[:, None] + wrap(y - shift[:8, None]).mean(0))

    return np.array([train(x), train(np.zeros_like(x)), train(refclock())])


def trainshape(rows, groups, x):
    # Every coefficient is expressed in units of the ordinary 2nd harmonic.
    # For scalar modulation (1 + a cos S + b sin S), upper sidebands are
    # the stationary coefficients times (a+ib)/2, lower times (a-ib)/2.
    shape = np.mean([b[:2] for s, (b, *_) in rows.items() if block(s) < 8], axis=0)
    k = np.r_[shape, shape] * 0.5
    U = np.stack([vec(k), vec(k * 1j * np.array([1, 1, -1, -1]))], axis=1)
    T = []
    for i, q in enumerate(groups[:8]):
        B = np.array([vec(column(r) * rotate(x[i])) for r in np.eye(8)]).T
        T.append(np.c_[q[:, :-1] @ B, q[:, -1]])
    Z = np.vstack(T)
    b = np.linalg.lstsq(Z[:, :-1] @ U, Z[:, -1], rcond=None)[0]
    return np.array([np.zeros(4, complex), column(U @ b), solve(Z)])


def costs(groups, x, models):
    return np.array(
        [
            np.mean(
                (q[:, -1, None] - q[:, :-1] @ vec(models * rotate(x[i])).T) ** 2, axis=0
            )
            for i, q in enumerate(groups)
        ]
    )


def timing_x(**opts):
    return np.array([xray(i, **opts) for i in range(len(BLOCKS))])
