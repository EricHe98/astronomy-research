"""Signal, amplitude ratios and beat phase at periastron."""

import itertools

import numpy as np
from scipy.linalg import lstsq

P = 41.8050
T0 = 2455103.5490
DIF = 2.176809 - 2.152855 - 1 / P
F = np.array([90.0, 91.0]) / P
# Strong additional modes, O'Leary & Burkart Tables 2 and 3
EXTRA = np.array(
    [
        1.052508,
        0.956821,
        1.722280,
        0.669746,
        1.267786,
        1.124283,
        0.932899,
        0.885050,
        1.698372,
        1.817787,
        0.536266,
        1.640532,
        1.508813,
        1.377281,
        0.618246,
        0.857408,
    ]
)


def wrap(x):
    return (x + 0.5) % 1 - 0.5


def wave(t, dt, f):
    arg = 2 * np.pi * t[:, None] * f
    g = np.sinc(dt[:, None] * f)
    return np.stack([np.cos(arg) * g, -np.sin(arg) * g], -1).reshape(len(t), -1)


def subtract(t, group, x, chunk=5.0, deg=2):
    # Profile out the polynomial per piece on both signal and data.
    out = np.empty_like(x)
    runs = np.flatnonzero(
        np.r_[True, np.diff(group) != 0] | np.r_[True, np.diff(t) > 1.2]
    )
    for a, b in zip(runs, np.r_[runs[1:], len(t)]):
        n = max(1, round((t[b - 1] - t[a]) / chunk))
        edges = a + np.searchsorted(t[a:b], np.linspace(t[a], t[b - 1] + 1.0e-8, n + 1))
        for i, j in itertools.pairwise(edges):
            if i == j:
                continue
            tt = t[i:j] - t[i]
            basis = np.polynomial.legendre.legvander(
                2 * tt / max(tt[-1], 1.0e-6) - 1, deg
            )
            q = np.linalg.qr(basis)[0]
            out[i:j] = x[i:j] - q @ (q.T @ x[i:j])
    return out


def metrics(beta):
    a, b = beta[:4:2] + 1j * beta[1:4:2]
    return np.r_[
        abs(a),
        abs(b),
        np.angle(a) / (2 * np.pi),
        np.angle(b) / (2 * np.pi),
        np.angle(b / a) / (2 * np.pi),
        abs(b / a),
    ]


def fit(
    d, cut=0.08, raw=False, chunk=5.0, deg=2, extra=EXTRA, f=F, period=P, details=False
):
    t, y, alt, dt, g = d.T
    use = np.abs(wrap(t / period)) >= cut
    t, flux, dt, g = [v[use] for v in (t, alt if raw else y, dt, g)]
    freq = np.r_[f, extra]
    mat = subtract(t, g, np.column_stack([flux, wave(t, dt, freq)]), chunk, deg)
    y = mat[:, 0]
    x = mat[:, 1:]
    ok = np.ones(len(y), bool)
    for j in range(3):
        coef = lstsq(x[ok], y[ok], lapack_driver="gelsy")[0]
        resid = y - x @ coef
        if j != 2:
            ok = abs(resid) < 7 * 1.4826 * np.median(abs(resid))
    est = metrics(coef)
    if details:
        return est, t, g, x, y, coef, resid, ok, dt
    return est


def blind(d):
    from astropy.timeseries import LombScargle

    t, y, _, dt, g = d.T
    ok = np.abs(wrap(t / P)) >= 0.08
    t, y, g, dt = [x[ok] for x in (t, y, g, dt)]
    z = subtract(t, g, y)
    freq = np.linspace(1.8, 2.5, 14001)
    best = []
    for j in range(2):
        p = LombScargle(t, z).power(freq)
        best.append(freq[p.argmax()])
        x = subtract(t, g, wave(t, dt, np.array(best)))
        z = subtract(t, g, y) - x @ np.linalg.lstsq(x, subtract(t, g, y), rcond=None)[0]
    return np.sort(best)


def se(d, days=5, **kwargs):
    est, t, g, x, y, _c, _r, ok, _dt = fit(d, details=True, **kwargs)
    x, t, g = [v[ok] for v in (x, t, g)]
    out = []
    for offset in [0, 0.5]:
        groups = np.column_stack([g, np.floor((t - t[0]) / days + offset)])
        ids = np.unique(groups, axis=0, return_inverse=True)[1]
        # evaluate all leave-block-out fits by downdating sufficient statistics
        xx = x.T @ x
        xy = x.T @ y[ok]
        arr = []
        for k in np.unique(ids):
            u = ids == k
            if sum(u) < 3:
                continue
            m = x[u]
            b = np.linalg.solve(xx - m.T @ m, xy - m.T @ y[ok][u])
            a = metrics(b) - est
            a[2:5] = wrap(a[2:5])
            arr.append(a)
        out.append(np.std(arr, axis=0) * np.sqrt(len(arr) - 1))
    return np.max(out, axis=0)
