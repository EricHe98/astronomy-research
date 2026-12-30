"""Condense the aligned data without fitting the target orbit."""

import numpy as np
from spectra import CK, common, template, prepare, rotation, ccf, V
from tracks import VEL, peak, fit, signal
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

BANDS = {
    "APOGEE": [(15120, 15820), (15820, 16450), (16450, 16970)],
    "NEID": [(4300, 5100), (5100, 5900), (5900, 6850)],
}


def makebank(x, t, spin, lsf, vel=VEL, g=4.5):
    z = np.arange(x[0] - 400, x[-1] + 401)
    a = template(z, t, g, spin, lsf)
    return a[(x[None, :] - z[0] - vel[:, None]).astype(int)]


def compress(x, y, ew, pw, t, spin, ir, model=True, va=None):
    # Constant spectral components incur no penalty. Optionally let the
    # bright star's velocity, line depth and width vary in each exposure.
    lsf = 5.7 if ir else 1.35
    fac = np.sqrt(pw)
    bank = makebank(x, t, spin, lsf, g=3.5 if t == 6200 else 4.5) * fac
    data = y * fac
    if model:
        if va is None:
            n, d = ccf(x, np.average(y, weights=ew, axis=0), pw, 6200, 3.5, 34, lsf)
            va = peak(V, n / np.sqrt(d))
        ref = makebank(x, 6200, 34, lsf, np.rint(va) + np.array([-5.0, 0.0, 5.0]), 3.5)
        broad = makebank(x, 6200, 40, lsf, np.rint(va) + np.array([0.0]), 3.5)
        q = np.linalg.qr(
            np.vstack([np.ones(len(x)), ref, broad]).T * fac[:, None], mode="reduced"
        )[0]
        data -= (data @ q) @ q.T
        bank -= (bank @ q) @ q.T
    n = data @ bank.T
    gram = bank @ bank.T
    return (n, gram, ew)


def empirical(grid, name="HD 219134"):
    m, x, y, w = prepare(name)
    n, d = ccf(x, y[0], w[0], lsf=1.35)
    va = peak(V, n / np.sqrt(d))
    f = fftconvolve(y[0], rotation(np.arange(-30, 31), 10), mode="same")
    return np.interp(grid + va, x, f)


def test_field(name, ir, spin=10, t=4800):
    m, x, y, w = prepare(name)
    u = signal(m[:, 0])
    p = []
    a = []
    num = []
    for l, h in BANDS["APOGEE" if ir else "NEID"]:
        g, v, e, s = common(x, y, w, l, h)
        num.append(len(g))
        n, d = ccf(
            g, np.average(v, weights=e, axis=0), s, 6200, 3.5, 34, 5.7 if ir else 1.35
        )
        va = peak(V, n / np.sqrt(d))
        base = compress(g, v, e, s, t, spin, ir, va=va)
        p.append(base)
        z = np.arange(g[0] - 100, g[-1] + 101)
        q = template(z, 4500, 4.5, 10, 5.7) if ir else empirical(z)
        inj = np.array(
            [np.interp(g - ((19 if not ir else -24) + 27 * b), z, q) for b in u]
        )
        # Real or mismatched spectrum added before nuisance subtraction.
        a.append(compress(g, inj, e, s, t, spin, ir, va=va))
    print(name, num, flush=True)
    return m, p, [z[0] for z in a]
