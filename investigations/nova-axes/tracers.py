"""Equal-night spectral comparisons, including the DK94 wavelength region."""

import numpy as np
from lines import CVEL
from scipy.ndimage import gaussian_filter1d


def source(key, v):
    from astropy.io import fits
    from obtain import eso

    with fits.open(eso(key)) as h:
        x = h[1].data[0]
        w = x["WAVE"] * (1 + v / CVEL)
        f = x["FLUX_REDUCED"]
        ok = (f > 0) & np.isfinite(f) & (x["ERR_REDUCED"] > 0)
        if "QUAL_REDUCED" in h[1].columns.names:
            ok &= x["QUAL_REDUCED"] == 0
        return w[ok], f[ok], CVEL / h[0].header["SPEC_RES"]


def band(spec, g):
    w, f, res = spec
    assert res < 12 and w[0] < g[0] and w[-1] > g[-1]
    z = np.interp(g, w, f)
    z = np.clip(z / np.median(z), 0.35, 1.15)
    s = np.sqrt(12**2 - res**2) / 2.355
    return np.clip(gaussian_filter1d(z, s) / gaussian_filter1d(z, 70) - 1, -0.45, 0.07)


def reference_fit(targets, temp, mask):
    # Keep the same *observed* pixels for each trial and restrict the template
    # to them before subtracting means and normalizing. No zero-fill.
    d = np.arange(-180, 121)
    a = np.flatnonzero(mask)
    B = temp[a[None, :] - d[:, None]]
    B -= B.mean(1)[:, None]
    Y = targets[:, mask]
    Y -= Y.mean(1)[:, None]
    C = (Y / np.linalg.norm(Y, axis=1)[:, None]) @ (B / np.linalg.norm(B, axis=1)[:, None]).T
    out = []
    for r in C:
        i = r.argmax()
        if 0 < i < len(r) - 1:
            l, m, h = r[i - 1 : i + 2]
            u = 0.5 * (l - h) / (l + h - 2 * m)
        else:
            u = 0
        out.append([d[i] + u, r[i]])
    return np.array(out)


REFS = ["ADP.2021-08-29T17:14:32.447", "ADP.2020-08-04T15:12:15.913"]
REFSHIFT = [-28.0, 27.0]  # approximate zero points from the 6162.17 A line


def test_bands(ledger):
    # Control uses the other giant, sampled on the real dates with a 17.5 km/s
    # sine, diluted to 60% contrast with noise typical of the target.
    rng = np.random.default_rng(4174)
    subset = [r for r in ledger if not r[4]]
    raw = [source(r[0], r[3]) for r in subset]
    pool = [source(k, d) for k, d in zip(REFS, REFSHIFT)]
    t = np.array([r[2] for r in subset])
    sin = np.sin(2 * np.pi * (t - 45043.54) / 453.6)
    target = -39 + 17.5 * sin
    results = []
    for c, width in [(5190, 22.5), (5200, 22.5), (6125, 125), (6415, 85), (6695, 95)]:
        n = int(CVEL * width / c) + 410
        g = c * np.exp(np.arange(-n, n + 1) / CVEL)
        y = np.array([band(x, g) for x in raw])
        templates = [band(q, g) for q in pool]
        for drop in [2.5, 0.0, 4.0] if c < 5500 else [0.0]:
            mask = (abs(g - c) < width) & (abs(g - 5197.6) >= drop)
            r = []
            for j, temp in enumerate(templates):
                sig = np.array(
                    [
                        0.6 * np.interp(np.arange(len(g)) - u, np.arange(len(g)), templates[1 - j])
                        for u in target
                    ]
                )
                sim = sig + rng.normal(
                    0, 1 / np.minimum(100, np.array([r[5] for r in subset]))[:, None], size=y.shape
                )
                r.append(np.column_stack([reference_fit(z, temp, mask) for z in [y, sim]]))
            results.append(r)
    return np.array(results)


def mag(ledger):
    subset = [r for r in ledger if not r[4]]
    raw = [source(r[0], r[3]) for r in subset]
    pool = [source(k, d) for k, d in zip(REFS, REFSHIFT)]
    g = 5195 * np.exp(np.arange(-3000, 3001) / CVEL)
    y = np.array([band(x, g) for x in raw])
    templates = [band(q, g) for q in pool]
    keep = abs(g - 5197.6) > 2.5
    mg = np.array([5167.321, 5172.684, 5183.604])
    r = np.min(abs(g[:, None] - mg), axis=1)
    a = (abs(g - 5190) < 22.5) & keep
    b = (abs(g - 5200) < 22.5) & keep
    masks = [a & (r > 2.5), b & (r > 2.5), a & (r < 2.5), b & (r < 2.5)]
    masks.extend([(abs(g - c) < 2.5) for c in mg])
    masks.extend([a & (abs(g - c) > 2.5) for c in mg])
    masks.extend([keep & (g > c) & (g < c + 10) for c in (5167.5, 5177.5, 5187.5, 5197.5, 5207.5)])
    results = [[reference_fit(y, temp, m) for temp in templates] for m in masks]
    return np.array(results)


REST = [5167.321, 5172.684, 5183.604, 6162.17, 6439.075, 6493.781, 6717.681]
VV = np.arange(-140, 65, 2)


def cores(ledger):
    rows = []
    for r in ledger:
        if r[4]:
            continue
        w, f, _ = source(r[0], r[3])
        row = []
        for c in REST:
            z = np.interp(c * (1 + VV / CVEL), w, f)
            row.append(z / np.median(z[(VV < -100) | (VV > 20)]))
        rows.append(row)
    return np.array(rows)


def trough(y):
    z = gaussian_filter1d(y, 2.0, axis=-1)
    m = (VV >= -85) & (VV <= 5)
    return VV[m][z[..., m].argmin(-1)]


def region(ledger):
    """Median across nights, relative to each exposure's median in this region."""
    g = np.linspace(5160, 5220, 1201)
    nights = {}
    for key, _, date, v, skip, *_ in ledger:
        if not skip:
            w, f, _ = source(key, v)
            assert w[0] < g[0] and w[-1] > g[-1]
            y = np.interp(g, w, f)
            nights.setdefault(int(date), []).append(y / np.median(y))
    return np.array([g, np.median([np.median(s, axis=0) for s in nights.values()], axis=0)])


def shape_coordinates(y):
    """Smooth line-shape coefficients. Ignore continuum, slope and depth."""
    x = np.linspace(-1, 1, y.shape[-1])
    q, r = np.linalg.qr(np.polynomial.legendre.legvander(x, 7))
    # Orient the basis deterministically, independent of the QR implementation.
    z = y @ (q * np.sign(np.diag(r)))[:, 2:]
    return z / np.linalg.norm(z, axis=-1, keepdims=True)


def compressed_shapes(records, corrections):
    """Record six numbers per ARAS line, not spectra."""
    grid = np.array(REST)[:, None] * (1 + VV[abs(VV + 40) <= 45] / CVEL)
    out = []
    for (wave, f, _), dv in zip(records, corrections, strict=True):
        z = np.interp(grid, wave * (1 + dv / CVEL), f, left=np.nan, right=np.nan)
        assert np.isfinite(z).all()
        out.append(shape_coordinates(z))
    return np.stack(out)
