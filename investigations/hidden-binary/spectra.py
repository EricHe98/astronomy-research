"""Topocentric vacuum spectra to barycentric cross-correlations."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter, maximum_filter1d
from scipy.signal import correlate, fftconvolve
from functools import lru_cache
from obtain import C, ph, WAVE, catalog

CK = 299792.458
P = 3.849363145
TC = 2455005.925555
V = np.arange(-240.0, 241.0)
BENCH = {
    "6131659": (17.52782741, 2454833 + 127.042190),
    "4285087": (4.48603142, 2454833 + 133.450881),
}


def phase(bjd, name="4"):
    p, t = BENCH.get(name, (P, TC))
    return ((np.asarray(bjd) - t) / p) % 1


def rotation(v, vsini, limb=0.6):
    if not vsini:
        return (v == 0).astype(float)
    z = np.maximum(0, 1 - (v / vsini) ** 2)
    r = 2 * (1 - limb) * np.sqrt(z) + np.pi * limb * z / 2
    return r / r.sum()


@lru_cache(maxsize=16)
def surface(t, g):
    from astropy.io import fits

    wave = fits.getdata(C / WAVE).astype(float)
    flux = fits.getdata(C / ph(t, g)).astype(float)
    assert len(wave) == len(flux) and np.all(np.diff(wave) > 0)
    return CK * np.log(wave), flux


def template(log, t=4800, g=4.5, spin=0, lsf=5.7, high=85):
    # 1 km/s log grid plus generous margins.
    w, f = surface(t, g)
    z = np.arange(np.floor(log[0]) - 600, np.ceil(log[-1]) + 601)
    y = gaussian_filter1d(np.interp(z, w, f), lsf)
    y = fftconvolve(y, rotation(np.arange(-75, 76), spin), mode="same")
    c = gaussian_filter1d(y, high)
    return np.interp(log, z, y / c - 1)


def bary(h, site):
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers
    import astropy.units as u

    iers.conf.auto_download = False
    loc = EarthLocation.from_geodetic(*site)
    xy = SkyCoord(float(h["RA"]), float(h["DEC"]), unit="deg")
    time = Time(h["JD-MID"], format="jd", scale="utc", location=loc)
    return (time.tdb + time.light_travel_time(xy)).jd, xy.radial_velocity_correction(
        obstime=time
    ).to_value(u.km / u.s)


def infrared(r):
    from astropy.io import fits

    with fits.open(C / r.path.split("/")[-1]) as h:
        hdr = h[0].header
        assert hdr["OBJID"].strip() == r.star and hdr["TELESCOP"] == "apo25m"
        bjd, vc = bary(hdr, (-105.8203, 32.7803, 2788))
        f, e, mask, w, sky, _, trans = [x.data[:, ::-1].astype(float) for x in h[1:8]]
        # Reject low-byte reduction failures, high persistence, sky and telluric flags.
        bad = (mask.astype(int) & (0xFF | 0x200 | 0xF000)) != 0
        ok = (
            (~bad)
            & (trans > 0.96)
            & (e > 0)
            & (f > 0)
            & np.isfinite(f + e + w + sky + trans)
        )
        for j in range(3):
            if ok[j].sum() < 200:
                ok[j] = False
                continue
            ok[j] &= (e[j] < 3 * np.median(e[j][ok[j]])) & (
                sky[j] < 3 * np.median(sky[j][ok[j]])
            )
        x = CK * np.log(w) + CK * np.log1p(vc / CK)
        return bjd, vc, hdr["EXPTIME"], x, f, e, ok


def detrend(lam, f, e, keep, high=85):
    step = np.median(np.diff(lam))
    # Interpolate over bad pixels only for the continuum. No weight in the correlation.
    good = np.flatnonzero(keep)
    v = np.interp(np.arange(len(f)), good, f[good])
    m = median_filter(v, size=15)
    bad = (v - m) > np.maximum(6 * e, 0.12 * m)
    good = np.flatnonzero(keep & ~bad)
    z = np.interp(np.arange(len(f)), good, f[good])
    c = gaussian_filter1d(z, high / step)
    u = z / c - 1
    wt = np.where(keep & ~bad, (c / np.maximum(e, 1e-12)) ** 2, 0)
    wt[:24] = wt[-24:] = 0
    wt = np.minimum(wt, 3 * np.median(wt[wt > 0]))
    return u, wt


def ccf(x, r, w, t=4800, g=4.5, spin=0, lsf=5.7, high=85):
    # Scatter native data linearly to adjacent 1 km/s nodes instead of
    # counting oversampled flux as independent observations.
    grid = np.arange(np.floor(x[0]), np.ceil(x[-1]) + 1)
    q = x - grid[0]
    j = np.minimum(q.astype(int), len(grid) - 2)
    p = q - j

    def scatter(a):
        return np.bincount(j, weights=(1 - p) * a, minlength=len(grid)) + np.bincount(
            j + 1, weights=p * a, minlength=len(grid)
        )

    z = template(np.arange(grid[0] - 240, grid[-1] + 241), t, g, spin, lsf, high)
    cross = lambda a, b: correlate(a, b, mode="valid", method="fft")[::-1]
    return cross(z, scatter(w * r)), cross(z * z, scatter(w))


def bench():
    rows = []
    for name in BENCH:
        d = catalog()
        for r in d[d.target == name].itertuples():
            b, vc, exp, x, f, e, o = infrared(r)
            m = np.array(
                [ccf(a, *detrend(a, z, s, k), t=5200) for a, z, s, k in zip(x, f, e, o)]
            )
            n, w = m.sum(axis=0)
            rows.append((int(name), b, vc, exp, o.sum(), n / np.sqrt(w)))
    return np.array([row[:-1] for row in rows]), np.array([row[-1] for row in rows])


def orbit_grid(B, S, name, paired=False):
    x = B[:, 0] == int(name)
    b = B[x, 1]
    h = S[x].copy()
    h /= np.maximum(h.max(axis=1)[:, None], 1)
    y = h - h.mean(axis=0)
    u = -np.sin(2 * np.pi * phase(b, name))
    # One signed velocity track at a time, no published amplitude or zero point.
    k = np.arange(-185.0, 186.0)
    systemic = np.arange(-125.0, 126.0)
    score = np.zeros((len(k), len(systemic)))
    for j, s in enumerate(u):
        score += np.interp(systemic[None, :] + k[:, None] * s, V, y[j], left=0, right=0)
    best = []
    for m in [k > 5, k < -5]:
        i, j = np.unravel_index(
            np.where(m[:, None], score, -np.inf).argmax(), score.shape
        )
        best.append([k[i], systemic[j], score[i, j]])
    if paired:
        # Require both stars to share the systemic velocity in this diagnostic.
        j = np.argmax(score[k > 5].max(axis=0) + score[k < -5].max(axis=0))
        best = [
            [k[m][np.argmax(score[m, j])], systemic[j], score[m, j].max()]
            for m in [k > 5, k < -5]
        ]
    return np.array(best)


def optical(r):
    from astropy.io import fits

    with fits.open(C / r.path.split("/")[-1]) as h:
        hd = h[0].header
        assert hd["QOBJECT"] == r.star and h[18].name == "SCIFLUXSTITCH"
        # Order numbers run red to blue. Aggregate over the selected wavelength range.
        ix = np.where((h[7].data[:, 4608] > 4300) & (h[7].data[:, 4608] < 6850))[0]

        def med(key):
            return np.median([hd[f"{key}{173-j:03d}"] for j in ix])

        b, vc = med("SSBJD"), med("SSBRV")
        w = h[20].data
        n = (w > 4250) & (w < 6900)
        w = w[n].astype(float)
        f = h[18].data[n].astype(float)
        var = h[19].data[n].astype(float)
        e = np.sqrt(np.abs(var))
        ok = (f > 0) & (var > 0) & np.isfinite(f + e)
        # Veto modeled telluric troughs, even if they are near order boundaries.
        tx = h[7].data[h[10].data[:, :, 0] < 0.992]
        tx = tx[(tx > 4250) & (tx < 6900)]
        bad = np.zeros(len(w) + 1, bool)
        bad[np.searchsorted(w, tx)] = True
        ok &= ~maximum_filter1d(bad[:-1], size=9)
        for a, d in [
            (4330, 4355),
            (4850, 4878),
            (5569, 5586),
            (5883, 5904),
            (6296, 6307),
            (6359, 6369),
            (6550, 6581),
        ]:
            ok &= ~((w > a) & (w < d))
        x = CK * np.log(w) + CK * np.log1p(vc / CK)
        return b, vc, float(hd["EXPTIME"]), x, f, e, ok, h[12].header["CCFRVSUM"]


def align(x, f, e, ok, grid):
    if ok.sum() < 200:
        return np.zeros(len(grid)), np.zeros(len(grid))
    r, weight = detrend(x, f, e, ok)
    w = np.interp(grid, x, weight, left=0, right=0)
    w[np.interp(grid, x, (weight > 0).astype(float), left=0, right=0) < 0.99999] = 0
    return np.interp(grid, x, r), w


def prepare(name, inst=None, redo=False):
    file = C / f"aligned-{name}-{inst}.npz"
    if file.exists() and not redo:
        with np.load(file) as d:
            return tuple(d[k] for k in ("meta", "grid", "y", "w"))
    d = catalog()
    rows = d[d.target == name]
    if inst:
        rows = rows[rows.instrument == inst]
    assert rows.instrument.nunique() == 1
    ir = rows.iloc[0].instrument == "APOGEE"
    grid = np.arange(
        np.ceil(CK * np.log(15120 if ir else 4300)),
        CK * np.log(16970 if ir else 6850),
        3 if ir else 1,
    )
    meta = []
    y = []
    w = []
    for r in rows.itertuples():
        if ir:
            b, vc, exp, x, f, e, ok = infrared(r)
            rv = np.nan
            a = np.array([align(*g, grid) for g in zip(x, f, e, ok)])
            wt = a[:, 1].sum(axis=0)
            flux = np.sum(a[:, 0] * (a[:, 1] > 0), axis=0)
        else:
            b, vc, exp, x, f, e, ok, rv = optical(r)
            flux, wt = align(x, f, e, ok, grid)
        meta.append([b, vc, exp, rv, np.sqrt(np.median(wt[wt > 0])), (wt > 0).sum()])
        y.append(flux)
        w.append(wt)
    a = np.argsort(np.array(meta)[:, 0])
    meta, y, w = [np.asarray(z)[a] for z in [meta, y, w]]
    np.savez(file, meta=meta, grid=grid, y=y, w=w)
    return meta, grid, y, w


def common(grid, flux, weights, lo, hi):
    # Exact separable weights for profiling a free stationary spectrum.
    # Use NO interpolated gap pixels. All epochs contribute at every retained wavelength.
    band = (grid >= CK * np.log(lo)) & (grid < CK * np.log(hi))
    used = (weights[:, band] > 0).sum(axis=1) >= 400
    assert used.sum() >= 3
    ok = band & (weights[used].min(axis=0) > 0)
    assert ok.sum() > 200
    w = weights[:, ok]
    sig = np.where(used, np.median(w, axis=1), 0)
    wpix = np.median(w[used] / sig[used, None], axis=0)
    # Cap pixel and exposure leverage.
    return (
        grid[ok],
        flux[:, ok],
        np.minimum(sig, 3 * np.median(sig[used])),
        np.minimum(wpix, 3),
    )


def standards():
    rows = []
    for name in catalog().query("group=='template'").target:
        m, x, f, w = prepare(name)
        n, d = ccf(x, f[0], w[0], lsf=1.35)
        from tracks import peak

        rows.append([*m[0], peak(V, n / np.sqrt(d))])
    return np.array(rows)
