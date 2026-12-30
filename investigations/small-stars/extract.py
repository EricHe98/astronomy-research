"""Topocentric vacuum spectra to barycentric cross-correlations."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import correlate, fftconvolve
from functools import lru_cache
from obtain import C, ph, WAVE, visits

CK = 299792.458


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
        assert hdr["OBJID"].strip() == r.obj and hdr["TELESCOP"] == "apo25m"
        if np.isfinite(r.jd):
            assert abs(r.jd - hdr["JD-MID"]) < 0.002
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


def prep(k, group):
    out = []
    for r in visits().query("KIC==@k and group==@group").itertuples():
        b, vc, exp, x, f, e, o = infrared(r)
        bands = []
        for a, z, s, mask in zip(x, f, e, o):
            assert np.all(np.diff(a) > 0)
            if mask.sum() >= 256:
                d, w = detrend(a, z, s, mask)
            else:
                d, w = np.zeros_like(a), np.zeros_like(a)
            bands.append((a, d, w))
        out.append(([b, vc, int(r.path.split("/")[2]), int(r.path[-8:-5]), exp], bands))
    assert out
    meta, bands = zip(*out)
    return np.array(meta), list(bands)


def correlation(bands, t=5200, g=4.5, spin=8):
    c = np.array([[ccf(*b, t=t, g=g, spin=spin) for b in night] for night in bands])
    return c[:, :, 0] / np.sqrt(np.maximum(c[:, :, 1], 1e-12))


def raw(gr):
    for k in visits().query("group==@gr").KIC.unique():
        m, b = prep(k, gr)
        np.savez_compressed(C / f"pixels-{k}-{gr}", meta=m, bands=np.array(b))
        print(k, gr, len(m), flush=True)


def pixels(k, gr):
    with np.load(C / f"pixels-{k}-{gr}.npz") as a:
        return a["meta"], a["bands"]


if __name__ == "__main__":
    import sys

    for gr in sys.argv[1:]:
        raw(gr)


# Compact replay inputs. Retain only high-passed spectra, not FITS products.
def package():
    from lines import TARGET

    a, b = zip(*(pixels(TARGET, s) for s in ("fit", "reserve")))
    m, b = np.concatenate(a), np.concatenate(b)
    x, y, w = b.transpose(2, 0, 1, 3)
    origin = np.floor(x.min(axis=(0, 2)))[None, :, None]
    # Delta encode the logarithmic wavelength solution to 1 m/s.
    dx = np.rint((x - origin) * 1000).astype("i4")
    slope = np.rint(np.mean(np.diff(dx, axis=2), axis=2)).astype("i4")
    step = np.diff(dx, axis=2) - slope[:, :, None]
    assert np.max(abs(step)) < 32768
    np.savez_compressed(
        "science",
        m=m,
        origin=origin,
        x0=dx[:, :, 0],
        slope=slope,
        dx=step.astype("i2"),
        y=y.astype("f4"),
        w=w.astype("f4"),
    )
    temperatures = [
        (3700, 4.5),
        (3900, 4.5),
        (4200, 4.5),
        (4500, 4.5),
        (4800, 4.5),
        (5200, 4.5),
        (5500, 4.5),
        (5800, 4.5),
        (6200, 4),
        (6600, 4),
        (7000, 4),
        (7400, 4),
    ]
    a = np.floor(x.min()) - 930
    z = np.arange(a, np.ceil(x.max()) + 931)
    data = {}
    for t, g in temperatures:
        wave, flux = surface(t, g)
        data[str(t)] = gaussian_filter1d(np.interp(z, wave, flux), 5.7).astype("f4")
    np.savez_compressed("models", start=a, **data)


@lru_cache(None)
def small():
    with np.load("science.npz") as d:
        x = (
            d["origin"]
            + np.cumsum(
                np.concatenate(
                    [d["x0"][:, :, None], d["dx"] + d["slope"][:, :, None]], axis=-1
                ),
                axis=2,
            )
            / 1000
        )
        return d["m"], np.stack([x, d["y"], d["w"]], axis=2)


@lru_cache(24)
def smooth(t, spin):
    with np.load("models.npz") as d:
        y = d[str(t)].astype(float)
        z = np.arange(len(y)) + d["start"]
    y = fftconvolve(y, rotation(np.arange(-75, 76), spin), mode="same")
    return z, y / gaussian_filter1d(y, 85) - 1


def library(log, t, g, spin):
    assert g == (4 if t >= 6200 else 4.5)
    x, y = smooth(t, spin)
    assert log[0] >= x[0] + 400 and log[-1] <= x[-1] - 400
    return np.interp(log, x, y)
