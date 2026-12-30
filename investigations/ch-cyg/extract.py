"""Differential red absorption velocities with atmospheric and header checks."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate
from astropy.utils import iers
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy.io import fits
from obtain import sample, download, C
from hashlib import sha256
import csv

iers.conf.auto_download = False
iers.conf.auto_max_age = None
POS = {
    "tcrb": (239.8757, 25.9202),
    "egand": (11.155, 40.6793),
    "chcyg": (291.1378, 50.2414),
}
LIGHT = 299792.458
# Approximate positions suffice for the small topocentric velocity term.
SITES = {
    "OHP-FR": (5.71, 43.93),
    "ANT-FR": (3.0, 46.0),
    "OBE-FR": (3.0, 46.0),
    "TRS-FR": (3.0, 46.0),
    "ORS-FR": (1.1, 49.45),
    "MTP-US": (-119.1, 34.8),
    "MRO-CA": (-76.5, 45),
    "OTO-FR": (5.0, 45.0),
    "CHE-FR": (1.5, 48.0),
    "CAS-FR": (2.4, 44.0),
    "KOL-SK": (22.0, 49.0),
    "WCO-UK": (-2.0, 53.0),
    "MAR-AU": (145.0, -37.0),
    "DUR-FR": (2.0, 44.0),
    "SMM-SP": (-4.0, 39.0),
    "MAD-SP": (-3.7, 40.0),
}
BANDS = [(6005, 6240), (6340, 6500), (6615, 6790)]
AIR = [(6276, 6308), (6865, 6898)]


def records(star):
    rows = sample(star)
    target = SkyCoord(*POS[star], unit="deg")
    headers = []
    data = []
    for r in rows:
        p = download(r)
        f, h = fits.getdata(p, header=True)
        t = float(h.get("JD-MID", r[0] + 2400000))
        assert abs(t - 2400000 - r[0]) < 0.012, (r, t)
        assert star in h["OBJNAME"].replace(" ", "").lower(), (star, h.get("OBJNAME"))
        w = h["CRVAL1"] + (np.arange(len(f)) + 1 - h.get("CRPIX1", 1)) * h["CDELT1"]
        ok = np.isfinite(f)
        assert ok.mean() > 0.95 and len(f.shape) == 1
        data.append((w[ok], f[ok].astype(float)))
        headers.append(
            [
                r[-1],
                r[1],
                r[2],
                r[3],
                t - 2400000,
                h.get("BSS_VHEL", 0),
                h.get("BSS_INST", ""),
                sha256(p.read_bytes()).hexdigest(),
            ]
        )
    lon, lat = np.array([SITES[r[2]] for r in rows]).T
    times = Time(
        [h[4] + 2400000 for h in headers],
        format="jd",
        scale="utc",
        location=EarthLocation.from_geodetic(lon, lat),
    )
    earth = target.radial_velocity_correction(
        kind="heliocentric", obstime=times
    ).to_value("km/s")
    return data, headers, earth, np.array([h[5] for h in headers], float)


def window(rec, band, vel, step=1):
    a, b = band
    grid = a * np.exp(np.arange(0, LIGHT * np.log(b / a), step) / LIGHT)
    out = []
    for (w, f), v in zip(rec, vel):
        z = np.interp(grid / (1 + v / LIGHT), w, f)
        cont = gaussian_filter1d(z, 120 / step)
        hi = np.clip(z / np.maximum(cont, 0.01 * np.median(z)) - 1, -0.75, 0.20)
        out.append(gaussian_filter1d(hi, 3 / step) - gaussian_filter1d(hi, 64 / step))
    return np.array(out)


def lag(y, ref, maxmove=65):
    idx = len(ref) - 1
    cc = correlate(y, ref, mode="full", method="fft")[idx - maxmove : idx + maxmove + 1]
    cc = cc / np.sqrt((y @ y) * (ref @ ref))
    j = cc.argmax()
    if j == 0 or j == len(cc) - 1:
        return j - maxmove, cc[j]
    peak = j + 0.5 * (cc[j + 1] - cc[j - 1]) / (2 * cc[j] - cc[j + 1] - cc[j - 1])
    return peak - maxmove, cc[j]


def relative(a):
    center = np.median(a, axis=0)
    x = np.arange(len(center))
    for _ in range(3):
        rv, quality = np.array([lag(y, center) for y in a]).T
        rv -= np.median(rv)
        center = np.median([np.interp(x + v, x, z) for v, z in zip(rv, a)], axis=0)
    return rv, quality


def separate(rec, earth, bss, rv, air, band):
    """Fit moving stellar and terrestrial absorption in the terrestrial frame."""
    a = window(rec, band, -bss)
    x = np.arange(a.shape[1])

    def shift(rows, v):
        return np.array([np.interp(x + dv, x, z) for dv, z in zip(v, rows)])

    def predict(template, velocity):
        return shift([template] * len(rv), -velocity)

    st = rv - earth
    # A single atmosphere can vary in depth, as can the stellar template.
    b = air.copy()
    at = np.median(shift(a, b), 0)
    s = np.zeros_like(a)
    for _ in range(8):
        star = np.median(shift(a - predict(at, b), st), 0)
        g, w = predict(star, st), predict(at, b)
        X = np.stack((g, w), axis=-1)
        weight = (np.linalg.pinv(X) @ a[:, :, None])[:, :, 0]
        s = weight[:, :1] * g
        z = a - s
        at = np.median(shift(z, b) / np.maximum(0.45, weight[:, 1:2]), axis=0)
        lagged = np.array([lag(y, at) for y in z])
        b = lagged[:, 0] - np.median(lagged[:, 0])
    return b, lagged[:, 1]


def injected(data, earth, bss, t):
    from velocities import short

    # Shift only the stellar windows. Keep the B band and earth correction fixed.
    change = short(t)
    return np.column_stack(
        [relative(window(data, b, earth - bss + change))[0] for b in BANDS]
    )


def solve(star, save=True):
    data, h, earth, bss = records(star)
    print(star, len(data), "header", np.percentile(earth - bss, [0, 25, 50, 75, 100]))
    air = np.column_stack([np.stack(relative(window(data, b, -bss)), 1) for b in AIR])
    rv = np.column_stack(
        [np.stack(relative(window(data, b, earth - bss)), 1) for b in BANDS]
    )
    vs = np.median(rv[:, ::2], axis=1)
    ref, q = separate(data, earth, bss, vs, air[:, 2], (6850, 6900))
    hjd = Time([r[4] + 2400000 for r in h], format="jd", scale="utc")
    sky = SkyCoord(*POS[star], unit="deg")
    t = (
        hjd.jd
        - 2400000
        + hjd.light_travel_time(
            sky,
            kind="heliocentric",
            location=EarthLocation.from_geocentric(0, 0, 0, unit="m"),
        ).value
    )
    fake = injected(data, earth, bss, t)
    zref, _ = separate(
        data, earth, bss, np.median(fake, axis=1), air[:, 2], (6850, 6900)
    )
    a = np.column_stack([earth, air, rv, ref, q, t, np.median(fake, axis=1) - zref])
    if save:
        with open(C / (star + ".csv"), "w", encoding="utf8", newline="") as f:
            out = csv.writer(f)
            out.writerow(
                [
                    "name",
                    "obs",
                    "site",
                    "R",
                    "jd",
                    "bss",
                    "instrument",
                    "sha",
                    "earth",
                    "air1",
                    "r1",
                    "air2",
                    "r2",
                    "v1",
                    "q1",
                    "v2",
                    "q2",
                    "v3",
                    "q3",
                    "ref",
                    "qref",
                    "hjd",
                    "added",
                ]
            )
            out.writerows([*m, *z] for m, z in zip(h, a))
    return h, a
