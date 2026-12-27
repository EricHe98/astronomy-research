"""Directions measured independently of the sky orbit. East of north, modulo 180."""

import numpy as np
from scipy.ndimage import map_coordinates


def cutouts():
    from hashlib import sha256

    from astropy.io import fits
    from obtain import CHANDRA, HST, image_path

    stamps = []
    plates = []
    events = []
    digests = {}
    for k in HST + CHANDRA:
        p = image_path(k)
        digests[str(k)] = sha256(p.read_bytes()).hexdigest()
        with fits.open(p) as h:
            if k in HST:
                z = h["SCI"].data
                a = h["SCI"].header
                y, x = np.unravel_index(np.nanargmax(z), z.shape)
                cd = np.array([[a[f"CD{i}_{j}"] for j in (1, 2)] for i in (1, 2)]) * 3600
                ra, dec = (
                    np.array([a["CRVAL1"], a["CRVAL2"]])
                    + cd @ np.array([x + 1 - a["CRPIX1"], y + 1 - a["CRPIX2"]]) / 3600
                )
                assert (
                    abs(ra - (267.55484 if k in HST[:4] else 267.55267)) < 0.001
                    and abs(dec - (-6.708 if k in HST[:4] else -6.791)) < 0.003
                )
                stamps.append(z[y - 21 : y + 22, x - 21 : x + 22].astype(float))
                plates.append(cd)
            else:
                a = h[1].header
                d = h[1].data
                assert a["TCTYP11"] == "RA---TAN" and a["TCTYP12"] == "DEC--TAN"
                x = (d["X"].astype(float) - a["TCRPX11"]) * a["TCDLT11"] * 3600 - (
                    a["RA_TARG"] - a["TCRVL11"]
                ) * 3600 * np.cos(np.deg2rad(a["DEC_TARG"]))
                y = (d["Y"].astype(float) - a["TCRPX12"]) * a["TCDLT12"] * 3600 - (
                    a["DEC_TARG"] - a["TCRVL12"]
                ) * 3600
                ok = np.hypot(x, y) < 7
                x = x[ok]
                y = y[ok]
                e = d["ENERGY"][ok]
                a = b = 0.0
                for r in [2.0, 1.5, 1.2, 1.2, 1.2]:
                    keep = np.hypot(x - a, y - b) < r
                    a, b = np.mean(x[keep]), np.mean(y[keep])
                # Two-band local count maps in tangent-plane coordinates at 0.05 arcsec.
                edges = np.arange(-100.5, 101) * 0.05
                events.append(
                    [
                        np.histogram2d((y - b)[m], (x - a)[m], (edges, edges))[0]
                        for m in ((e >= 500) & (e < 1800), (e >= 2000) & (e < 7000))
                    ]
                )
    return np.array(stamps), np.array(plates), np.array(events, dtype=np.uint16), digests


def moment(x, y, w, lo, hi):
    r = np.hypot(x, y)
    m = (r >= lo) & (r < hi)
    s = w[m].sum()
    z = np.sum(w[m] * np.exp(2j * np.arctan2(x[m], y[m])))
    return np.array([np.rad2deg(np.angle(z)) % 360 / 2, abs(z) / s, s])


def register(stamps, plates):
    # North up. Sample surface brightness on 0.01 arcsec grid.
    n, e = np.mgrid[-40:41, -40:41] * 0.01
    y, x = np.mgrid[-21:22, -21:22]
    fields = []
    for z, cd in zip(stamps, plates):
        w = z - np.median(z[np.hypot(x, y) > 15])
        a = b = 0.0
        for r in [3.0, 2.0, 1.8, 1.8]:
            mask = np.exp(-0.5 * ((x - a) ** 2 + (y - b) ** 2) / r**2) * np.maximum(w, 0.0)
            a, b = (np.sum(t * mask) / mask.sum() for t in [x, y])
        i, j = np.linalg.solve(cd, np.vstack((e.ravel(), n.ravel())))
        field = map_coordinates(w, [j + b + 21, i + a + 21], order=1).reshape(e.shape)
        fields.append(field / field[np.hypot(e, n) < 0.06].sum())
    return e, n, np.array(fields)


def hst(stamps, plates):
    e, n, f = register(stamps, plates)
    rows = []
    for i, z in enumerate(f):
        ps = f[4 + i // 2] if i < 4 else np.zeros_like(z)

        def score(sub=0, lo=0.09, hi=0.25, a=0, b=0):
            return moment(e - a, n - b, np.maximum(0, z - sub * ps), lo, hi)

        rows.append(
            [
                score(),
                score(0.5),
                score(1.0),
                score(0, 0.12, 0.27),
                score(0, 0.08, 0.20),
                *[score(a=a, b=b) for a, b in [(0.01, 0), (-0.01, 0), (0, 0.01), (0, -0.01)]],
            ]
        )
    return np.array(rows)


def chandra(events):
    n, e = np.mgrid[-100:101, -100:101] * 0.05
    out = []
    for j, pair in enumerate(events):
        l, h = (0.8, 2.5) if j < 2 else (1.0, 4.0)
        out.append(
            [
                [moment(e, n, z, r, R) for r, R in [(l, h), (l + 0.3, h), (l + 0.5, h + 0.4)]]
                for z in pair
            ]
        )
    return np.array(out)
