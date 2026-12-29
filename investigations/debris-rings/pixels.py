"""Spatial origin and flux response on the TESS detector in native electrons/s."""

import numpy as np
from search import base, waves, frequencies, Search
from profiles import jk, deletes

# DR3 position and proper motion (mas/yr) from the Heidelberg gaia.dr3lite cone.
# White dwarf, faint 10 arcsec neighbor, red 38 arcsec neighbor, bright field star.
STARS = np.array(
    [
        [52.140150698845, -12.32930322317, 110.73899, -14.392931],
        [52.138101231158, -12.33097267003, 26.49428, 31.012072],
        [52.139901368449, -12.31880751535, 15.477983, 3.707789],
        [52.124578457114, -12.34968081918, 1.6072477, -4.1659865],
    ]
)


def pack_pixels(sec):
    from obtain import CACHE
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(CACHE / f"s{sec}tp.fits") as h:
        assert h[1].header["TIMESYS"] == "TDB" and h[1].header["BJDREFI"] == 2457000
        d = h[1].data
        t = d.TIME
        ok = (
            (d.QUALITY == 0)
            & np.isfinite(t + d.POS_CORR1 + d.POS_CORR2)
            & np.isfinite(d.FLUX).all(axis=(1, 2))
        )
        t = t[ok].astype(float)
        f = d.FLUX[ok].astype(float)
        assert f.shape[1:] == (11, 11)
        idx = np.rint((t - t[0]) * 720).astype(int) // 5
        ct = np.bincount(idx)
        hit = ct >= 3

        def avg(y):
            return np.bincount(idx, weights=y)[hit] / ct[hit]

        val = np.column_stack([avg(x) for x in f.reshape(len(t), -1).T])
        info = np.column_stack(
            [avg(t), ct[hit], avg(d.POS_CORR1[ok]), avg(d.POS_CORR2[ok])]
        )
        ra, dec, ua, ud = STARS.T
        dt = (np.mean(t) + 2457000 - 2457388.5) / 365.25 / 3600000
        pos = np.column_stack(
            WCS(h[2].header).world_to_pixel_values(
                ra + ua * dt / np.cos(np.radians(dec)), dec + ud * dt
            )
        )
        mask = (h[2].data & 2) > 0
        return info, val.astype("float32"), pos, mask


def design(info, fs):
    t, n, x, y = info.T
    return np.column_stack(
        [waves(t, f, 1) for f in fs] + [base(t), x, y, x * x, x * y, y * y]
    )


def locate(img, x, y):
    # Signed first moment in an aperture with a background in the outer stamp.
    v, u = np.indices(img.shape)
    r = np.hypot(u - x, v - y)
    z = (img - np.median(img[r > 3.5])) * (r < 2.2)
    return np.array([(u * z).sum(), (v * z).sum()]) / z.sum()


def spatial(d, info, val, pos, mask):
    fs = list(frequencies(d).values())
    t, n = info.T[:2]
    X = design(info, fs)
    # Unit vector from the independent aperture phase convention. These
    # are the same photons, so this tests where the variation originates.
    unit = []
    for j, f in enumerate(fs):
        _, c = Search(d, np.delete(fs, j)).fit(f)
        ang = 2 * np.pi * f * (d[0, 0] - t[0])
        unit.append(
            np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
            @ c
            / np.linalg.norm(c)
        )

    def solve(k):
        m = X[k].T * n[k]
        coef = np.linalg.lstsq(m @ X[k], m, rcond=1e-13)[0][:6] @ val[k]
        return np.einsum("ij,ijk->ik", unit, coef.reshape(3, 2, -1)).reshape(3, 11, 11)

    # Removing complete blocks can leave empty spline columns.
    imgs = solve(np.ones(len(t), bool))
    v, u = np.indices(mask.shape)
    x, y = pos[0]
    r = np.hypot(u - x, v - y)

    def metrics(img):
        z = img - np.median(img[r > 3.5])
        return [
            *locate(img, x, y),
            img[mask].sum(),
            *[z[r < h].sum() for h in [1.5, 2.2, 3.0]],
        ]

    p = np.array([metrics(img) for img in imgs])
    err = np.max(
        [
            jk(
                np.array(
                    [[metrics(img) for img in solve(k)] for k in deletes(t, width)]
                )
            )
            for width in (2, 4)
        ],
        axis=0,
    )
    return imgs, p, err


def trend(info, val, pos, mask, radius=2.2):
    """Retrospective within-camera amplitude test. Fit a free sine as well
    as a cosine in each time half to avoid turning phase drift into fading.
    """
    from ground import P

    t, n = info.T[:2]
    v, u = np.indices(mask.shape)
    r = np.hypot(u - pos[0, 0], v - pos[0, 1])
    r = r.ravel()
    ap = r < radius
    y = val[:, ap].astype(float).sum(1) - ap.sum() * np.median(val[:, r > 3.5], axis=1)
    split = (t[-1] + t[0]) / 2
    X = design(info, 24 / P)
    # Higher harmonics may also change. Use a separate waveform for each
    # half, sharing only pointing terms and the slow baseline.
    periods = np.column_stack([waves(t, 24 / p, h) for p, h in zip(P, (3, 6, 3))])
    M = np.column_stack(
        [periods * (t < split)[:, None], periods * (t >= split)[:, None], X[:, 6:]]
    )

    def fit(k):
        coef = np.linalg.lstsq(
            M[k] * np.sqrt(n[k, None]), y[k] * np.sqrt(n[k]), rcond=1e-11
        )[0]
        x1, x2 = np.hypot(coef[[6, 30]], coef[[12, 36]])
        return [x1, x2, x1 - x2]

    vals = fit(np.ones(len(t), bool))
    err = np.maximum.reduce([jk([fit(k) for k in deletes(t, w)]) for w in (2, 4)])
    return vals, err
