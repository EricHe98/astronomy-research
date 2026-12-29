from fetch import C, targets
from astropy.wcs import WCS
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.ndimage import median_filter


def reduce(p, omit_corner=False):
    name, sector = p.stem.split("_")
    with fits.open(p) as h:
        assert h[1].header["BJDREFI"] == 2457000 and h[1].header["TIMESYS"] == "TDB"
        d = h[1].data
        t = d["TIME"].astype(float)
        cube = d["FLUX"].astype(float)
        w = WCS(h[2].header)
        x, y = w.world_to_pixel_values(*targets[name])
        assert min(x, y) > 1.4 and max(x, y) < 5
        j, i = np.indices((7, 7))
        r = (i - x) ** 2 + (j - y) ** 2
        psf = np.exp(-r / (2 * 0.7**2))
        psf /= psf.sum()
        ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(cube).all(axis=(1, 2))
        t = t[ok]
        cube = cube[ok]
        delta = cube - np.nanmedian(cube, axis=0)
        sky_mask = r > 5
        if omit_corner:  # retrospective S85 check, north is not assumed
            corner = (j >= 5) & (i < 2)
            sky_mask &= ~corner
            psf[corner] = 0
        sky = np.median(delta[:, sky_mask], axis=1)
        m = delta - sky[:, None, None]
        f = (m * psf).sum((1, 2)) / (psf**2).sum()
        side = m[:, r > 5].mean(1) * 5
        aperture = m[:, r < 2.56].sum(1)
        q = pd.DataFrame(
            dict(
                name=name,
                sector=int(sector),
                t=t,
                y=f,
                side=side,
                core=aperture,
                sky=sky,
            )
        )
        return q


def wave(t, y, freq):
    # Project out cubic baseline on each short window, then fit a sinusoid.
    ts = t - t.mean()
    sc = ts / np.ptp(ts)
    x = np.c_[sc * 0 + 1, sc, sc**2, sc**3]
    q = np.linalg.qr(x)[0]
    a = 2 * np.pi * np.outer(ts, freq)
    u = np.c_[np.sin(a), np.cos(a)]
    v = u - q @ (q.T @ u)
    c, s = np.hsplit(v, 2)
    xx = (c * c).sum(0)
    yy = (s * s).sum(0)
    xy = (c * s).sum(0)
    z = y - q @ (q.T @ y)
    cx = c.T @ z
    sx = s.T @ z
    det = xx * yy - xy**2
    g = (cx * yy - sx * xy) / det
    h = (sx * xx - cx * xy) / det
    gain = g * cx + h * sx
    return np.hypot(g, h), gain / np.maximum((z @ z - gain) / (len(t) - 6), 1e-12)


def window(d, center, width=0.5, range_=(53, 59), col="y"):
    k = d[(d.t >= center - width / 2) & (d.t < center + width / 2)]
    if len(k) < 20:
        return None
    t = k.t.values
    y = k[col].values
    step = np.median(np.diff(t))
    ok = abs(y - median_filter(y, size=7)) < 8 * max(0.1, np.median(abs(np.diff(y))))
    if ok.sum() < 0.65 * width / step or ok.sum() < 20 or np.ptp(t[ok]) < 0.7 * width:
        return None
    freq = np.arange(*range_, 0.1)
    a, p = wave(t[ok], y[ok], freq)
    j = p.argmax()
    return [center, len(t[ok]), np.median(y), freq[j], a[j], p[j]]


def sap(name, low, up):
    rows = []
    for p in C.glob(f"sap-{name}-*.fits"):
        n = int(p.stem.split("-")[-1])
        if not low <= n < up:
            continue
        with fits.open(p) as h:
            z = h[1].data
            assert h[1].header["BJDREFI"] == 2457000 and h[1].header["TIMESYS"] == "TDB"
            q = (
                (z["QUALITY"] == 0)
                & np.isfinite(z["SAP_FLUX"])
                & np.isfinite(z["TIME"])
            )
            if not q.any():
                continue
            y = z["SAP_FLUX"][q].astype(float)
            rows.append(
                pd.DataFrame(
                    dict(
                        name=name,
                        sector=n,
                        t=z["TIME"][q].astype(float),
                        y=y - np.median(y),
                        side=z["SAP_BKG"][q].astype(float),
                        core=z["PDCSAP_FLUX"][q].astype(float),
                    )
                )
            )
    if rows:
        return pd.concat(rows).sort_values("t").reset_index(drop=True)


def rises(d):
    a = d.groupby(np.floor(d.t * 10) / 10).y.median()
    vals = []
    for ti in a.index:
        b = a[(a.index >= ti - 2) & (a.index < ti - 0.5)]
        c = a[(a.index >= ti + 0.2) & (a.index < ti + 1.7)]
        if len(b) >= 8 and len(c) >= 9:
            vals.append((float(np.median(c) - np.median(b)), float(ti)))
    peaks = []
    for score, t in sorted(vals, reverse=True):
        if not any(abs(t - r[1]) < 5 for r in peaks) and score > 7:
            peaks.append([round(score, 2), t])
    return peaks


def state(p, t0):
    name = p.stem.split("_")[0]
    with fits.open(p) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        cube = d["FLUX"].astype(float)
        x, y = WCS(h[2].header).world_to_pixel_values(*targets[name])
        ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(cube).all(axis=(1, 2))
        t = t[ok]
        cube = cube[ok]
        j, i = np.indices((7, 7))
        r = (i - x) ** 2 + (j - y) ** 2
        psf = np.exp(-r / (2 * 0.7**2))
        psf /= psf.sum()
        diff = np.median(cube[(t >= t0 + 0.2) & (t < t0 + 1.7)], axis=0) - np.median(
            cube[(t >= t0 - 2) & (t < t0 - 0.5)], axis=0
        )
        diff -= np.median(diff[r > 5])
        return (psf * diff).sum() / np.sqrt((diff**2).sum() * (psf**2).sum()), diff


def anchor(d, t):
    s = d.groupby(np.floor(d.t * 20) / 20).y.median()
    b = s[(s.index >= t - 2) & (s.index < t - 0.5)].median()
    c = s[(s.index >= t + 0.2) & (s.index < t + 1.7)].median()
    q = s[(s.index >= t - 0.9) & (s.index < t + 0.9)]
    a = q[q < (b + c) / 2]
    h = q[q >= (b + c) / 2]
    if not len(a) or not len(h):
        return np.nan, np.nan
    first = h.index[-1]
    a = a[a.index < first]
    if not len(a):
        return np.nan, np.nan
    l = a.index[-1]
    r = h.index[h.index > l][0]
    return (l + r) / 2 + 0.025, r - l
