"""A common 200-second extraction from calibrated full-frame cutouts."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import io, zipfile, hashlib, time
import numpy as np
from obtain import CACHE, LATE, Z, source
from measure import period

EXTRA = [60, 79, 80, 63, 64, 65, 66, 67, 88]
PIXELS = EXTRA + [s for s in LATE if s not in Z] + [93]


def cut(s):
    import requests
    from astropy.io import fits
    from astropy.wcs import WCS

    _, ra, dec = source(s)
    CACHE.mkdir(exist_ok=True, parents=True)
    path = CACHE / f"ffi{s}.fits"
    if not path.exists():
        for i in range(3):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                    params=dict(ra=ra, dec=dec, x=9, y=9, units="px", sector=s),
                    timeout=(30, 160),
                )
                r.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    (name,) = [k for k in z.namelist() if k.endswith(".fits")]
                    data = z.read(name)
                with fits.open(io.BytesIO(data)) as h:
                    assert len(h[1].data) > 5000
                path.write_bytes(data)
                break
            except Exception:
                if i == 2:
                    raise
                time.sleep(5)
    with fits.open(path) as h:
        a = h[1].header
        assert a["BJDREFI"] == 2457000 and a["TIMESYS"] == "TDB"
        x = h[1].data
        t, f, quality = (
            x["TIME"].astype(float),
            x["FLUX"].astype(float),
            x["QUALITY"].astype(int),
        )
        assert abs(np.nanmedian(np.diff(t)) * 86400 - 200) < 0.5
        w = WCS(h[2].header, naxis=2)
        u, v = w.all_world2pix(ra, dec, 0)
        assert np.hypot(u - 4, v - 4) < 1.5
        row, col = np.indices(f.shape[1:])
        r = np.hypot(col - u, row - v)
        background = np.nanmedian(f[:, (r > 3) & (r < 4.6)], axis=1)
        digest = hashlib.sha256()
        for a in [t, quality, f, u, v]:
            digest.update(np.array(a, dtype="<f8").tobytes())

        def phot(n):
            ij = r <= n
            return f[:, ij].sum(1) - background * ij.sum()

        y = phot(1.25)
        wide = phot(1.9)
        ok = (quality == 0) & np.isfinite(t + y + wide)
        assert np.all(np.diff(t[ok]) > 0)
        return (
            t[ok],
            y[ok],
            wide[ok],
            dict(
                file=path.name,
                sec=200,
                sector=s,
                total=len(t),
                used=int(sum(ok)),
                sha256=digest.hexdigest(),
            ),
        )


def target(s):
    import requests
    from astropy.io import fits
    from obtain import fetch, prefix, S3

    name = fetch(s)[3]["file"].replace("_lc.fits", "_tp.fits")
    path = CACHE / name
    if not path.exists():
        r = requests.get(S3 + prefix(s) + name, timeout=130)
        r.raise_for_status()
        with fits.open(io.BytesIO(r.content)) as h:
            assert h[0].header["SECTOR"] == s
        path.write_bytes(r.content)
    return path


def difference(s, path, t0):
    """Compare outburst minus faint and shoulder minus core difference images."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from measure import reduce

    _, ra, dec = source(s)
    with fits.open(path) as h:
        w = WCS(h[2].header, naxis=2)
        u, v = w.all_world2pix(ra, dec, 0)
        a = h[1].data
        ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t, f = a["TIME"][ok].astype(float), a["FLUX"][ok].astype(float)
        rr, cc = np.indices(f.shape[1:])
        r = np.hypot(cc - u, rr - v)
        f -= np.nanmedian(f[:, (r > 3) & (r < 4.6)], axis=1)[:, None, None]
        y = f[:, r <= 1.25].sum(1)
        ok = np.isfinite(y)
        t, y, f = t[ok], y[ok], f[ok]
        p = period(s)
        ph = np.abs(((t - t0) / p + 0.5) % 1 - 0.5)
        x = reduce(t, y, p, t0)
        bright = np.interp(t, x[:, 0], x[:, 1])
        high = bright > np.percentile(bright, 94)
        low = bright < np.percentile(bright, 45)
        arm = (ph > 0.14) & (ph < 0.22)

        def diff(mask1, mask2):
            return np.nanmedian(f[mask1], axis=0) - np.nanmedian(f[mask2], axis=0)

        images = [diff(arm & high, arm & low), diff(arm & high, (ph <= 0.02) & high)]
        return (
            t,
            y,
            np.array([cc - u, rr - v, *images]),
            hashlib.sha256(path.read_bytes()).hexdigest(),
        )


def centers(img):
    x, y, a, b = img

    def centroid(d):
        w = np.where(np.hypot(x, y) < 2.6, np.maximum(0, d), 0)
        return np.array([(k * w).sum() / w.sum() for k in [x, y]])

    return np.array([centroid(d) for d in [a, b]])
