from pathlib import Path
import numpy as np
from obtain import CACHE


def catalogue_link(x):
    t = str(x["filefracday"])
    return (
        "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/"
        + t[:4]
        + "/"
        + t[4:8]
        + "/"
        + t[8:]
        + "/"
        + f"ztf_{t}_{x['field']:06d}_{x['filtercode']}_c{x['ccdid']:02d}_o_q{x['qid']}_psfcat.fits"
    )


def meta():
    from astropy.table import Table
    import requests

    CACHE.mkdir(exist_ok=True, parents=True)
    p = CACHE / "fields.txt"
    if not p.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
            params=dict(
                POS="52.14048,-12.32935",
                WHERE="obsjd >= 2461250.0 AND obsjd <= 2461370.0",
            ),
            timeout=100,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    t = Table.read(p, format="ascii.ipac")
    assert len(t) == 102 and np.all(t["field"] == 352)
    return t


def acquire():
    """The ZTF tables are small. Ask serially and respect service backoff."""
    from astropy.io import fits
    import requests, time

    with requests.Session() as session:
        paths = []
        fields = meta()
        for x in fields:
            url = catalogue_link(x)
            p = CACHE / url.split("/")[-1]
            if not p.exists():
                for delay in (2, 40, 120, 240):
                    time.sleep(delay)
                    try:
                        r = session.get(url, timeout=(12, 300))
                    except (requests.Timeout, requests.ConnectionError):
                        print("Read interrupted", p.name, flush=True)
                        continue
                    if r.status_code in (429, 503):
                        print("Service busy", len(paths), r.status_code, flush=True)
                        time.sleep(float(r.headers.get("Retry-After", "0")))
                        continue
                    r.raise_for_status()
                    assert r.content.startswith(b"SIMPLE")
                    p.write_bytes(r.content)
                    break
            if not p.exists():
                raise IOError(url)
            with fits.open(p) as h:
                assert abs(h[0].header["OBSMJD"] + 2400000.5 - x["obsjd"]) < 1e-6
                assert h[1].name == "PSF_CATALOG"
            paths.append(p)
            if len(paths) % 10 == 0:
                print("Catalogs", len(paths), flush=True)
    assert len(set(paths)) == 102
    return paths


def extract():
    from scipy.spatial import cKDTree
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.time import Time
    from astropy.utils import iers
    from astropy.io import fits
    from astropy import units as u

    iers.conf.auto_download = False
    center = SkyCoord(52.14049, -12.32935, unit="deg")
    site = EarthLocation.from_geodetic(-116.8598, 33.3573, 1706)
    fields = meta()
    fields.sort("obsjd")
    times = (
        Time(fields["obsjd"], format="jd", scale="utc", location=site)
        + 0.5 * np.asarray(fields["exptime"], float) * u.s
    )
    bt = (times.tdb + times.light_travel_time(center)).jd - 2457000
    key = lambda r: CACHE / catalogue_link(r).split("/")[-1]

    def readrow(r):
        with fits.open(key(r)) as h:
            if abs(h[0].header["OBSMJD"] + 2400000.5 - r["obsjd"]) > 1e-6:
                raise ValueError(key(r))
            d = h[1].data
            xy = (
                np.column_stack(
                    [
                        (d["ra"] - center.ra.deg) * np.cos(center.dec.rad),
                        d["dec"] - center.dec.deg,
                    ]
                )
                * 3600
            )
            phot = np.column_stack(
                [d["mag"].astype(float) + h[0].header["MAGZP"], d["sigmag"], d["flags"]]
            )
            ok = np.isfinite(xy).all(1)
            return xy[ok], phot[ok], h[0].header["CLRCOEFF"]

    first = min(
        (r for r in fields if r["fid"] == 2 and r["infobits"] == 0),
        key=lambda r: r["seeing"],
    )
    xy, phot, _ = readrow(first)
    rad = np.linalg.norm(xy, axis=1)
    ok = (
        (phot[:, 0] >= 15.5)
        & (phot[:, 0] <= 17.5)
        & (phot[:, 2] == 0)
        & (rad > 25)
        & (rad < 900)
    )
    chosen = xy[ok][np.argsort(rad[ok])]
    xy0 = np.vstack([[0, 0], chosen])
    rows = []
    stars = []
    for t, r in zip(bt, fields):
        xy, phot, c = readrow(r)
        dr, ii = cKDTree(xy).query(xy0)
        stars.append(np.column_stack([phot[ii], dr]))
        rows.append(
            [
                t,
                r["nid"],
                r["fid"],
                r["infobits"],
                r["seeing"],
                r["filefracday"],
                r["exptime"],
                c,
                r["obsjd"],
                r["maglimit"],
            ]
        )
    z = np.asarray(stars)
    keep = (z[:, :, 1] <= 0.1) & (z[:, :, 2] == 0) & (z[:, :, 3] < 2)
    select = np.r_[0, np.where(keep[:, 1:].mean(axis=0) > 0.90)[0][:30] + 1]
    return np.array(rows), z[:, select], xy0[select]
