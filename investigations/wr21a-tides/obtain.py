"""Retrieve public photometry for the WR 21a harmonic test."""

import hashlib
import io
import time
import zipfile
from pathlib import Path

import numpy as np

C = Path("../../data/cache/wr21a")
RA, DEC = 156.485427, -57.812089
EARLY = (9, 10, 36, 37)
LATE = (63, 64, 90, 99)
KQ = {8: "2011073133259", 9: "2011177032512", 10: "2011271113734", 11: "2012004120508"}


def get(name, url, args, magic):
    import requests

    C.mkdir(parents=True, exist_ok=True)
    p = C / name
    if not p.exists():
        for i in range(4):
            try:
                r = requests.get(url, params=args, timeout=(20, 180))
                r.raise_for_status()
                assert r.content.startswith(magic), r.content[:100]
                if magic == b"PK":
                    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                        assert z.testzip() is None
                p.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError, zipfile.BadZipFile) as e:
                print(name, str(e)[:120], flush=True)
                if i == 3:
                    raise
                time.sleep(2 ** (i + 1))
    return p


def grab(key):
    if key[0] == "K":
        q = int(key[1:])
        name = f"kplr008164262-{KQ[q]}_llc.fits"
        return get(
            name,
            "https://mast.stsci.edu/api/v0.1/Download/file/",
            {
                "uri": "mast:Kepler/url/missions/kepler/lightcurves/0081/008164262/"
                + name
            },
            b"SIMPLE",
        )
    s = int(key[1:])
    return get(
        f"s{s}.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        {"ra": RA, "dec": DEC, "sector": s, "x": 15, "y": 15, "units": "px"},
        b"PK",
    )


def download(keys):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {pool.submit(grab, k): k for k in keys}
        errors = []
        for job in as_completed(jobs):
            if job.exception():
                errors.append((jobs[job], str(job.exception())[:120]))
            else:
                print(jobs[job], job.result().stat().st_size, flush=True)
        if errors:
            raise RuntimeError(errors)


def digest(*arrays):
    h = hashlib.sha256()
    for z in arrays:
        a = np.array(z, dtype="<f8")
        a[np.isnan(a)] = np.nan
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def kepler(q):
    from astropy.io import fits

    p = grab(f"K{q}")
    with fits.open(p, memmap=False) as h:
        assert h[0].header["KEPLERID"] == 8164262 and h[0].header["QUARTER"] == q
        assert h[1].header["BJDREFI"] == 2454833 and h[1].header["TIMESYS"] == "TDB"
        d = h[1].data
        t, y, e = d["TIME"], d["PDCSAP_FLUX"], d["SAP_QUALITY"]
        ok = (e == 0) & np.isfinite(t + y) & (y > 0)
        x = np.stack(
            (
                t[ok] + 2454833 - 2455668.7898,
                1e3 * (y[ok].astype(float) / np.median(y[ok]) - 1),
            )
        )
        return x, (
            f"K{q}",
            p.name,
            digest(t, y, e),
            len(e),
            ok.sum(),
            x.shape[1],
            0.0,
            0.0,
        )


def pixels(s):
    import warnings

    from astropy.coordinates import SkyCoord, get_body_barycentric
    from astropy.io import fits
    from astropy.time import Time
    from astropy.wcs import WCS

    with zipfile.ZipFile(grab(f"S{s}")) as z:
        (name,) = [p for p in z.namelist() if p.endswith(".fits")]
        with fits.open(io.BytesIO(z.read(name)), memmap=False) as h:
            a, b = h[0].header, h[1].header
            assert (
                a["SECTOR"] == s and b["BJDREFI"] == 2457000 and b["TIMESYS"] == "TDB"
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                x, y = WCS(h[2].header).all_world2pix([[RA, DEC]], 0)[0]
            assert max(abs(x - 7), abs(y - 7)) < 1.1
            d = h[1].data
            t, tc, q, flux = (d[k] for k in ("TIME", "TIMECORR", "QUALITY", "FLUX"))
            sha = digest(t, tc, q, flux)
            ok = (q == 0) & np.isfinite(t + tc) & np.isfinite(flux).all((1, 2))
            raw = t[ok].astype(float) - tc[ok]
            earth = get_body_barycentric(
                "earth", Time(raw + 2457000, format="jd", scale="tdb")
            )
            corr = earth.xyz.value.T @ SkyCoord(RA, DEC, unit="deg").cartesian.xyz.value
            time = raw + corr * 499.004784 / 86400
            # Bin the calibrated image per half hour, before any fit to the orbit.
            g = np.rint((raw - raw[0]) / b["TIMEDEL"]).astype(int) // round(
                1 / 48 / b["TIMEDEL"]
            )
            _groups, starts, cnt = np.unique(g, return_index=True, return_counts=True)
            assert np.all(np.diff(g) >= 0)
            im = (
                np.add.reduceat(flux[ok].astype(float), starts, axis=0)
                / cnt[:, None, None]
            )
            times = np.add.reduceat(time, starts) / cnt
            return (
                times,
                im,
                x,
                y,
                (f"S{s}", name, sha, len(q), ok.sum(), len(cnt), x, y),
            )


def extract(s):
    t, im, x, y, row = pixels(s)
    yy, xx = np.indices((15, 15))
    r = np.hypot(xx - x, yy - y)
    a = im.reshape(len(t), -1)
    dark = np.argsort(np.median(a, axis=0))[:50]
    sky = np.median(a[:, dark], axis=1)
    b = im - sky[:, None, None]
    bright = np.median(im, axis=0)
    jy, jx = np.unravel_index(
        np.argmax(np.where((r > 2) & (r < 4.5), bright, -np.inf)), r.shape
    )
    aperture = (abs(xx - x) < 1) & (abs(yy - y) < 1)
    assert aperture.sum() == 4

    def extract_flux(w):
        f = (b * w).sum((1, 2))
        return 1e3 * (f / np.median(f) - 1)

    # Store light at the target and bright neighbor, plus a small difference-image cube.
    weights = [
        np.exp(-0.5 * (r / 0.65) ** 2),
        aperture,
        np.exp(-0.5 * ((xx - jx) ** 2 + (yy - jy) ** 2) / 0.65**2),
    ]
    flux = [extract_flux(w) for w in weights]
    external = a[:, dark]
    u, _sv, _ = np.linalg.svd(external - np.mean(external, 0), full_matrices=False)
    for j in range(3):
        if u[np.argmax(abs(u[:, j])), j] < 0:
            u[:, j] *= -1
    return np.vstack([t, *flux, sky, u[:, :3].T]), b[:, 4:12, 3:12].astype("<f4"), row


def pack(early):
    out = {}
    rows = []
    for q in KQ:
        out[f"K{q}"], row = kepler(q)
        rows.append(row)
    for s in EARLY if early else EARLY + LATE:
        out[f"S{s}"], out[f"I{s}"], row = extract(s)
        rows.append(row)
    return out, rows
