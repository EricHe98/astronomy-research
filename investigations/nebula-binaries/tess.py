"""TESS forced photometry from TESSCut stamps.

The catalogue doesn't reach these stars, so the stamps do the work. Each
sector gets a PSF-weighted extraction at the Gaia position, two offset
control apertures in the same stamp, and the leading principal components
of the surrounding pixels, which is what lets the analysis remove spacecraft
trends without removing a period it hasn't seen yet. At most four earliest
sectors per star keeps the download honest.
"""

import io
import json
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

from archive import C, HERE
from obtain import write_csv
from partb import nominations

MAST = "https://mast.stsci.edu/tesscut/api/v0.1"


def sectors(ra, dec):
    path = C / f"tess-sectors-{ra:.5f}-{dec:.5f}.json"
    if not path.exists():
        r = requests.get(MAST + "/sector", params=dict(ra=ra, dec=dec), timeout=90)
        r.raise_for_status()
        path.write_text(r.text)
    return [int(z["sector"]) for z in json.loads(path.read_text())["results"]][:4]


def stamp(sid, ra, dec, sector):
    path = C / f"tess-{sid}-{sector}.fits"
    if path.exists() and path.stat().st_size > 10000:
        return path
    for _ in range(3):
        try:
            r = requests.get(MAST + "/astrocut",
                             params=dict(ra=ra, dec=dec, x=11, y=11, units="px",
                                         sector=sector), timeout=(20, 240))
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                (k,) = [k for k in z.namelist() if k.endswith(".fits")]
                blob = z.read(k)
            assert blob.startswith(b"SIMPLE")
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(blob)
            tmp.replace(path)
            return path
        except Exception as e:  # noqa: BLE001
            print("tess stamp", sid, sector, str(e)[:120], flush=True)
    return None


def extract(path, ra, dec, sector):
    with fits.open(path) as h:
        t = h[1].data["TIME"].astype(float)  # BTJD, TDB
        cube = h[1].data["FLUX"].astype(float)
        quality = h[1].data["QUALITY"]
        assert h[1].header["BJDREFI"] == 2457000
        x, y = WCS(h[2].header).world_to_pixel_values(ra, dec)
    ok = (quality == 0) & np.isfinite(t) & np.isfinite(cube).all(axis=(1, 2))
    t, cube = t[ok], cube[ok]
    if len(t) < 50:
        return pd.DataFrame()
    a, b = np.indices(cube.shape[1:])

    def psf_flux(cx, cy):
        rr = (a - cy) ** 2 + (b - cx) ** 2
        psf = np.exp(-rr / (2 * 0.7**2))
        psf /= psf.sum()
        sky = np.median(cube[:, rr > 9], axis=1)
        near = rr <= 4
        return ((cube - sky[:, None, None])[:, near] @ psf[near]
                / (psf[near] @ psf[near]))

    rr = (a - y) ** 2 + (b - x) ** 2
    ctrl = cube[:, rr > 9]
    ref = ctrl - np.median(ctrl, axis=0)
    pcs = np.linalg.svd(ref, full_matrices=False)[0][:, :3]
    frame = pd.DataFrame(dict(
        t_tcb=Time(t + 2457000, format="jd", scale="tdb").tcb.jd - 2455197.5,
        flux=psf_flux(x, y), control1=psf_flux(x - 3.5, y),
        control2=psf_flux(x, y + 3.5), c1=pcs[:, 0], c2=pcs[:, 1], c3=pcs[:, 2],
        sector=sector))
    med = np.median(frame.flux)
    mad = 1.4826 * np.median(np.abs(frame.flux - med))
    frame = frame[np.abs(frame.flux - med) < 8 * max(mad, 1e-9)]
    # Hourly bins: FFI cadence varies by sector and nothing here needs it raw.
    return frame.groupby(np.floor(frame.t_tcb * 24)).median(numeric_only=True).reset_index(drop=True)


def tess_stage():
    n = nominations()
    jobs, meta = [], {}
    for _, r in n.iterrows():
        try:
            secs = sectors(float(r.ra), float(r.dec))
        except Exception as e:  # noqa: BLE001
            secs, meta[r.source_id] = [], dict(status=str(e)[:200])
        meta.setdefault(r.source_id, dict(sectors=secs))
        jobs += [(r.source_id, float(r.ra), float(r.dec), s) for s in secs]
    print("tess stamps", len(jobs), flush=True)
    with ThreadPoolExecutor(6) as pool:
        paths = list(pool.map(lambda j: stamp(*j), jobs))
    rows = []
    for (sid, ra, dec, sector), path in zip(jobs, paths):
        if path is None:
            continue
        try:
            d = extract(path, ra, dec, sector)
        except Exception as e:  # noqa: BLE001
            print("tess extract", sid, sector, str(e)[:160], flush=True)
            continue
        if len(d):
            d["source_id"] = sid
            rows.append(d)
            print(sid, sector, len(d), flush=True)
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    write_csv(out, "tess.csv.gz", ["source_id", "sector", "t_tcb"])
    (HERE / "tess.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n")
