"""Download only the required public phase-3 spectra. Extract lines before caching."""

import csv
import gzip
import hashlib
import io
import sys
import threading
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
TARGET = SkyCoord(86.8212, -51.0665, unit="deg")

C = Path("../../data/cache")
U = "https://dataportal.eso.org/dataPortal/file/"
A = threading.local()


def roster(stage):
    with gzip.open("roster.csv.gz", "rt") as f:
        return [r for r in csv.DictReader(f) if r["stage"] == stage]


def path(n):
    return C / (n.replace(":", "-") + ".npz")


def read(buf, r):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(buf), memmap=False) as h:
            hdr = h[0].header
            assert abs(hdr["MJD-OBS"] - float(r["t_min"])) < 0.003
            assert abs(hdr["RA"] - 86.821) < 0.04 and abs(hdr["DEC"] + 51.067) < 0.02
            tab = h[1]
            off = tab.fileinfo()["datLoc"]
            c = tab.columns
            uv = r["instrument_name"] == "UVES"
            if (
                c.names[:2] != ["WAVE", "FLUX_REDUCED" if uv else "FLUX"]
                or c[0].unit.lower() != "angstrom"
            ):
                raise ValueError(str(c)[:230])
            assert int(tab.header["NAXIS2"]) == 1

            def col(k, o, n=None):
                typ = c[k].format
                dtype = {"D": ">f8", "E": ">f4"}[typ[-1]]
                return np.frombuffer(
                    buf, offset=o, dtype=dtype, count=int(typ[:-1]) if n is None else n
                )

            w = col(0, off)
            assert np.isfinite(w).all() and (np.diff(w) > 0).all()
            lo, hi = np.searchsorted(w, [3790, 4235])
            y = col(1, off + w.nbytes, hi)
            assert w[lo] < 3822 and w[hi - 1] > 3890
            berv = hdr.get(
                "ESO DRS BERV",
                hdr.get("ESO QC BERV", hdr.get("ESO DRS BARYCORR", np.nan)),
            )
            wave = w[lo:hi].astype(float)
            flux = y[lo:hi].copy()
            if uv:
                assert hdr["SPECSYS"] == "TOPOCENT"
                site = EarthLocation.from_geodetic(
                    hdr["ESO TEL GEOLON"], hdr["ESO TEL GEOLAT"], hdr["ESO TEL GEOELEV"]
                )
                mid = Time(tab.header["TMID"], format="mjd", scale="utc")
                berv = TARGET.radial_velocity_correction(
                    obstime=mid, location=site
                ).to_value("km/s")
                wave *= 1 + berv / 299792.458
                if "QUAL_REDUCED" in tab.columns.names:
                    mask = tab.data[0]["QUAL_REDUCED"][lo:hi]
                    flux[mask != 0] = np.nan
                else:
                    # Unstacked UVES 1-D products omit quality and coverage vectors.
                    assert hdr.get("NCOMBINE", 1) == 1
                    mask = np.empty(0, np.uint8)
            else:
                assert hdr["SPECSYS"] == "BARYCENT"
            return {
                "w": wave,
                "s": flux,
                "ncomb": hdr.get("NCOMBINE", 1),
                "date": hdr["MJD-OBS"],
                "frame": hdr.get("SPECSYS", "?"),
                "pipeline": hdr.get("PROCSOFT", "?"),
                "berv": berv,
                "res": hdr.get("SPEC_RES", np.nan),
                "id": r["dp_id"],
                "sha": hashlib.sha256(
                    w[lo:hi].tobytes()
                    + y[lo:hi].tobytes()
                    + (mask.tobytes() if uv else b"")
                ).hexdigest(),
            }


def pull(r):
    n = r["dp_id"]
    p = path(n)
    if p.exists():
        return
    if not hasattr(A, "session"):
        A.session = requests.Session()
    for i in range(4):
        try:
            tmp = p.with_suffix(".fits")
            if tmp.exists():
                buf = tmp.read_bytes()
            else:
                with A.session.get(U + n, stream=True, timeout=(18, 75)) as resp:
                    resp.raise_for_status()
                    buf = b""
                    if r["instrument_name"] == "HARPS" and i == 0:
                        # HARPS tables have a large wavelength row before flux and no HTTP range support.
                        buf = resp.raw.read(3100000)
                    else:
                        buf = resp.content
            result = read(buf, r)
            np.savez_compressed(p, **result)
            return
        except (KeyError, ValueError, AssertionError) as e:
            if i > 0:
                return n, repr(e)
        except (requests.RequestException, OSError, TimeoutError) as e:
            if i == 3:
                return n, repr(e)
            time.sleep(2 * (i + 1))


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    rows = roster(sys.argv[1])
    assert rows and sys.argv[1] in ("cal", "bridge", "late", "check")
    bad = []
    if sys.argv[1] == "check":
        iers.earth_orientation_table.get()
    with ThreadPoolExecutor(2 if sys.argv[1] == "check" else 4) as pool:
        for i, result in enumerate(pool.map(pull, rows), 1):
            if result:
                bad.append(result)
                print(result, flush=True)
            if i % 25 == 0 or i == len(rows):
                print(i, len(rows), len(bad), flush=True)
            if i == 10 and len(bad) == 10:
                raise ValueError("No usable downloads")
    if bad:
        raise RuntimeError(bad[:4])
