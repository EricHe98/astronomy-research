"""Fetch only the explicitly requested TESS season. All raw files stay out of Git."""

import argparse
import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import requests
from astropy.io import fits

C = Path(__file__).resolve().parents[2] / "data/cache/lmc-x4-disk"
RA, DEC = 83.20637, -66.37033
GROUPS = [
    [1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13],
    [27, 28, 29, 30, 31, 32, 33, 34, 35, 37, 38, 39],
    [61, 62, 63, 64, 66, 67, 68],
    [87, 89, 90, 93, 94, 95, 96, 97, 98],
]


def group(s):
    return next(i for i, S in enumerate(GROUPS) if s in S)


def path(s):
    return C / f"s{s}.fits"


def digest(h, s):
    d = h[1].data
    assert h[0].header["SECTOR"] == s and h[1].header["TIMESYS"] == "TDB"
    assert d["FLUX"].shape[1:] == (13, 13)
    g = hashlib.sha256()
    for k, typ in [("TIME", "<f8"), ("QUALITY", "<i4"), ("FLUX", "<f4")]:
        a = np.array(d[k], dtype=typ)
        if a.dtype.kind == "f":
            a[np.isnan(a)] = np.nan
        g.update(a.tobytes())
    return g.hexdigest()


def get(s):
    C.mkdir(exist_ok=True, parents=True)
    dest = path(s)
    for n in range(4):
        try:
            if not dest.exists():
                r = requests.get(
                    "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                    params=dict(ra=RA, dec=DEC, sector=s, x=13, y=13, units="px"),
                    timeout=(15, 180),
                )
                r.raise_for_status()
                with ZipFile(io.BytesIO(r.content)) as z:
                    (f,) = [a for a in z.namelist() if a.endswith(".fits")]
                    raw = z.read(f)
                tmp = dest.with_suffix(".tmp")
                tmp.write_bytes(raw)
                with fits.open(tmp) as h:
                    digest(h, s)
                tmp.replace(dest)
            with fits.open(dest) as h:
                print(s, len(h[1].data), digest(h, s), flush=True)
            return
        except Exception as exc:
            print(s, n, str(exc)[:160], flush=True)
            if n == 3:
                raise
            time.sleep(3 * (n + 1))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("year", type=int, choices=range(1, 5), nargs="+")
    args = p.parse_args()
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(get, [s for y in args.year for s in GROUPS[y - 1]]))


def monitor(name, orbital=False):
    C.mkdir(parents=True, exist_ok=True)
    p = C / (name + (".orbit" if orbital else "") + ".lc.fits")
    if not p.exists():
        u = "https://swift.gsfc.nasa.gov/results/transients/" + p.name
        for n in range(4):
            try:
                r = requests.get(u, timeout=(15, 130))
                r.raise_for_status()
                with fits.HDUList.fromstring(r.content) as h:
                    assert len(h[1].data) > 1000
                p.write_bytes(r.content)
                break
            except Exception:
                if n == 3:
                    raise
                time.sleep(2 * (1 + n))
    return p


def download(star):
    C.mkdir(parents=True, exist_ok=True)
    p = C / ("asas-" + str(star) + ".csv")
    if not p.exists():
        url = f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{star}/lc"
        for n in range(4):
            try:
                r = requests.get(
                    url,
                    params=dict(
                        band="all",
                        cols="lean",
                        rows="all",
                        aperture="default",
                        format="csv",
                    ),
                    timeout=120,
                )
                r.raise_for_status()
                assert '"star_id":' + str(star) in r.text[:4000]
                p.write_bytes(r.content)
                break
            except Exception:
                if n == 3:
                    raise
                time.sleep(3 * (n + 1))
    return p


def saveground():
    from clock import ROOT
    import pandas as pd
    import hashlib

    f = download(92868135)
    d = pd.read_csv(f, comment="#")
    print(len(d), d.bjd.min(), d.bjd.max(), hashlib.sha256(f.read_bytes()).hexdigest())
    d.loc[:, ["bjd", "camera", "band", "quality", "flux", "flux_err"]].sort_values(
        "bjd"
    ).to_csv(
        ROOT / "ground.csv.gz",
        index=False,
        lineterminator="\n",
        float_format="%.15g",
        compression={"method": "gzip", "mtime": 0},
    )


def neighbor_checks():
    from ground import nights, ground_fit
    import pandas as pd

    # Four G<16 V3 counterparts within 31 arcsec apart from LMC X-4.
    for star in (92868118, 92868123, 92868134, 92868120):
        g = pd.read_csv(download(star), comment="#")
        print(star, ground_fit(nights(g)))
