"""Regenerate the parent from archive metadata without reading spectral pixels."""

import gzip
import hashlib
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from archive import HOSTS, RUN, P
from astropy.io import fits

C = Path(os.environ.get("WD_METADATA", P))
D = C / "wd-debris" / "gas"
D.mkdir(parents=True, exist_ok=True)
SDSS = HOSTS
GF = "https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/gaiaedr3_wd_main.fits.gz"
BASE = "dr20/spectro/astra/0.8.1/"
MASK = "dr20/spectro/boss/redux/v6_2_1/summary/masks/"


def sha(f):
    with f.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def fetch(f, urls, size, checksum):
    if not f.is_file():
        part = f.with_suffix(".part")
        for i in range(10):
            start = part.stat().st_size if part.is_file() else 0
            if start == size:
                break
            try:
                with requests.get(
                    urls[i % len(urls)],
                    headers={"Range": f"bytes={start}-", "Accept-Encoding": "identity"},
                    stream=True,
                    timeout=(42, 120),
                ) as r:
                    r.raise_for_status()
                    if r.status_code == 206:
                        assert r.headers["Content-Range"] == f"bytes {start}-{size - 1}/{size}"
                    elif r.status_code == 200:
                        start = 0
                    else:
                        raise ValueError
                    with part.open("ab" if start else "wb") as w:
                        for b in r.iter_content(262144):
                            if not w.tell():
                                assert b.startswith((b"\x1f\x8b", b"SIMPLE"))
                            w.write(b)
            except (OSError, ValueError, AssertionError):
                time.sleep(min(45, 5 + i * 5))
        assert part.stat().st_size == size and sha(part) == checksum
        part.replace(f)
    assert f.stat().st_size == size and sha(f) == checksum
    return f


def read_rows(path, cols):
    """Stream the first table, skipping the FITS-plus primary XML if present."""
    with gzip.open(path, "rb") as h:
        p = fits.Header.fromfile(h)
        h.seek(h.tell() + ((p.data_size + 2879) // 2880) * 2880)
        hdr = fits.Header.fromfile(h)
        columns = [
            fits.Column(name=hdr["TTYPE" + str(i)], format=hdr["TFORM" + str(i)])
            for i in range(1, hdr["TFIELDS"] + 1)
        ]
        fmt = fits.ColDefs(columns).dtype.newbyteorder(">")
        assert fmt.itemsize == hdr["NAXIS1"]
        for i in range(1, hdr["TFIELDS"] + 1):
            if hdr["TTYPE" + str(i)] in cols:
                assert hdr.get("TSCAL" + str(i), 1) == 1 and hdr.get("TZERO" + str(i), 0) == 0
        for start in range(0, hdr["NAXIS2"], 50000):
            n = min(50000, hdr["NAXIS2"] - start)
            a = np.frombuffer(h.read(n * fmt.itemsize), dtype=fmt, count=n)
            yield pd.DataFrame({k: a[k].astype(a[k].dtype.newbyteorder("=")) for k in cols})


def stars():
    gf = C / "wd-fast/tess/edr3.fits.gz"
    if not gf.exists():
        gf = D / "edr3.fits.gz"
    fetch(gf, [GF], 702860754, "34cec4e27c229c15c459554b2c0170330148c1efcbcd8a7a1c495a29de1ecf6c")
    cols = "source_id ra dec Pwd phot_g_mean_mag bp_rp parallax parallax_error ruwe absG mass_H emass_H logg_H teff_H r_med_geo".split()
    x = pd.concat(read_rows(gf, cols), ignore_index=True)
    assert len(x) == 1280266 and x.source_id.is_unique
    return x[x.Pwd.ge(0.75)].copy()


def metadata():
    name = "astraAllStarSnowWhite-0.8.1.fits.gz"
    path = fetch(
        D / name,
        [u + BASE + "summary/" + name for u in SDSS],
        808290792,
        "a19c7aa645459d83aabe58915693fa95312bd59b9c9559bd4f0459a57b819099",
    )
    x = stars()
    cols = "sdss_id gaia_dr3_source_id telescope snr n_visits n_good_visits min_mjd max_mjd".split()
    chunks = []
    ids = set(x.source_id)
    n = 0
    for a in read_rows(path, cols):
        n += len(a)
        chunks.append(a[a.gaia_dr3_source_id.isin(ids)])
    assert n == 1803883
    y = pd.concat(chunks, ignore_index=True).rename(columns={"gaia_dr3_source_id": "source_id"})
    y["telescope"] = y.telescope.str.decode("ascii").str.strip()
    return y.merge(x, on="source_id", how="left", validate="m:1")


def inputs():
    f = P / "fieldlist-v6_2_1.fits"
    fetch(
        f,
        [u + RUN + "summary/daily/" + f.name for u in SDSS],
        11995200,
        "112d952c225034d2e7265c62d301179080839da65e65ed081c4620793f041cec",
    )
    cache = P / "cross.parquet"
    if not cache.is_file():
        metadata().to_parquet(cache, index=False)
    x = pd.read_parquet(cache)
    path = fetch(
        D / "spAll_dr20_mask.fits",
        [u + MASK + "spAll_dr20_mask.fits" for u in SDSS],
        899216640,
        "f9e43959e204122b5fb0c79b7d86d3d685596244ef55dd5c77c90e4c846a2980",
    )
    with fits.open(path) as h:
        m = h[1].data
        sel = np.isin(m["SDSS_ID"], x.sdss_id)
        b = pd.DataFrame(
            {
                k: m[k][sel].astype(np.int64)
                for k in ["MJD", "FIELD", "CATALOGID", "SDSS_ID", "BadTraceTAB"]
            }
        )
        b["FILE"] = np.char.strip(m["SPEC_FILE"][sel].astype("U"))
    return x, b, f
