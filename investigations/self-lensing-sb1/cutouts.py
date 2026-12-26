"""Supplement missing products with published short cadence or fixed-aperture TESSCut."""

import hashlib
import io
import re
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from calibrate import plan
from identify import matched
from light import F, readcurve
from orbits import HERE, P


@lru_cache(None)
def short_list(sec):
    f = P / f"tesscurl_sector_{sec}_lc.sh"
    if not f.exists():
        r = requests.get(
            "https://archive.stsci.edu/missions/tess/download_scripts/sector/" + f.name, timeout=120
        )
        if r.status_code == 404:
            return {}
        r.raise_for_status()
        f.write_bytes(r.content)
    return {int(t): k for k, t in re.findall(r"(tess\d+-s\d+-(\d+)-\d+-s_lc.fits)", f.read_text())}


def obtain(o, tic, s):
    path = P / f"lc{o['id']}_{s}.fits"
    if path.exists():
        return path
    if tic and 105 <= s <= 109:
        key = short_list(s).get(tic)
        if key:
            dest = F / key
            if dest.exists():
                return dest
            r = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/" + key,
                timeout=120,
            )
            if r.ok and r.content.startswith(b"SIMPLE"):
                dest.write_bytes(r.content)
                return dest
    r = requests.get(
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        params=dict(ra=round(o["ra"], 7), dec=round(o["dec"], 7), x=7, y=7, units="px", sector=s),
        timeout=165,
    )
    r.raise_for_status()
    if not r.content.startswith(b"PK"):
        raise OSError(f"TESSCut S{s}: {r.status_code} {r.text[:72]}")
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        names = sorted(n for n in z.namelist() if n.endswith(".fits"))
        if not names:
            raise OSError("TESSCut archive has no images")

        def clearance(n):
            # Where two cameras overlap, choose before reading flux. Never count the same cycle twice.
            with fits.open(io.BytesIO(z.read(n))) as hd:
                h = hd[1].header
                x, y = WCS(hd[2].header).all_world2pix([[o["ra"], o["dec"]]], 0)[0]
                col, row = x + h["1CRV5P"], y + h["2CRV5P"]
                return min(col - 45, 2092 - col, row - 1, 2048 - row)

        raw = z.read(max(names, key=clearance) if len(names) > 1 else names[0])
    assert raw.startswith(b"SIMPLE")
    tmp = path.with_suffix(".part")
    tmp.write_bytes(raw)
    tmp.replace(path)
    return path


def cutout(o, tic, s):
    f = obtain(o, tic, s)
    if f.name.startswith("tess"):
        t, y, dt, meta = readcurve(f, tic, s, "spoc")
        meta["kind"] = "short"
        return t, y, dt, meta
    with fits.open(f, memmap=False) as hd:
        assert hd[0].header["SECTOR"] == s
        d, h = hd[1].data, hd[1].header
        assert h["TIMESYS"] == "TDB" and h["BJDREFI"] == 2457000
        dt = float(h["TIMEDEL"])
        coord = SkyCoord(o["ra"], o["dec"], unit="deg")
        x, y = WCS(hd[2].header).all_world2pix([[o["ra"], o["dec"]]], 0)[0]
        assert 1 <= y + h["2CRV5P"] <= 2048 and 45 <= x + h["1CRV5P"] <= 2092
        m = hashlib.sha256(f"{s}|{o['id']}|{x:.7f}|{y:.7f}|{dt:.12g}|".encode())
        for key in ("TIME", "TIMECORR", "FLUX", "QUALITY"):
            a = d[key].astype("<i8" if key == "QUALITY" else "<f8")
            if a.dtype.kind == "f":
                a[np.isnan(a)] = np.nan
            m.update(str(a.shape).encode())
            m.update(a.tobytes())
        ok = (d["QUALITY"] == 0) & np.isfinite(d["TIME"] + d["TIMECORR"])
        t = d["TIME"][ok].astype(float) - d["TIMECORR"][ok]
        bc = (
            get_body_barycentric("earth", Time(t + 2457000, format="jd", scale="tdb")).xyz.value.T
            @ coord.cartesian.xyz.value
        )
        t += bc * 499.004784 / 86400
        flux = d["FLUX"][ok].astype(float)
        yy, xx = np.indices(flux.shape[1:])
        radius = np.hypot(xx - x, yy - y)
        ap = radius < 1.8
        sky = np.nanmedian(flux[:, radius >= 2.7], axis=1)
        signal = np.sum(flux[:, ap], axis=1) - ap.sum() * sky
        use = np.isfinite(signal) & (signal > 0)
        return (
            t[use],
            signal[use],
            dt,
            dict(
                tic=tic,
                sector=s,
                kind="cut",
                key="FLUX",
                science=m.hexdigest(),
                n=int(use.sum()),
                total=len(d),
                dt=dt,
            ),
        )


def prefetch(group):
    roster = plan()
    table = pd.read_csv(HERE / "split.csv")
    match = matched()
    jobs = []
    for sid in table[(table.group == group) & (table.status == "split")].source_id:
        o = roster[str(sid)]
        tic = match.get(sid, (0, 0))[0]
        jobs.extend(
            [
                (o, tic, s)
                for s in sorted(set(s for s, k, a in o["events"] if a == "D" and 105 <= s <= 111))
            ]
        )
    print(len(jobs), "late-sector discovery windows", flush=True)

    def one(job):
        o, tic, s = job
        try:
            return obtain(o, tic, s).name
        except Exception as e:
            return f"failed {o['id']} {s} {e}"

    for s in range(105, 110):
        short_list(s)
    with ThreadPoolExecutor(4) as pool:
        with (P / f"late_{group}.log").open("w") as f:
            for j, name in enumerate(pool.map(one, jobs)):
                print(name, file=f, flush=True)
                if j % 80 == 79:
                    print(j + 1, flush=True)


if __name__ == "__main__":
    prefetch(sys.argv[1])
