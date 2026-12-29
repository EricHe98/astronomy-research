"""MAST Kepler long cadence and TESS full-frame cutouts. Each stage is explicit."""

import argparse
import io
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile
import time
import hashlib
import requests
import numpy as np
from astropy.io import fits

CACHE = Path(__file__).resolve().parents[2] / "data/cache/quartet"
# Gaia DR4 coordinates from the availability query around Borkovits et al. Table 1.
POS = {
    6964043: (296.01445505, 42.42224060),
    5653126: (299.70199711, 40.89624785),
    5731312: (298.25181846, 40.90357747),
    8023317: (289.97029942, 43.82050645),
}
QUARTERS = """2009131105131 2009166043257 2009259160929 2009350155506 2010078095331
2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734
2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711
2013131215648""".split()
STAGE = {"early": (14, 15, 40, 41), "middle": (54, 55, 74, 75), "last": (80, 81, 82)}

MISSING = {(6964043, "K", n) for n in range(4)} | {(5731312, "K", 0)}


def keys(stage):
    for k in POS:
        if stage == "early":
            for q in range(18):
                yield k, "K", q
        for s in STAGE[stage]:
            if s in (40, 80) and k != 8023317:
                continue
            yield k, "S", s


def path(key):
    k, t, n = key
    return CACHE / f"{k}-{t}{n}.fits"


def check(h, key):
    k, t, n = key
    if t == "K":
        assert h[0].header["KEPLERID"] == k and h[0].header["QUARTER"] == n
    else:
        assert h[0].header["SECTOR"] == n and h[1].data["FLUX"].shape[1:] == (11, 11)
    assert len(h[1].data["TIME"]) > 50
    assert h[1].header["TIMESYS"] == "TDB"


def download(key):
    p = path(key)
    if p.exists():
        with fits.open(p) as h:
            check(h, key)
        return
    k, t, n = key
    if t == "K":
        url = "https://mast.stsci.edu/api/v0.1/Download/file/"
        folder = f"{k:09d}"[:4]
        params = {
            "uri": f"mast:Kepler/url/missions/kepler/lightcurves/{folder}/{k:09d}/kplr{k:09d}-{QUARTERS[n]}_llc.fits"
        }
    else:
        url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
        params = dict(ra=POS[k][0], dec=POS[k][1], sector=n, x=11, y=11, units="px")
    for i in range(4):
        try:
            res = requests.get(url, params=params, timeout=(15, 150))
            if res.status_code == 404 and t == "K":
                print("Missing quarter, check footprint", key, flush=True)
                return key
            res.raise_for_status()
            raw = res.content
            if t == "S":
                with ZipFile(io.BytesIO(raw)) as z:
                    (f,) = [x for x in z.namelist() if x.endswith(".fits")]
                    raw = z.read(f)
            with fits.open(io.BytesIO(raw)) as h:
                check(h, key)
            tmp = p.with_suffix(".part")
            tmp.write_bytes(raw)
            tmp.replace(p)
            print("ok", p.name, flush=True)
            return
        except AssertionError:
            raise
        except Exception as ex:
            print(key, type(ex).__name__, str(ex)[:140], flush=True)
            if i == 3:
                return key
            time.sleep(2**i)


def digest(h, t):
    a = hashlib.sha256()
    cols = (
        ("TIME", "SAP_FLUX", "PDCSAP_FLUX", "SAP_QUALITY")
        if t == "K"
        else ("TIME", "QUALITY", "FLUX")
    )
    for name in cols:
        v = np.array(h[1].data[name], dtype="<f8")
        v[np.isnan(v)] = np.nan
        a.update(v.tobytes())
    return a.hexdigest()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=STAGE)
    stage = p.parse_args().stage
    CACHE.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(4) as e:
        missing = [k for k in e.map(download, keys(stage)) if k is not None]
    if set(missing) != (MISSING if stage == "early" else set()):
        raise SystemExit(f"Check archive coverage. Unretrieved: {missing}")
