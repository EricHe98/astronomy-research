"""ESO UVES pipeline spectra. Never fetch held-out pixels in the training run."""

import hashlib
import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

C = Path("../../data/cache/2m1510")
iers.conf.auto_download = False
SITE = EarthLocation.from_geodetic(-70.404986, -24.627439, 2635)
AB = SkyCoord(227.6994, -28.30485, unit="deg")
BOX = "s_ra between 227.687 and 227.712 and s_dec between -28.317 and -28.292"


def query(q):
    r = requests.get(
        "https://archive.eso.org/tap_obs/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        timeout=90,
    )
    if not r.ok:
        raise RuntimeError(r.text[:600])
    return pd.read_csv(io.BytesIO(r.content))


def roster():
    C.mkdir(parents=True, exist_ok=True)
    p = C / "obs.csv"
    if not p.exists():
        r = query(
            "select proposal_id,target_name,s_ra,s_dec,obs_id,t_min,t_max,t_exptime,em_min,em_max,obs_publisher_did from ivoa.ObsCore where "
            + BOX
            + " and obs_collection='UVES' and dataproduct_type='spectrum' and em_max>9e-7 order by t_min"
        )
        r["id"] = r.obs_publisher_did.str.split("?").str[-1]
        assert (len(r), r.id.nunique(), (r.t_min > 60000).sum()) == (34, 34, 13)
        r.to_csv(p, index=False)
    return pd.read_csv(p)


def download(key):
    p = C / (key.replace(":", "-") + ".fits")
    if not p.exists():
        r = requests.get("https://dataportal.eso.org/dataPortal/file/" + key, timeout=120)
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        p.write_bytes(r.content)
    return p


def get(test=False):
    r = roster()
    if not test:
        r = r[r.t_min < 60000]
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(download, r.id))
    return r


def bjd(mjd):
    t = Time(mjd, format="mjd", scale="utc", location=SITE)
    return t.tdb.jd + t.light_travel_time(AB).to_value("d")


def provenance(d):
    with fits.open(download(d.id)) as h:
        a = h[0].header
        assert d.target_name == a["OBJECT"] and abs(d.t_min - a["MJD-OBS"]) < 1e-6
        raw = "+".join(a[k].replace(".fits", "") for k in a if k.startswith("PROV"))
        mid = (a["MJD-OBS"] + a["MJD-END"]) / 2
        return dict(
            id=d.id,
            raw=raw,
            target=a["OBJECT"],
            ra=d.s_ra,
            dec=d.s_dec,
            start=d.t_min,
            seconds=d.t_exptime,
            bjd=bjd(mid) - 2400000,
            sha256=digest(h),
        )


def digest(h):
    sig = hashlib.sha256()
    for k in ("WAVE", "FLUX_REDUCED", "ERR_REDUCED"):
        sig.update(np.array(h[1].data[0][k], "<f8").tobytes())
    return sig.hexdigest()
