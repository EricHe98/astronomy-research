"""Public ESO spectra. Default execution lists metadata without retrieving spectra."""

import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/he1349"
TAP = "https://archive.eso.org/tap_obs/sync"
ASOF = "2026-12-27"
POS = {"HE": (208.18385, -23.33483), "J1228": (187.24971, 10.67582)}


def request(url, params=None):
    for j in range(4):
        try:
            r = requests.get(url, params=params, timeout=70)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if j == 3:
                raise
            time.sleep(1 + j)


def query(name="HE", inst="XSHOOTER"):
    x, y = POS[name]
    q = f"""select target_name,s_ra,s_dec,obs_id,obs_publisher_did,t_min,t_max,t_exptime,obs_release_date,obs_creator_did,em_min,em_max from ivoa.ObsCore
where s_ra between {x - 0.01} and {x + 0.01} and s_dec between {y - 0.01} and {y + 0.01}
and dataproduct_type='spectrum' and em_max>8.67E-7 and em_min<8.48E-7
and obs_collection='{inst}' order by t_min,obs_publisher_did"""
    C.mkdir(exist_ok=True, parents=True)
    path = C / (name + "-" + inst + "-" + hashlib.sha256(q.encode()).hexdigest()[:10] + ".csv")
    if not path.exists():
        raw = request(TAP, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
        assert b"obs_publisher_did" in raw[:300]
        path.write_bytes(raw)
    d = pd.read_csv(path)
    assert d.obs_publisher_did.is_unique and 0 < len(d) < 1000
    # Future proprietary visits must not change the frozen denominator.
    d = d[d.t_min < 61402].copy()
    d["file"] = d.obs_publisher_did.str.split("?").str[-1]
    d["public"] = d.obs_release_date.str[:10] <= ASOF
    d["group"] = "private"
    d.loc[d.public, "group"] = (
        "control" if name == "J1228" else ("bridge" if inst == "FORS2-SPEC" else "old")
    )
    if inst == "XSHOOTER" and name == "HE":
        d.loc[d.public & (d.t_min >= 59580), "group"] = "new"
        d.loc[d.public & (d.t_min >= 60676), "group"] = "reserve"
        assert d.group.value_counts().to_dict() == dict(old=8, new=15, reserve=4, private=5)
    return d


def fetch(row):
    assert row.public and row.file.startswith("ADP.") and row.obs_release_date[:10] <= ASOF
    dest = C / (row.file.replace(":", "_") + ".fits")
    if not dest.exists():
        raw = request("https://dataportal.eso.org/dataPortal/file/" + row.file)
        with fits.open(io.BytesIO(raw)) as hd:
            assert len(hd) >= 2 and abs(hd[0].header["MJD-OBS"] - row.t_min) < 0.1
        dest.write_bytes(raw)
    return dest


def roster(group):
    a = query(
        "J1228" if group == "control" else "HE", "FORS2-SPEC" if group == "bridge" else "XSHOOTER"
    )
    a = a[a.group == group]
    if group == "bridge":
        # Target-centred stacks only. Other spectra trace neighbouring
        # objects or individual slit extractions. Do not reuse exposures.
        a = a[a.obs_creator_did.str.contains("F2_STCK_")]
        assert len(a) == 4
    if group == "control":
        a = a[(a.t_min >= 57000) & (a.t_min < 59000)]
    assert len(a) and a.public.all()
    return a


def download(group):
    a = roster(group)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(fetch, a.itertuples()))
    return a


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 1:
        for group in ("old", "control", "bridge", "new", "reserve"):
            a = roster(group)
            print(group, len(a), a.t_min.min(), a.t_max.max())
    else:
        for group in sys.argv[1:]:
            download(group)
