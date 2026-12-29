"""Optional archive acquisition. Raw mission FITS stay outside the evidence."""

from pathlib import Path
import re
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1] / "data" / "cache" / "two-suns"
KIC = {34: 8572936, 35: 9837578}
TIC = {34: 272369124, 35: 271040768}
SECTORS = {
    34: (14, 15, 41, 54, 55, 74, 75, 81, 82),
    35: (14, 15, 40, 41, 54, 55, 74, 75, 81, 82),
}
ROOT = "https://archive.stsci.edu/missions/"


def inventory(n, mode):
    import requests

    if mode in ("lc", "sc"):
        tic = f"{KIC[n]:09d}"
        url = ROOT + f"kepler/lightcurves/{tic[:4]}/{tic}/"
        html = requests.get(url, timeout=40)
        html.raise_for_status()
        files = sorted(
            set(re.findall(rf'href="(kplr{tic}-\d+_{mode[0]}lc.fits)"', html.text))
        )
        assert len(files) == (17 if mode == "lc" else 14), files
        return [url + k for k in files]
    assert mode in ("tess", "fast")
    import json

    f = [
        dict(paramName="target_name", values=[str(TIC[n])]),
        dict(paramName="obs_collection", values=["TESS"]),
        dict(paramName="dataproduct_type", values=["timeseries"]),
    ]
    query = dict(
        service="Mast.Caom.Filtered",
        params=dict(
            columns="obsid,t_min,t_max,provenance_name,sequence_number,t_exptime,target_name,obs_id,s_ra,s_dec",
            filters=f,
        ),
        format="json",
        pagesize=1000,
        page=1,
    )
    r = requests.get(
        "https://mast.stsci.edu/api/v0/invoke",
        params=dict(request=json.dumps(query)),
        timeout=90,
    )
    r.raise_for_status()
    out = {}
    for x in r.json()["data"]:
        sec = x["sequence_number"]
        if (
            x["provenance_name"] != "SPOC"
            or sec not in SECTORS[n]
            or x["t_exptime"] != (120 if mode == "tess" else 20)
        ):
            continue
        obs = x["obs_id"]
        tic = f"{TIC[n]:016d}"
        if not re.fullmatch(rf"tess\d+-s{sec:04d}-{tic}-\d+-(?:s|a_fast)", obs):
            continue
        assert sec not in out
        out[sec] = (
            ROOT
            + f"tess/tid/s{sec:04d}/"
            + "/".join(tic[j : j + 4] for j in range(0, 16, 4))
            + "/"
            + obs
            + ("-lc.fits" if mode == "fast" else "_lc.fits")
        )
    assert sorted(out) == list(SECTORS[n] if mode == "tess" else (74, 75, 81, 82)), out
    return [out[k] for k in sorted(out)]


def download(url):
    import requests
    from astropy.io import fits

    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / url.split("/")[-1]
    if path.is_file():
        return path
    alt = (
        "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:"
        + ("TESS" if "/tess/" in url else "Kepler")
        + ":url/missions/"
        + url.split("/missions/")[-1]
    )
    errors = []
    for u in (url, alt, url):
        try:
            r = requests.get(u, timeout=(12, 80))
            r.raise_for_status()
            assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
            with fits.HDUList.fromstring(r.content) as hd:
                assert len(hd[1].data) > 0
            path.write_bytes(r.content)
            return path
        except Exception as e:
            errors.append(str(e)[:120])
            time.sleep(1)
    raise RuntimeError((path, errors))


def read(path, n, mode, other=None):
    from astropy.io import fits

    kepler = mode in ("lc", "sc")
    with fits.open(path, memmap=False) as h:
        hd = h[0].header
        b = h[1].header
        y = h[1].data
        assert hd["KEPLERID" if kepler else "TICID"] == (
            other or (KIC if kepler else TIC)[n]
        )
        assert b["TIMESYS"] == "TDB" and b["TIMEPIXR"] == 0.5
        q = hd["QUARTER" if kepler else "SECTOR"]
        dt = b["TIMEDEL"] * 86400.0
        assert (
            abs(dt - {"sc": 58.85, "lc": 1765.5, "tess": 120.0, "fast": 20.0}[mode])
            < 1.0
        )
        t = y["TIME"] + (b["BJDREFI"] - 2450000) + b.get("BJDREFF", 0.0)
        d = np.column_stack(
            [
                t,
                y["SAP_FLUX"],
                y["SAP_FLUX_ERR"],
                y["PDCSAP_FLUX"],
                y["PDCSAP_FLUX_ERR"],
                y["SAP_QUALITY" if kepler else "QUALITY"],
                np.full(len(t), q),
                np.full(len(t), dt),
            ]
        )
        return d[np.isfinite(t)]


def get(n, mode):
    urls = inventory(n, mode)
    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(download, urls))
    out = np.vstack([read(p, n, mode) for p in paths])
    assert np.all(np.diff(out[:, 0]) > 0)
    print(n, mode, len(paths), len(out), out[0, 0], out[-1, 0], flush=True)
    np.save(CACHE / f"{n}-{mode}.npy", out)
    return out


def candidates(sec):
    from io import StringIO
    import requests

    url = f"https://tess.mit.edu/public/target_lists/2m/all_targets_S{sec:03d}_v1.csv"
    r = requests.get(url, timeout=50)
    r.raise_for_status()
    cat = np.genfromtxt(
        StringIO(r.text),
        delimiter=",",
        comments="#",
        skip_header=sum(1 for s in r.text.splitlines() if s.startswith("#")) + 1,
    )
    return cat


def controls():
    # One closest magnitude match per object and season on the same CCD.
    used = set(TIC.values())
    for sec in [14, 41, 54, 74, 81]:
        cat = candidates(sec)
        for n, tic in TIC.items():
            _, cam, ccd, tm, ra, dec = cat[cat[:, 0] == tic][0]
            d = np.hypot((cat[:, 4] - ra) * np.cos(np.deg2rad(dec)), cat[:, 5] - dec)
            take = (
                (cat[:, 1] == cam)
                & (cat[:, 2] == ccd)
                & (d > 0.15)
                & ~np.isin(cat[:, 0], list(used))
                & (cat[:, 3] > 5)
            )
            ids = np.flatnonzero(take)
            ix = ids[np.argmin((d[ids] / 2.0) ** 2 + ((cat[ids, 3] - tm) / 0.25) ** 2)]
            other = int(cat[ix, 0])
            used.add(other)
            yield n, sec, other, tm, cat[ix, 3], d[ix]


def get_controls():
    import requests

    def star(item):
        n, sec, tic, tm, m, d = item
        t = f"{tic:016d}"
        u = (
            ROOT
            + f"tess/tid/s{sec:04d}/"
            + "/".join(t[j : j + 4] for j in range(0, 16, 4))
            + "/"
        )
        r = requests.get(u, timeout=60)
        r.raise_for_status()
        a = re.findall('href="(tess[^"]+-s_lc.fits)"', r.text)
        assert len(a) == 1, (u, a)
        path = download(u + a[0])
        x = read(path, n, "tess", tic)
        print(n, sec, tic, round(m - tm, 2), round(d, 3), len(x), flush=True)
        np.save(CACHE / f"control-{n}-{sec}.npy", x)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(star, list(controls())))


if __name__ == "__main__":
    import sys

    for mode in sys.argv[1:] or ("lc", "sc", "tess", "fast"):
        if mode == "controls":
            get_controls()
        else:
            for n in KIC:
                get(n, mode)
