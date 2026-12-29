from pathlib import Path
import hashlib, io, zipfile, requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/outbursts"


def cut(job):
    name, ra, dec, sector, n = job
    p = C / f"{name}_{sector}.fits"
    if p.exists():
        return p
    for i in range(2):
        try:
            r = requests.get(
                "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                params=dict(ra=ra, dec=dec, x=n, y=n, units="px", sector=sector),
                timeout=(18, 145),
            )
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                (k,) = [k for k in z.namelist() if k.endswith(".fits")]
                chunk = z.read(k)
                assert chunk.startswith(b"SIMPLE")
                p.write_bytes(chunk)
                print(p.name, len(chunk))
                return p
        except Exception as e:
            print(p.name, str(e)[:80])
            if i == 1:
                raise RuntimeError(f"TESSCut failed for {name} sector {sector}") from e


import json

targets = {
    "kl": (291.159333, 59.696231),
    "cr": (207.229937, 7.959982),
    "in": (318.3118, 25.2335),
    "zt": (264.0748, 75.3563),
}


def coverage(pair):
    k, pos = pair
    p = C / (k + ".json")
    if not p.exists():
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/sector",
            params=dict(ra=pos[0], dec=pos[1]),
            timeout=40,
        )
        r.raise_for_status()
        sectors = r.json()["results"]
        if not isinstance(sectors, list) or any(int(z["sector"])<1 for z in sectors):
            raise ValueError("Invalid sector response")
        p.write_bytes(r.content)
    return [int(r["sector"]) for r in json.loads(p.read_text())["results"]]


def download(names, start=27, end=1000):
    C.mkdir(parents=True, exist_ok=True)
    jobs = [
        (k, *targets[k], n, 7)
        for k in names
        for n in coverage((k, targets[k]))
        if start <= n < end
    ]
    if set(names) != {job[0] for job in jobs}:
        raise ValueError("Empty sector list for a requested target")
    with ThreadPoolExecutor(4) as t:
        list(t.map(cut, jobs))


import re


def spoc(job):
    k, n = job
    tic = {"kl": 1884076062, "in": 452684182, "zt": 1401083226}[k]
    code = str(tic).zfill(16)
    root = "https://stpubdata.s3.amazonaws.com/"
    prefix = (
        f"tess/public/tid/s{n:04}/"
        + "/".join(code[j : j + 4] for j in [0, 4, 8, 12])
        + "/"
    )
    p = C / f"sap-{k}-{n}.fits"
    if p.exists():
        return
    for attempt in range(3):
        try:
            r = requests.get(
                root, params={"list-type": "2", "prefix": prefix}, timeout=35
            )
            r.raise_for_status()
            if "<ListBucketResult" not in r.text or "<IsTruncated>true" in r.text:
                raise ValueError("Incomplete SPOC listing")
            keys = [
                z
                for z in re.findall("<Key>(.*?)</Key>", r.text)
                if z.endswith("-s_lc.fits")
            ]
            if not keys:
                print(k, n, "none")
                return
            a = requests.get(root + sorted(keys)[-1], timeout=85)
            a.raise_for_status()
            assert a.content.startswith(b"SIMPLE")
            p.write_bytes(a.content)
            print(k, n, len(a.content))
            return
        except Exception as e:
            print(k, n, str(e)[:48])
            if attempt == 2:
                raise RuntimeError(f"SPOC lookup or download failed for {k} sector {n}") from e


def fast83():
    # Versioned SPOC light curve. The custom TESSCut products still use array digests.
    path = C / "kl-fast-83.fits"
    url = ("https://stpubdata.s3.amazonaws.com/tess/public/tid/s0083/0000/0018/8407/6062/"
           "tess2024249191853-s0083-0000001884076062-0280-a_fast-lc.fits")
    if path.exists():
        data = path.read_bytes()
    else:
        response = requests.get(url, timeout=100)
        response.raise_for_status()
        data = response.content
    if hashlib.sha256(data).hexdigest() != "0f36370806c83acde3d677a14a7de9185ba765433bea91548757888f950b98e2":
        raise ValueError("Changed S83 KL Dra fast light curve")
    if not path.exists():
        path.write_bytes(data)


def high(names, start=27, end=1000):
    jobs = [
        (k, n) for k in names for n in coverage((k, targets[k])) if start <= n < end
    ]
    with ThreadPoolExecutor(4) as t:
        list(t.map(spoc, jobs))


def ground(name):
    ra, dec = targets[name]
    p = C / f"ztf-{name}.csv"
    if not p.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            params=dict(
                POS=f"CIRCLE {ra} {dec} {2 / 3600}", FORMAT="csv", COLLECTION="ztf_dr24"
            ),
            timeout=130,
        )
        r.raise_for_status()
        check=pd.read_csv(io.BytesIO(r.content))
        if check.empty or not {"hjd","mag","magerr","catflags","filtercode"}<=set(check):
            raise ValueError("Invalid ZTF response")
        for key in ("hjd","mag","magerr","catflags"):
            pd.to_numeric(check[key],errors="raise")
        p.write_bytes(r.content)
    d = pd.read_csv(p)
    d["t"] = d.hjd - 2457000
    return (
        d.query("catflags==0")[["t", "mag", "magerr", "filtercode"]]
        .copy()
        .assign(name=name)
    )


if __name__ == "__main__":
    download(["kl"])
    download(["in", "zt"], 56)
    high(["kl"])
    fast83()
    high(["in", "zt"], 56)
    for n in ["kl", "in", "zt"]:
        ground(n)
