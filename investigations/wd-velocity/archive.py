"""Public SDSS metadata and daily spectra, no outcome cuts."""

import hashlib
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "data/cache/rv"
P.mkdir(exist_ok=True, parents=True)
S = P / "spectra"
S.mkdir(exist_ok=True)
HOSTS = [
    "https://dev-mirror.sdss.org/sas/",
    "https://data.sdss.org/sas/",
    "https://dr20.sdss.org/sas/",
]
RUN = "dr20/spectro/boss/redux/v6_2_1/"
LEGACY = ["spec-0659-52199-0239.fits", "spec-0815-52374-0036.fits"]
LONG = [1500004000845782912, 3168905043690276992, 578539413395848704]


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tag(x):
    return hashlib.sha256(f"RV20-{x}".encode()).hexdigest()[:16]


def parent():
    from metadata import inputs

    x, b, fields = inputs()
    with fits.open(fields) as h:
        t = h[1].data
        d = pd.DataFrame(
            {
                k: np.asarray(t[k]).astype("U" if k == "OBSERVATORY" else int)
                for k in "FIELD MJD OBSERVATORY NEXP_B1 NEXP_B2".split()
            }
        )
    d["telescope"] = d.OBSERVATORY.str.strip().str.lower() + "25m"
    d["n"] = d.NEXP_B1 + d.NEXP_B2
    assert not d.duplicated(["FIELD", "MJD"]).any()
    assert (
        x.groupby("source_id").sdss_id.nunique().max()
        == x.groupby("sdss_id").source_id.nunique().max()
        == 1
    )
    a = x.merge(
        b.merge(d, on=["FIELD", "MJD"]),
        left_on=["sdss_id", "telescope"],
        right_on=["SDSS_ID", "telescope"],
    )
    a["est"] = a.snr / np.sqrt(a.groupby(["sdss_id", "telescope"]).n.transform("sum").clip(lower=1))
    std = a.source_id.isin(LONG)
    base = (a.BadTraceTAB == 0) & a.Pwd.ge(0.75) & a.teff_H.between(8000, 30000)
    low = a.mass_H.le(0.50) & a.n.ge(3) & a.est.ge(8)
    dense = a.n.ge(5) & a.est.ge(12)
    q = a[base & (low | dense) & ~std].copy()
    z = q.groupby("source_id").est.max().sort_index().sort_values(kind="stable")
    ctl = z.index[np.floor((0.5 + np.arange(120)) * len(z) / 120).astype(int)]
    q["set"] = np.where(q.source_id.isin(ctl), "control", "hunt")
    q = pd.concat([q, a[std].assign(set="long")], ignore_index=True)
    q["tag"] = q.source_id.map(tag)
    assert q.FILE.is_unique and q.tag.nunique() == q.source_id.nunique()
    q = q.sort_values(["tag", "MJD", "FIELD"])
    q.to_parquet(P / "sample.parquet", index=False)
    print(
        q.groupby("set").agg(stars=("tag", "nunique"), files=("FILE", "size"), slots=("n", "sum"))
    )
    print(
        "metadata",
        len(x),
        len(b),
        len(a),
        "all eligible",
        len(z),
        "unmatched",
        len(b) - len(a),
        flush=True,
    )
    return q


def urls(name):
    _, field, mjd, _ = name.split("-")
    if name in LEGACY:
        return [u + f"dr17/sdss/spectro/redux/26/spectra/{field}/" + name for u in HOSTS[:2]] + [
            u + f"dr17/eboss/spectro/redux/26/spectra/{field}/" + name for u in HOSTS[:2]
        ]
    return [u + RUN + f"spectra/daily/full/{field[:3]}XXX/{field}/{mjd}/" + name for u in HOSTS]


LOCAL = threading.local()


def fetch(name):
    dest = S / name
    if dest.exists():
        return sha(dest)
    path = dest.with_suffix(".part")
    if not hasattr(LOCAL, "session"):
        LOCAL.session = requests.Session()
    for j, url in enumerate(urls(name) * 2):
        try:
            r = LOCAL.session.get(url, timeout=(12, 40))
            r.raise_for_status()
            assert r.content[:6] == b"SIMPLE" and len(r.content) % 2880 == 0
            path.write_bytes(r.content)
            with fits.open(path) as h:
                assert int(h[0].header["MJD"]) == int(name.split("-")[2])
                assert h[-1].fileinfo()["datLoc"] + h[-1].fileinfo()["datSpan"] <= len(r.content)
            path.replace(dest)
            time.sleep(0.15)
            return sha(dest)
        except Exception:
            if j + 1 == len(urls(name) * 2):
                raise
            if j >= 2:
                time.sleep(1 + j)


def download(mode):
    if mode == "legacy":
        names = LEGACY
    else:
        q = pd.read_parquet(P / "sample.parquet")
        names = q.loc[
            q["set"].isin(["long", "control"] if mode == "pilot" else ["hunt"]), "FILE"
        ].tolist()
    status = {}
    with ThreadPoolExecutor(6) as pool:
        jobs = {pool.submit(fetch, name): name for name in names}
        for job in as_completed(jobs):
            name = jobs[job]
            try:
                status[name] = job.result()
            except Exception as e:
                print("FAILED", name, str(e)[:156], flush=True)
            if len(status) % 100 == 0:
                print(mode, len(status), "of", len(names), flush=True)
    path = P / (mode + ".tsv")
    path.write_text(
        "".join(f"{k}\t{status[k]}\n" for k in sorted(status)), encoding="ascii", newline="\n"
    )
    print(mode, len(status), len(names), sha(path))
    assert len(status) == len(names)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg == "parent":
            parent()
        else:
            download(arg)
