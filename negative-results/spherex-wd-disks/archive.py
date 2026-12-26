"""Public archive retrieval. Idempotent, auditable, run from this directory."""

import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import local

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

C = Path("../../data/cache/spx")
IR = "https://irsa.ipac.caltech.edu/"
GA = "https://gea.esac.esa.int/tap-server/tap/"
local_session = local()
sample = pd.read_csv("sample.csv", dtype={"dr3": str}).set_index("wd")
priority = ["2326+049", "2329+407", "0145+234", "J2100+2122", "J0510+2315"]
names = priority + [i for i in sample.index if i not in priority]


def session():
    if not hasattr(local_session, "s"):
        local_session.s = requests.Session()
    return local_session.s


def get(p, url, params=None, validator=None):
    if p.exists():
        return p
    p.parent.mkdir(parents=True, exist_ok=True)
    for i in range(4):
        try:
            r = session().get(url, params=params, timeout=(15, 300))
            r.raise_for_status()
            raw = r.content
            if (
                not raw
                or raw[:50].lower().find(b"<html") >= 0
                or b'QUERY_STATUS" value="ERROR' in raw[:5000]
            ):
                raise ValueError(raw[:240])
            if validator:
                validator(raw)
            t = p.with_suffix(p.suffix + ".tmp")
            t.write_bytes(raw)
            t.replace(p)
            return p
        except Exception:
            if i == 3:
                raise
            time.sleep(2 ** (i + 1))


def parallel(fn, tasks, workers=4):
    n = 0
    with ThreadPoolExecutor(workers) as pool:
        pending = {pool.submit(fn, t): t for t in tasks}
        for f in as_completed(pending):
            try:
                f.result()
            except (OSError, ValueError, AssertionError, KeyError, RuntimeError) as err:
                n += 1
                print("FAIL", str(pending[f])[:95], str(err)[:220], flush=True)
    return n


def pos(name):
    r = sample.loc[name]
    return f"{r.ra:.8f},{r.dec:.8f}"


def inventory(name):
    a = pd.read_csv(C / f"dr3_{names.index(name) // 5 * 5}.csv", dtype={"source_id": str})
    g = a[a.source_id == sample.loc[name, "dr3"]].iloc[0]
    dt = (2026 - g.ref_epoch) / 3600000
    xy = f"{g.ra + g.pmra * dt / np.cos(np.deg2rad(g.dec)):.9f} {g.dec + g.pmdec * dt:.9f}"
    urls = {}
    for release in ("dr1", "qr3"):
        p = get(
            C / name / (release + "_gaia.xml"),
            IR + "SIA",
            {"COLLECTION": "spherex_" + release, "POS": f"circle {xy} 0.0006"},
        )
        t = Table.read(p, format="votable", use_names_over_ids=True)
        for u in map(str, t["access_url"]):
            assert u.startswith(IR)
            urls.setdefault(u.split("/")[-1], u)
    return sorted(urls.values())


def open_image(p):
    from astropy.io import fits

    if p.suffix == ".fits":
        return fits.open(p, memmap=False)
    raw = p.read_bytes()
    return fits.open(
        io.BytesIO(raw[:-64] + (C / (raw[-64:].decode("ascii") + ".cal")).read_bytes()), memmap=False
    )


def cone(name, r):
    return f"1=contains(point('ICRS',ra,dec),circle('ICRS',{pos(name)},{r / 3600.0}))"


def gaia(j):
    # Small batches to avoid sync-queue limits and query truncation.
    ver, start = j
    p = C / f"dr{ver}_{start}.csv"
    if p.exists():
        return
    where = " or ".join(cone(n, 110) for n in names[start : start + 5])
    query = (
        f"select source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,parallax_error,"
        f"phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe "
        f"from gaiadr{ver}.gaia_source where {where}"
    )
    r = session().post(
        GA + "async",
        data={
            "REQUEST": "doQuery",
            "QUERY": query,
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
            "MAXREC": 100000,
        },
        timeout=60,
    )
    r.raise_for_status()
    url = r.url
    assert "/async/" in url
    for _ in range(150):
        time.sleep(4)
        phase = session().get(url + "/phase", timeout=30).text.strip()
        if phase == "PENDING":
            session().post(url + "/phase", data={"PHASE": "RUN"}, timeout=30).raise_for_status()
        elif phase == "COMPLETED":
            data = session().get(url + "/results/result", timeout=100)
            data.raise_for_status()
            if "source_id," not in data.text[:120] or len(data.text.splitlines()) >= 100000:
                raise ValueError(data.text[:200])
            p.write_bytes(data.content)
            print(p, len(data.text.splitlines()), flush=True)
            return
        elif phase in ("ERROR", "ABORTED"):
            raise ValueError(session().get(url + "/error", timeout=60).text[-600:])
    raise TimeoutError(url)


catalogs = {
    "neo": (
        "neowiser_p1bs_psd",
        22,
        "ra,dec,source_id,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,nb,na,cc_flags,qual_frame,qi_fact,saa_sep,moon_masked,w1rchi2,w2rchi2,w1flux,w1sigflux,w2flux,w2sigflux",
    ),
    "mep": ("allwise_p3as_mep", 22, "*"),
    "wise": (
        "allwise_p3as_psd",
        106,
        "ra,dec,source_id,w1mpro,w1sigmpro,w2mpro,w2sigmpro,cc_flags,nb,na",
    ),
    "mass": (
        "fp_psc",
        106,
        "ra,dec,designation,j_m,j_msigcom,h_m,h_msigcom,k_m,k_msigcom,jdate,ph_qual,cc_flg",
    ),
    "irac": ("slphotdr4", 90, "ra,dec,objid,i1_f_ap2,i1_df_ap2,i2_f_ap2,i2_df_ap2,crowded"),
}


def catalog(job):
    n, k = job
    table, r, cols = catalogs[k]
    p = C / n / ("signed.csv" if k == "neo" else k + ".csv")
    q = f"select {cols} from {table} where {cone(n, r)}"

    def check(b):
        if b"ra,dec," not in b[:150]:
            raise ValueError(b[-380:])

    get(p, IR + "TAP/sync", {"REQUEST": "doQuery", "QUERY": q, "LANG": "ADQL", "FORMAT": "csv"}, check)
    print(n, k, p.stat().st_size, flush=True)


if __name__ == "__main__":
    C.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "catalog":
        failures = parallel(catalog, [(n, k) for n in names for k in catalogs], 4)
    elif sys.argv[1] == "gaia":
        failures = parallel(gaia, [(v, i) for i in range(0, len(names), 5) for v in [3, 4]], 2)
    else:
        raise SystemExit("choose gaia or catalog")
    if failures:
        raise SystemExit(f"{failures} failed queries. Run again to resume.")
