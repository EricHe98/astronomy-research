"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/webb")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
IDS = {"HD": "1434752727380965760","B1":"292069737612587648","B2":"2067948245320365184"}
USED = set()


def download(p, url, params, token, timeout=420):
    USED.add(p)
    if not p.exists():
        for i in range(8):
            try:
                r = requests.get(url, params=params, timeout=(24, timeout))
                r.raise_for_status()
                b = r.content
                if (
                    not b.startswith(b"PK")
                    and not b.startswith(b"\x1f\x8b")
                    and token not in b[:6000]
                ):
                    raise ValueError(repr(b[:250]))
                p.write_bytes(b)
                break
            except Exception as e:
                print(p.name, i, type(e).__name__, flush=True)
                if i == 7:
                    raise
                time.sleep(7)
    return p


def tap(name, sql):
    path = C / (name + ".csv")
    query = path.with_suffix(".adql")
    if query.exists() and query.read_text(encoding="utf8") != sql:
        raise ValueError(f"Stale SQL cache for {name}. Use a fresh cache.")
    p = download(
        path,
        ESA + "tap-server/tap/sync",
        dict(REQUEST="doQuery", LANG="ADQL", QUERY=sql, FORMAT="csv"),
        b"source_id",
    )
    query.write_text(sql, encoding="utf8")
    return pd.read_csv(p, dtype={"source_id": str})


def meta(name):
    ra, de, R, g1, g2 = (261.52007, 58.65197, 11.0, 5.9, 7.3)
    sql = f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry,f.has_epoch_photometry
 FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id
 WHERE g.phot_g_mean_mag BETWEEN {g1} AND {g2} AND
 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{ra},{de},{R}))"""
    d = tap(name + "pool", sql)
    t = d[d.source_id == IDS[name]].iloc[0]
    a = d[(d.source_id != IDS[name]) & d.has_epoch_astrometry].dropna().copy()
    a["metric"] = ((a.phot_g_mean_mag - t.phot_g_mean_mag) / 0.28) ** 2 + (
        (a.bp_rp - t.bp_rp) / 0.24
    ) ** 2
    a = a.sort_values(["metric", "source_id"]).head(24)
    assert len(a) >= 16
    return a


def data(ids, kind="EPOCH_ASTROMETRY"):
    from hashlib import sha256

    code = kind + "_" + sha256(",".join(ids).encode()).hexdigest()[:20]
    p = download(
        C / (code + ".bin"),
        ESA + "data-server/data",
        dict(
            RETRIEVAL_TYPE=kind,
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        ),
        b"source_id",
    )
    b = p.read_bytes()
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            parts = [z.read(k) for k in z.namelist() if k.endswith((".csv", ".csv.gz"))]
    else:
        parts = [b]
    d = pd.concat(
        [
            pd.read_csv(
                io.BytesIO(gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x),
                dtype={"source_id": str, "transit_id": str},
            )
            for x in parts
        ],
        ignore_index=True,
    )
    assert set(d.source_id) == set(ids)
    return d


def vector(x):
    return np.asarray(str(x).strip("()").split(","), float)


def reduce_scan(g, photo=None):
    assert g.transit_id.is_unique and g.source_id.nunique() == 1
    if photo is not None:
        photo = photo[photo.source_id == g.source_id.iloc[0]].set_index("transit_id")
        assert photo.index.is_unique
    a = []
    for r in g.itertuples():
        accepted = np.array([i.strip() == "true" for i in r.used_by_agis_al.strip("()").split(",")])
        t = (vector(r.obs_time_tcb) + r.obs_time_bary_corr) / 86400.0e9 + 55197.5
        pa = vector(r.scan_pos_angle)
        w = vector(r.centroid_pos_al)
        e = vector(r.centroid_pos_error_al)
        ok = np.isfinite(w + e + pa + t + r.parallax_factor_al) & (e > 0)
        ok[0] = False
        if sum(ok) < 3:
            continue
        good = ok & accepted
        keep = good if sum(good) >= 3 else ok

        def stats(m):
            y = np.median(w[m])
            err = max(np.median(e[m]), 1.4826 * np.median(abs(w[m] - y)))
            return [y, 1.2533 * err / np.sqrt(sum(m))]

        flux = col = rp = 0.0
        if photo is not None and r.transit_id in photo.index:
            f = photo.loc[r.transit_id]
            if np.isfinite(f.g_flux) and f.g_flux > 0:
                flux = f.g_flux
            if np.isfinite(f.rp_flux):
                rp = f.rp_flux
            if np.isfinite(f.bp_mag + f.rp_mag):
                col = f.bp_mag - f.rp_mag
        gate = np.median(vector(r.gates)[keep])
        a.append(
            [
                np.median(t[keep]),
                np.median(pa[keep]),
                r.parallax_factor_al,
                *stats(keep),
                sum(good),
                *stats(ok),
                sum(ok),
                int(r.blended or r.multipeak),
                flux,
                col,
                gate,
                ((int(r.transit_id) >> 15) & 3),
                np.median(vector(r.colour_factor_al)[keep]),
                rp,
            ]
        )
    return np.round(sorted(a), 8)


def packets(ids, photo=None):
    d = data(ids)
    return {sid: reduce_scan(b, photo) for sid, b in d.groupby("source_id")}



def fields():
    import json
    req={"service":"Mast.Caom.Filtered","params":{"columns":"obsid,obs_id,t_min,t_max,t_exptime,sequence_number,provenance_name,target_name,dataURL","filters":[{"paramName":"obs_collection","values":["TESS"]},{"paramName":"target_name","values":["198456033"]}]},"format":"json","pagesize":2000,"page":1}
    path=download(C/"mast.json","https://mast.stsci.edu/api/v0/invoke",dict(request=json.dumps(req)),b'COMPLETE')
    rows=json.loads(path.read_bytes())["data"]
    expect={*range(14,27),40,41,*range(47,61),*range(73,87)}
    out={}
    for r in rows:
        s=r["sequence_number"]
        name=(r['dataURL']or'').split('/')[-1]
        if s not in expect or r['t_exptime']!=120 or not name.endswith('_lc.fits'):continue
        assert r["target_name"]=="198456033" and r["provenance_name"]=="SPOC"
        assert s not in out
        out[s]=name
    assert set(out)==expect
    return dict(sorted(out.items()))

def tess(item):
    from astropy.io import fits
    from hashlib import sha256
    s,name=item
    url=f'https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04d}/0000/0001/9845/6033/{name}'
    p=download(C/name,url,{},b"SIMPLE")
    with fits.open(p) as h:
        assert h[0].header["TICID"]==198456033 and h[0].header["SECTOR"]==s
        assert h[1].header["BJDREFI"]==2457000 and h[1].header["TIMESYS"]=="TDB"
        arr=np.array([h[1].data[k]for k in ["TIME","PDCSAP_FLUX","PDCSAP_FLUX_ERR","SAP_FLUX","QUALITY"]],dtype='<f8').T
    good=(arr[:,4]==0)&np.isfinite(arr[:,:3]).all(axis=1)&(arr[:,2]>0)
    z=arr[good,:4].copy()
    assert len(z)>100 and np.all(np.diff(z[:,0])>0)
    sha=sha256(z.tobytes()).hexdigest()
    for j in [1,3]:
        m=np.nanmedian(z[:,j])
        if j==1:z[:,2]*=1.e6/m
        z[:,j]=1.e6*(z[:,j]/m-1)
    return np.c_[z,np.full(len(z),s)], [name,len(arr),len(z),sha]

def light():
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(5) as th:
        z,records=zip(*th.map(tess, fields().items()))
    return np.vstack(z),records
