"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/dust")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
BENCH={"VW Cep":"2278045985170934016","VW B":"2278045985169623936","V505 A":"6878492245987853568","V505 B":"6878492245988253056","V1031 Ori":"3011007889677269888","V471 Tau":"43789772861265792"}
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



AW="174489098011145216"

def batch(ids):
    from crossings import reduce
    p=data(ids,'EPOCH_PHOTOMETRY')
    g=data(ids)
    return {s:reduce(h,p) for s,h in g.groupby("source_id")}

def controls():
    def select(k,n):
        f=pd.read_csv(C.parent/'sizing46'/(k+'.csv'),dtype={'source_id':str})
        assert len(f)==120
        return f.iloc[np.linspace(0,len(f)-1,n,dtype=int)].source_id.to_list()
    return select('lpv',24)+select('cep',12)

def roster():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    folder=C.parent/'sizing46'
    rows=[s.split('\t') for s in (folder/'rcb.tsv').read_text(encoding='utf8').splitlines() if s.strip() and not s.startswith('#')][3:]
    stars=pd.read_csv(folder/'allstars.csv',dtype={'source_id':str})
    flags=pd.read_csv(folder/'flags.csv',dtype={'source_id':str})
    p=SkyCoord(stars.ra,stars.dec,unit=u.deg)
    out=[]
    for name,cl,r,d in rows:
        co=SkyCoord(r,d,unit=(u.hourangle,u.deg))
        dist=co.separation(p).arcsec
        j=np.argmin(dist)
        s=stars.iloc[j].source_id
        assert dist[j]<1.0 and s in flags.source_id.to_list()
        out.append([name.strip(),cl.strip(),s,round(dist[j],3),sum(dist<2.52)])
    base=pd.DataFrame(out,columns=['name','type','source_id','distance_arcsec','nearby'])
    assert len(base)==51 and base.source_id.is_unique
    return base
