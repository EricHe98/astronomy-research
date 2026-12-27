"""Gaia DR4 transit photometry and dispersed samples. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/pinwheel")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
def download(p, url, params, token, timeout=110):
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


IDS = {53:"5868384073377056384",57:"5850593970891000576",69:"5875086524484367232",70:"5882096598319863936",76:"5942970269284633856",81:"5963218085100054656",95:"4053759222599074048",103:"4042922573453831936",113:"4153716198275554176",117:"4255995179389985664",118:"4155846540722266496",119:"4155241083467432960",121:"4258284534415364224",135:"2058985262750809088",155:"2006888825592397440",104:"4069167258796371712", -104:"4069167263106869632"}
def get(kind,control=True):
    ids=[x for k,x in IDS.items() if (abs(k)!=104)==control]
    from concurrent.futures import ThreadPoolExecutor
    def one(i):
        return data([i],kind)
    with ThreadPoolExecutor(3) as pool:
        d=pd.concat(list(pool.map(one,ids)),ignore_index=True)
    d['wr']=d.source_id.map({v:k for k,v in IDS.items()})
    return d

# Every eighth object in descending BP-RP order from the control query
FIELD=['4066150027090216960', '4069047794294634496', '4066141304043307648', '4069065145966203008', '4069058892490280064', '4066143498739501184', '4069049065605226112', '4069050852311390336']

def reduce(d,p,refs):
    import measure as m
    u=d.merge(p[['transit_id','wr','g_n_obs','g_obs_time','g_mag','g_flux_over_error','bp_mag','rp_mag']],on=['wr','transit_id'],validate='1:1',how='outer')
    use=(u.g_n_obs>=5)&(u.g_flux_over_error>=20)
    a=pd.DataFrame(dict(wr=u.wr,t=u.g_obs_time,g=u.g_mag.where(use),bp_mag=u.bp_mag,rp_mag=u.rp_mag,
                       key=u.transit_id,window=u.window_class))
    for b in ['bp','rp']:
        ref=np.median([m.reference(m.spectra(x,b))for x in refs],axis=0)
        s=m.spectra(u,b)
        a[b],a[b+'cont'],a[b+'tilt']=m.index(s,ref)
        a[b+'gate']=u[b+'_gate']
        a[b+'flag']=u[b+'_ccd_proc_flags']
    return a

def selection(d,b):
    # Retained stars need a median emission hump above field-star curvature.
    import measure as m
    q=d.dropna(subset=['t','g'])
    return m.group(q).dropna(subset=[b])
