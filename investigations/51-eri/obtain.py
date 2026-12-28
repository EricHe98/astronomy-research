"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/eri")

ESA = "https://gea.esac.esa.int/"
TARGET = "3205095125321700480"


def download(p, url, params, token, timeout=420):
    C.mkdir(parents=True, exist_ok=True)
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
        {
            "RETRIEVAL_TYPE": kind,
            "ID": ",".join(ids),
            "RELEASE": "Gaia DR4",
            "FORMAT": "csv",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "VALID_DATA": "false",
        },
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


def compact(d, blind=False):
    """Turn AF samples into a single astrometric visit. Do not use AGIS
    membership as a selection on the size of the displacement.
    """
    out = []
    lost = []
    assert d.transit_id.is_unique
    for row in d.itertuples():
        t = vector(row.obs_time_tcb) / 86400e9 + 5197.5
        theta = vector(row.scan_pos_angle)
        p, ac = row.parallax_factor_al, row.parallax_factor_ac
        ok = np.isfinite(t + theta + p + ac + row.obs_time_bary_corr)
        ok[0] = False
        if not blind:
            y = vector(row.centroid_pos_al)
            e = vector(row.centroid_pos_error_al)
            ok &= np.isfinite(y + e) & (e > 0)
        if ok.sum() < 3:
            lost.append(row.transit_id)
            continue
        ang = np.deg2rad(np.median(theta[ok]))
        c, s = np.cos(ang), np.sin(ang)
        sat = -np.array([[c, s], [s, -c]]) @ [p, ac]
        tc = np.median(t[ok])
        bjd = tc + row.obs_time_bary_corr / 86400e9
        record = [bjd, tc, *sat, c, s, p]
        if not blind:

            def center(k, y=y, e=e):
                value = np.median(y[k])
                sigma = max(np.median(e[k]), np.median(abs(y[k] - value)) * 1.4826)
                return value, 1.2533 * sigma / np.sqrt(k.sum())

            used = (
                np.array(
                    [
                        i.strip() == "true"
                        for i in row.used_by_agis_al.strip("()").split(",")
                    ]
                )
                & ok
            )
            record.extend(
                [
                    *center(ok),
                    ok.sum(),
                    used.sum(),
                    *(center(used) if used.sum() >= 3 else [0, 0]),
                    int(row.blended or row.multipeak),
                    np.median(vector(row.gates)[ok]),
                    np.nanmedian(vector(row.colour_factor_al)[ok]),
                    row.g_class,
                ]
            )
        out.append((row.transit_id, record))
    out.sort(key=lambda item: item[1][0])
    return np.array([r[1] for r in out], float), [r[0] for r in out], lost


def tap(q,p):
 if p.exists():return pd.read_csv(p,dtype={'source_id':str})
 base='https://gea.esac.esa.int/tap-server/tap/'
 r=requests.post(base+'async',data={'REQUEST':'doQuery','QUERY':q,'LANG':'ADQL','FORMAT':'csv','PHASE':'RUN'},allow_redirects=False,timeout=60)
 r.raise_for_status()
 url=r.headers['Location']
 for _ in range(100):
  phase=requests.get(url+'/phase',timeout=30);phase.raise_for_status()
  if phase.text.strip()=='COMPLETED':break
  if phase.text.strip() in ('ERROR','ABORTED'):raise ValueError(requests.get(url+'/error').text[:1800])
  time.sleep(2)
 else:raise TimeoutError()
 d=requests.get(url+'/results/result',timeout=120);d.raise_for_status()
 p.write_bytes(d.content)
 return pd.read_csv(p,dtype={'source_id':str})
QUERY="select g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.astrometric_matched_transits,f.has_epoch_astrometry\nfrom gaiadr4.gaia_source g join gaiadr4.all_source_flags f on f.source_id=g.source_id\nwhere (g.phot_g_mean_mag between 4.6 and 5.85 and g.bp_rp between 0.08 and 0.78)\nor g.source_id in (1457486023639239296,2074815898041643520) or\n(g.phot_g_mean_mag<7 and 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',84.29,-80.47,0.09)))"

BENCH = ["4623036865373793408","1457486023639239296"]
CUT=7936.875

def pool():
    d=tap(QUERY,C/'field.csv')
    assert len(d)==905
    g=d[d.source_id.eq(TARGET)].iloc[0]
    f=d[d.has_epoch_astrometry & ~d.source_id.isin([TARGET,*BENCH])].copy()
    ra,dec=np.deg2rad(f.ra),np.deg2rad(f.dec)
    tilt=np.deg2rad(23.439)
    lat=np.rad2deg(np.arcsin(np.cos(tilt)*np.sin(dec)-np.sin(tilt)*np.cos(dec)*np.sin(ra)))
    f['selection']=((f.phot_g_mean_mag-g.phot_g_mean_mag)/.13)**2+((f.bp_rp-g.bp_rp)/.15)**2+((abs(lat)-24)/28)**2
    return f.sort_values(['selection','source_id']).head(48)

def controls():
    from concurrent.futures import ThreadPoolExecutor
    sample=pool()
    names=sample.source_id.tolist()
    groups=[[i] for i in BENCH]+[names[k:k+4] for k in range(0,48,4)]
    with ThreadPoolExecutor(4) as ex:
        blocks=list(ex.map(data,groups))
    raw=pd.concat(blocks,ignore_index=True)
    vals={'roster':np.array(BENCH+names),'selection':sample[['ra','dec','phot_g_mean_mag','bp_rp','selection']].to_numpy()}
    for i,sid in enumerate(BENCH+names):
        a,_,lost=compact(raw[raw.source_id==sid])
        vals['a'+str(i)]=a
        vals['loss'+str(i)]=len(lost)
        print(i,sid,len(a),len(lost),flush=True)
    np.savez_compressed('stars.npz',**vals)

def geometry():
    """Archive times, parallax and scan directions. Never read position vectors here."""
    a,k,lost=compact(data([TARGET]),blind=True)
    np.savez_compressed('design.npz',a=a,keys=np.array(k),missing=np.array(sorted(lost)))

def release(early=True):
    d=np.load("design.npz",allow_pickle=False)
    chosen=(d["a"][:,0]<CUT)==early
    keys=d["keys"][chosen]
    raw=data([TARGET])
    a,k,missing=compact(raw[raw.transit_id.isin(keys)])
    labels="jd_tcb scan_n scan_e parallax_factor along_scan error n_af n_agis pos_agis err_agis flag gate colour class".split()
    tab=pd.DataFrame(a[:,[0,4,5,6,*range(7,17)]],columns=labels)
    tab.insert(0,"transit_id",k)
    print('excluded',missing,'visits',tab.shape)
    tab.to_csv("early.csv" if early else "late.csv",index=False,lineterminator="\n",float_format="%.15g")
