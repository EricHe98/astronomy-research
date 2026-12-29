"""Match both October dates independently of the November variability search."""
import json

from astropy.time import Time
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

from census import HERE, RR, unit, catalogue
from november import ARC, match, write
from october_catalogues import path, manifest

EXPTIME={"1041":66.41188,"1008":60.08694}
# Fixed before the October test. Controls are selected on the first October date alone.
RADIUS=.35
MAX_CONTROL=60
MIN_CONTROL=10


def read(r):
    t=pq.read_table(path(r)).to_pandas()
    seen=np.isfinite(t.ra_psf)&np.isfinite(t.dec_psf)
    valid=(t.psf_flags==0)&(t.psf_flux>0)&(t.psf_flux_err>0)&np.isfinite(t.psf_flux)&np.isfinite(t.psf_flux_err)
    sky=unit(t.ra_psf[seen],t.dec_psf[seen])
    return sky,cKDTree(sky),t.psf_flux.to_numpy(float)[seen],t.psf_flux_err.to_numpy(float)[seen],valid.to_numpy()[seen]


def locate(points,data,radius=RADIUS):
    sky,tree,f,e,good=data
    d,i=tree.query(points,k=2,distance_upper_bound=radius/ARC)
    j=i[:,0]
    near=j<len(f)
    single=near&(i[:,1]==len(f))
    shared=np.bincount(j,minlength=len(f)+1)[j]>1
    unique=single&~shared
    used=unique&np.r_[good,False][j]
    return j,d[:,0]*ARC,used,near,single,unique


def controls(parent,stars,rows,comparison='1008'):
    opt=pd.DataFrame(catalogue())
    variables=pd.read_parquet(RR/"variables.parquet",columns=["ra","dec"])
    catalog=cKDTree(np.vstack([unit(opt.ra,opt.dec),unit(variables.ra,variables.dec)]))
    pool={}
    for r in rows:
        if r["program"]!="1041":
            continue
        current=np.flatnonzero((parent.n_1041>0)&(parent['n_'+comparison]>0)&~parent.ogle.isin(pool))
        if not len(current):
            break
        sky,tree,f,e,good=read(r)
        for j in current:
            ids=np.asarray(tree.query_ball_point(stars[j],45/ARC),int)
            if not len(ids):
                continue
            dist=np.linalg.norm(sky[ids]-stars[j],axis=1)*ARC
            sel=(dist>=3)&good[ids]&(f[ids]>=25000)&(f[ids]<=120000)
            ids=ids[sel][np.argsort(dist[sel])]
            if not len(ids):
                continue
            second=tree.query(sky[ids],k=2)[0][:,1]*ARC
            clean=(catalog.query(sky[ids])[0]*ARC>1.5)&(second>.7)
            ids=ids[clean][:MAX_CONTROL]
            if len(ids)>=MIN_CONTROL:
                pool[parent.ogle.iloc[j]]=sky[ids]
    # Deduplicate references by position before matching in subsequent frames.
    all_points=np.vstack(list(pool.values()))
    pairs=cKDTree(all_points).query_pairs(.20/ARC,output_type="ndarray")
    ids=np.arange(len(all_points))
    for a,b in pairs:
        ids[b]=min(ids[a],ids[b])
    _,ia,inv=np.unique(ids,return_index=True,return_inverse=True)
    members={}
    k=0
    for name,v in pool.items():
        members[name]=inv[k:k+len(v)]
        k+=len(v)
    return all_points[ia],members


def extract():
    x=match()
    stars=unit(x.ra,x.dec)
    rows=sorted(manifest(),key=lambda r:(r["utc"],r["detector"]))
    refs,members=controls(x,stars,rows)
    print(len(refs),"local comparisons for",len(members),"targets",flush=True)
    points=np.vstack([stars,refs])
    counts=[]
    chunks=[]
    for k,r in enumerate(rows):
        data=read(r)
        j,d,used,near,single,unique=locate(points,data)
        ii=np.flatnonzero(used)
        t=Time(r["utc"][:23],scale="utc",format="isot").mjd+EXPTIME[r["program"]]/172800
        chunks.append(pd.DataFrame(dict(idx=ii,program=r["program"],detector=r["detector"],mjd=t,
            sep=d[ii],flux=data[2][j[ii]],err=data[3][j[ii]],key=r["name"])))
        for kind,sl in [("targets",slice(len(x))),("controls",slice(len(x),None))]:
            counts.append(dict(name=r["name"],kind=kind,near=near[sl].sum(),multiple=(near&~single)[sl].sum(),
                               shared=(single&~unique)[sl].sum(),bad=(unique&~used)[sl].sum(),used=used[sl].sum()))
        if k%100==0:
            print(k+1,"of",len(rows),flush=True)
    write(pd.DataFrame(counts),"october_counts.csv")
    data=pd.concat(chunks,ignore_index=True)
    data.to_parquet(RR/"matched.parquet",index=False)
    (RR/"members.json").write_text(json.dumps({k:(len(x)+v).tolist() for k,v in members.items()}))
    print(data.groupby(["program",data.idx<len(x)]).size().to_string())


if __name__=="__main__":
    extract()
