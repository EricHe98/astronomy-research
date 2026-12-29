"""Match 1041, 1008 and both 1006 visits with the two frozen search radii."""
import json
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.spatial import cKDTree

from census import RR,unit
from november import ARC,match,write
from october_catalogues import manifest,path
from shape_columns import DIR,COLS
from october_match import read,locate,controls,EXPTIME


def label(r):
    return r["utc"][:10]


def run():
    x=match()
    rows=sorted(manifest(["1041","1008","1006"]),key=lambda r:(r["utc"],r["detector"]))
    stars=unit(x.ra,x.dec)
    refs,members=controls(x,stars,rows,comparison="1006")
    points=np.vstack([stars,refs])
    print(len(refs),"references for",len(members),"stars",flush=True)
    # Derive anchor positions from 18 October alone. The reference locations are
    # themselves the chosen clean 18 October detections.
    fixed=points.copy()
    anchor=np.full(len(stars),np.nan)
    for r in rows:
        if r["program"]!="1041":
            continue
        data=read(r)
        j,d,ok,*_=locate(points,data)
        keep=np.flatnonzero(ok[:len(stars)]&np.isnan(anchor))
        fixed[keep]=data[0][j[keep]]
        anchor[keep]=d[keep]
    eligible=np.r_[anchor<=.25,np.ones(len(refs),bool)]
    np.save(RR/"anchor.npy",anchor)
    chunks=[]
    audits=[]
    flags=[]
    trees=[cKDTree(p) for p in (points,fixed)]
    for k,r in enumerate(rows):
        data=read(r)
        date=label(r)
        dt=EXPTIME.get(r["program"],60.08694)
        t=Time(r["utc"][:23],format="isot",scale="utc").mjd+dt/172800
        # Reduce the search to the enclosing sphere plus a generous 2 arcsec.
        centre=data[0].mean(axis=0)
        extent=np.linalg.norm(data[0]-centre,axis=1).max()+2/ARC
        for mode,arr,rad,tree in zip(["broad","locked"],[points,fixed],[.35,.06],trees):
            ids=np.asarray(tree.query_ball_point(centre,extent),int)
            if mode=="locked":
                ids=ids[eligible[ids]]
            j,d,used,near,single,unique=locate(arr[ids],data,rad)
            ii=ids[used]
            if mode=="broad" and date!="2026-10-24" and np.any(ii<len(x)):
                # read() excludes nonfinite catalogue positions before its spatial index.
                coords=pd.read_parquet(path(r),columns=["ra_psf","dec_psf"])
                ok=np.isfinite(coords.ra_psf)&np.isfinite(coords.dec_psf)
                form=pd.read_parquet(DIR/(r["name"]+".parquet"),columns=COLS)
                assert len(form)==len(coords)
                use=ii<len(x)
                f=form.loc[ok].iloc[j[used][use]]
                flags.append(pd.DataFrame(dict(ogle=x.ogle.to_numpy()[ii[use]],date=date,
                    extended=f.is_extended.to_numpy(int),warning=(f.warning_flags.to_numpy()!=0).astype(int))))
            if len(ii):
                chunks.append(pd.DataFrame(dict(idx=ii,arm=mode,date=date,detector=r["detector"],
                    mjd=t,sep=d[used],flux=data[2][j[used]],err=data[3][j[used]])))
            for kind,mask in [("target",ids<len(x)),("reference",ids>=len(x))]:
                audits.append(dict(name=r["name"],arm=mode,kind=kind,near=(near&mask).sum(),
                    multiple=(near&~single&mask).sum(),shared=(single&~unique&mask).sum(),
                    bad=(unique&~used&mask).sum(),used=(used&mask).sum()))
        if k%300==0:
            print(k+1,"of",len(rows),flush=True)
    table=pd.concat(chunks,ignore_index=True)
    table.to_parquet(RR/"reserve.parquet",index=False)
    (RR/"reserve_members.json").write_text(json.dumps({k:(len(x)+v).tolist() for k,v in members.items()}))
    flags=pd.concat(flags,ignore_index=True).groupby(["ogle","date"]).agg(
        extended=("extended","sum"),warnings=("warning","sum"),n=("extended","size")).reset_index()
    write(flags,"shape_reserve_ledger.csv")
    write(pd.DataFrame(audits),"reserve_counts.csv")
    print(table.groupby(["arm","date"]).size().to_string())


if __name__=="__main__":
    run()
