"""Exposure metadata and catalogue photometry only. No new epoch fluxes."""
from pathlib import Path
from hashlib import sha256
import io
import json
import numpy as np
import pandas as pd
import requests
import astropy.coordinates as ac
import astropy.units as au
from astropy.time import Time
from astroquery.mast import MastMissions
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
CACHE=HERE.parents[1]/"data/cache/kepler451"
BANDS="F062 F087 F106 F129 F146 F158 F184 F213".split()
STAR="2080063931448749824"
T0=2455276.60843
PER=.125765282
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CAT={"2mass":("II/246/out","_r,2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,prox,cc_flg"),
     "gaia":("I/355/gaiadr3","_r,Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,Gmag,BP-RP,RUWE,VarFlag")}


def save(df,name):
    df.to_csv(HERE/(name+".csv"),index=False,float_format="%.12g",lineterminator="\n")


def table(name):
    f=CACHE/(name+".tsv")
    if not f.exists():
        cat,fields=CAT[name]
        params={"-source":cat,"-c":"294.63588 46.06643","-c.rm":"8","-out":fields,"-out.max":35000,"-sort":"_r"}
        r=requests.get(VIZ,params=params,timeout=110)
        r.raise_for_status()
        assert "#ERROR" not in r.text and "#Column" in r.text
        f.write_bytes(r.content)
    l=[v for v in f.read_text(encoding="utf8").splitlines() if v.strip() and not v.startswith("#")]
    df=pd.read_csv(io.StringIO("\n".join([l[0]]+l[3:])),sep="\t",skipinitialspace=True,dtype={"Source":str})
    assert len(df)<35000
    return df,sha256("\n".join(l).encode()).hexdigest()


def references():
    a,ag=table("gaia")
    b,ab=table("2mass")
    c=np.cos(np.deg2rad(46.06643))
    d=np.column_stack([a.RA_ICRS*c,a.DE_ICRS])*3600
    k=np.column_stack([b.RAJ2000*c,b.DEJ2000])*3600
    r,h=cKDTree(d).query(k)
    u=pd.concat([b,a.iloc[h].drop(columns="_r").reset_index(drop=True)],axis=1)
    u["resid"]=r
    u["near"]=cKDTree(d[a.Gmag<18]).query(k,2)[0][:,1]
    u["ra26"]=u.RA_ICRS+u.pmRA*10.8/3.6e6/np.cos(np.deg2rad(u.DE_ICRS))
    u["dec26"]=u.DE_ICRS+u.pmDE*10.8/3.6e6
    u["target"]=u.Source==STAR
    v=u[u.target|((u.resid<1)&(u.near>5)&(u.Qflg=="AAA")&(u.RUWE<1.4)&
            (u.VarFlag!="VARIABLE")&u.ra26.notna()&u.dec26.notna())].copy()
    v=v.sort_values("resid").drop_duplicates("Source").reset_index(drop=True)
    v["2MASS"]=v["2MASS"].str.strip()
    assert sum(v.target)==1
    return v,dict(gaia=ag,twomass=ab)


def band(el):
    f=CACHE/("1043-"+el+".json")
    if not f.exists():
        cols=["program","detector","optical_element","productLevel","exposure_start_time","ra","dec","exposure_time"]
        q=MastMissions(mission="roman_wfi").query_criteria(program="1043",optical_element=el,
            exposure_type="WFI_IMAGE",select_cols=cols,limit=9500)
        if len(q)==0 or len(q)>=9500:
            raise ValueError((el,len(q)))
        f.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    return pd.DataFrame(json.loads(f.read_text()))


def phase(times):
    target=ac.SkyCoord(294.635918,46.066407,unit="deg")
    vec=ac.get_body_barycentric("earth",times)
    bjd=times.tdb.jd+vec.dot(target.cartesian).to_value(au.au)*499.004784/86400
    return bjd,((bjd-T0)/PER)%1


def main():
    CACHE.mkdir(exist_ok=True,parents=True)
    v,digests=references()
    t=v[v.target].iloc[0]
    q=pd.concat([band(el) for el in BANDS]).sort_values(["exposure_start_time","fileSetName"]).reset_index(drop=True)
    assert q.fileSetName.is_unique and q.productLevel.str.contains("2").all()
    digests["mast"]=sha256("\n".join(q.fileSetName+" "+q.s_region+" "+q.exposure_start_time+" "+q.exposure_time).encode()).hexdigest()
    q["begin"]=pd.to_datetime(q.exposure_start_time,format="ISO8601")
    q["block"]=1+(q.begin.diff()>pd.Timedelta("6h")).cumsum()
    # Small tangent-plane approximation for checking stars in each convex polygon.
    scale=np.array([np.cos(np.deg2rad(t.dec26)),1])*3600
    poly=np.array([np.fromstring(s.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2) for s in q.s_region])
    poly=(poly-[t.ra26,t.dec26])*scale
    side=np.roll(poly,-1,axis=1)-poly
    normals=np.stack([-side[:,:,1],side[:,:,0]],axis=2)
    normals/=np.linalg.norm(normals,axis=2)[:,:,None]
    normals*=np.sign(((poly.mean(axis=1)[:,None,:]-poly)*normals).sum(axis=2))[:,:,None]
    dist=-(poly*normals).sum(axis=2)
    good=dist.min(axis=1)>=-10
    z=q[good].copy()
    z["edge"]=dist[good].min(axis=1)
    xy=(v[["ra26","dec26"]].values-[t.ra26,t.dec26])*scale
    coverage=(np.einsum("ijk,lk->ijl",normals[good],xy)+dist[good,:,None]).min(axis=(0,1))
    v["min_edge"]=coverage
    v["dk"]=abs(v.Kmag-t.Kmag)
    v["dg"]=abs(v.Gmag-t.Gmag)
    v["dh"]=abs(v.Hmag-t.Hmag)
    v["dj"]=abs(v.Jmag-t.Jmag)
    v["eligible"]=(coverage>6)&(~v.target)
    save(v[v.target|(v[["dk","dg","dh","dj"]].min(axis=1)<1.2)],"comparisons")
    times=Time(z.begin.to_numpy(),format="datetime64",scale="utc")+z.exposure_time.astype(float).values/2*au.s
    z["bjd_earth"],z["phase"]=phase(times)
    z["out"]=np.minimum(z.phase%.5,.5-z.phase%.5)>.055
    save(z[["fileSetName","detector","block","optical_element","exposure_start_time","exposure_time",
             "edge","bjd_earth","phase","out"]],"windows")
    waves=np.array([.62,.87,1.06,1.29,1.46,1.58,1.84,2.13,3.4,4.6])
    out=[]
    for h in [0,.15,.35,1.]:
        t1=29564
        t2=2856
        th=(t2**4+.5*h*t1**4*(.205/.891)**2)**.25
        def ratio(temp):
            return (.164/.205)**2*np.expm1(14387.77/(waves*t1))/np.expm1(14387.77/(waves*temp))
        amplitude=(ratio(th)-ratio(t2))*np.sin(np.deg2rad(70.1))/(1+.5*(ratio(th)+ratio(t2)))
        for wl,el,amp in zip(waves,BANDS+["W1","W2"],amplitude):
            out.append(dict(band=el,microns=wl,fraction=h,day_k=th,full_fractional_range=amp))
    save(pd.DataFrame(out),"predictions")
    (HERE/"metadata.json").write_text(json.dumps(digests,indent=2)+"\n")
    print(len(q),len(z),z.block.nunique(),z.detector.unique())
    print(z.groupby("optical_element").out.agg(["sum","count"]))
    print(v[v.eligible][["dk","dg","dh","dj"]].le(.5).sum())


if __name__=="__main__":
    main()
