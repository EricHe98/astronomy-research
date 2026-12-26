"""Roman comparators and window biases using independent ZTF r fluxes. No Roman pixels."""
from hashlib import sha256
import io
import json
import requests
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from basics import C as CACHE,read,HERE,save,QUAD,centered
from preflight import band
from predictions import contrast,invert

STAR="2128148190572304128"
KIC=9776718
BANDS=["F129","F158","F184"]
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CAT={"2mass":("II/246/out","_r,2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,prox,cc_flg"),
     "gaia":("I/355/gaiadr3","_r,Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,Gmag,BP-RP,RUWE,VarFlag")}


def table(name):
    f=CACHE/(name+".tsv")
    if not f.exists():
        cat,fields=CAT[name]
        params={"-source":cat,"-c":"294.33525 46.58223","-c.rm":"8","-out":fields,"-out.max":35000,"-sort":"_r"}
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
    c=np.cos(np.deg2rad(46.58223))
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




def main():
    v,hashes=references()
    t=v[v.target].iloc[0]
    a=read("clocks").set_index("KIC").loc[KIC]
    assert a.gate=="pass"
    z=pd.read_csv(CACHE/"predicted.csv")
    z=z[(z.KIC==KIC)&z.optical_element.isin(BANDS)].copy()
    z["phase"]=((z.bjd-a.anchor)/a.p)%1
    q=pd.concat([band(el) for el in BANDS]).set_index("fileSetName").loc[z.fileSetName].reset_index()
    assert len(q)==len(z)==288
    scale=np.array([np.cos(np.deg2rad(t.dec26)),1])*3600
    poly=np.array([np.fromstring(s.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2) for s in q.s_region])
    poly=(poly-[t.ra26,t.dec26])*scale
    side=np.roll(poly,-1,axis=1)-poly
    normals=np.stack([-side[:,:,1],side[:,:,0]],axis=2)
    normals/=np.linalg.norm(normals,axis=2)[:,:,None]
    normals*=np.sign(((poly.mean(axis=1)[:,None,:]-poly)*normals).sum(axis=2))[:,:,None]
    dist=-(poly*normals).sum(axis=2)
    xy=(v[["ra26","dec26"]].values-[t.ra26,t.dec26])*scale
    v["min_edge"]=(np.einsum("ijk,lk->ijl",normals,xy)+dist[:,:,None]).min(axis=(0,1))
    v["dh"]=abs(v.Hmag-t.Hmag)
    v["dj"]=abs(v.Jmag-t.Jmag)
    v["dist"]=np.hypot(*xy.T)
    v["eligible"]=(v.min_edge>6)&(~v.target)&(v.dist>10)
    save(v[v.target|(v[["dh","dj"]].min(axis=1)<.8)],"comparisons")
    z["window"]=-1
    for j,p in enumerate(QUAD):
        z.loc[abs(centered(z.phase-p))<=.05,"window"]=j
    save(z[["fileSetName","block","optical_element","detector","bjd","phase","window"]],"windows")
    r=pd.read_csv(CACHE/f"optical-{KIC}.csv")
    r=r[r.band=="r"]
    depth=read("visible").query("KIC==@KIC and band=='r'").iloc[0]
    ans=[]
    for name,h in z.groupby("optical_element"):
        q=invert(6500,depth.A,w=.62)
        shift=depth.A-contrast(6500,q,int(name[1:])/100)
        for year,f in r.groupby("season"):
            g=h[h.window>=0].copy()
            d=abs(centered(g.phase.to_numpy()[:,None]-f.px.to_numpy()[None,:]))
            g["flux"]=f.f.to_numpy()[np.argmin(d,axis=1)]
            rates=g.groupby(["window","block"]).flux.median().groupby("window").mean()
            aa=(rates[1]-rates[0])/(rates[2]+rates[3]-rates[0]-rates[1])
            ans.append(dict(band=name,year=year,nominal_change=shift,max_phase_error=np.max(d.min(axis=1)),
                         thinned_A=aa,season_A=read("optical_seasons").query("KIC==@KIC and season==@year and band=='r'").A.iloc[0]))
    b=pd.DataFrame(ans)
    save(b,"roman_thinning")
    (HERE/"comparison_hashes.json").write_text(json.dumps(hashes,indent=2)+"\n")
    print(b.groupby("band")[["nominal_change","thinned_A","season_A"]].agg(["mean","std"]).round(4))
    print(v[v.eligible][["dh","dj"]].le(.5).sum())


if __name__=="__main__":
    main()
