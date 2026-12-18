"""Published measurements and geometric leverage of the six reported neighbours. No image reads."""
import json

import numpy as np
import pandas as pd
import requests

from windows import CACHE,HERE,query

TAP="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
# Numbers in Fung, 2026-12-17, roman-1087-kepler-companions, Methods and results.
PRIOR={827:(1.225,3.14),1906:(1.726,5.13),1752:(2.191,5.56),1134:(2.250,6.75),
       1254:(2.280,4.42),620:(2.382,5.77)}


def read(name,sql):
    dest=CACHE/(name+".json")
    if not dest.exists():
        result=requests.get(TAP,params={"query":sql,"format":"json"},timeout=100)
        result.raise_for_status()
        dest.write_bytes(result.content)
    return pd.DataFrame(json.loads(dest.read_text()))


def points(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],axis=-1)


def hits(hosts,p):
    t=query(p)
    t=t[t.productLevel.str.contains("2")]
    sky=points(hosts.ra,hosts.dec)
    out=[[] for _ in range(len(hosts))]
    edges=[]
    near=(points(t.ra.astype(float),t.dec.astype(float))@sky.T).max(axis=1)>np.cos(np.deg2rad(.25))
    for row in t[near].itertuples():
        poly=np.fromstring(row.s_region.removeprefix("POLYGON ICRS "),sep=" ").reshape(-1,2)
        v=points(*poly.T)
        normals=np.cross(v,np.roll(v,-1,axis=0))
        normals/=np.linalg.norm(normals,axis=1)[:,None]
        normals*=np.sign(normals@v.mean(axis=0))[:,None]
        distance=3600*np.rad2deg(np.arcsin((sky@normals.T).min(axis=1)))
        for j in np.flatnonzero((distance>-10)&(distance<=5)):
            edges.append((hosts.iloc[j].hostname,row.fileSetName,round(float(distance[j]),3)))
        for j in np.flatnonzero(distance>5):
            out[j].append(row.fileSetName)
    return [sorted(a) for a in out],sorted(set(edges))


def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    names=",".join("'Kepler-"+str(i)+"'" for i in PRIOR)
    h=read("hosts","select hostname,pl_name,ra,dec,sy_dist,sy_pmra,sy_pmdec,sy_kepmag,pl_rade,pl_trandep,pl_orbper,gaia_dr3_id from pscomppars where hostname in ("+names+")")
    assert h.hostname.nunique()==6 and len(h)==8
    planets=",".join("'"+n+"'" for n in h.pl_name)
    cols="kepid,kepoi_name,kepler_name,koi_disposition,koi_depth"
    for ref in ("dicco","dikco"):
        for axis in ("mra","mdec","msky"):
            cols+=f",koi_{ref}_{axis},koi_{ref}_{axis}_err"
    t=read("dr25_both",f"select {cols} from q1_q17_dr25_koi where kepler_name in ("+planets+")")
    rows=h.merge(t,left_on="pl_name",right_on="kepler_name",validate="one_to_one").sort_values("pl_name")
    assert len(rows)==8
    edges=[]
    for p in ("1087","1042"):
        contained,other=hits(rows,p)
        edges.extend(other)
        rows["frames_"+p]=["|".join(k) for k in contained]
    pd.DataFrame(edges,columns=["host","file","edge_arcsec"]).to_csv(
        HERE/"edge_cases.csv",index=False,lineterminator="\n")
    values=[PRIOR[int(x.split("-")[1])] for x in rows.hostname]
    rows["reported_sep_arcsec"],rows["reported_contrast_F146"]=zip(*values)
    rows["motion_15yr_arcsec"]=np.hypot(rows.sy_pmra,rows.sy_pmdec)*15/1000
    rows["max_contrast_Kp_total_eclipse"]=2.5*np.log10(1e6/rows.koi_depth-1)
    rows["static_radial_gap_arcsec"]=rows.reported_sep_arcsec-rows.koi_dicco_msky
    rows.to_csv(HERE/"kepler_priors.csv",index=False,lineterminator="\n")
    for v in rows.itertuples():
        print(v.pl_name,len(v.frames_1087.split("|")) if v.frames_1087 else 0,bool(v.frames_1042),
              round(v.motion_15yr_arcsec,3),v.koi_dicco_msky,v.koi_dicco_msky_err,
              v.koi_dikco_msky,v.koi_dikco_msky_err,round(v.max_contrast_Kp_total_eclipse,2))


if __name__=="__main__":
    main()
