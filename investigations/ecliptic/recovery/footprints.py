"""Bound time-dependent sky coverage for the eight Tier A tracks. No target image access."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astroquery.mast import Observations, MastMissions
import numpy as np
import pandas as pd
import requests

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from orbit_test import CACHE, OUT, SOURCE, MU, T0, fit, norm, observer

EPOCHS=Time(["2026-08-01T00:00:00","2026-12-18T19:00:00"],scale="utc").mjd
CENTRE=(303.122787,-19.925674)
ASTRO="roman_13_novel_astrometry.csv"
CAT="ROMAN_ALL18_NOVEL_CATALOG.csv"
FIELDS=["detector","program","optical_element","exposure_type","productLevel","exposure_start_time","ra","dec"]
OTHER=["obs_collection","obs_id","proposal_id","instrument_name","t_min","t_max","t_exptime","filters",
       "s_ra","s_dec","s_region","dataRights","calib_level","target_name","obsid"]


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sources(fetch):
    CACHE.mkdir(exist_ok=True,parents=True)
    sha={ASTRO:load(OUT/"astrometry_sources.json")[ASTRO]["sha256"],
         CAT:"70ee033ada7b38509528b2a1d5c27898b80db63ae6ab7f905e67ae6d8380dca6"}
    for name,digest in sha.items():
        path=CACHE/name
        if fetch and not path.exists():
            r=requests.get(SOURCE+name,timeout=60)
            r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==digest
            path.write_bytes(r.content)
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    data=[]
    for name in ("region","observations"):
        path=CACHE/(name+"_20261218.json")
        if fetch and not path.exists():
            if name=="region":
                rows=MastMissions(mission="roman_wfi").query_criteria(
                    ra="290..316",dec="-28..-12",exposure_type="WFI_IMAGE",select_cols=FIELDS,limit=50000)
                assert 2160<=len(rows)<50000
                fields=rows.colnames
            else:
                rows=Observations.query_criteria(obs_collection=["HST","JWST"],s_ra=[290.,316.],
                    s_dec=[-28.,-12.],t_min=EPOCHS.tolist(),dataproduct_type="image")
                fields=OTHER
            path.write_text(json.dumps([{k:str(r[k]) for k in fields} for r in rows]),encoding="utf-8")
        data.append(load(path))
    return pd.read_csv(CACHE/ASTRO),pd.read_csv(CACHE/CAT),*data


def unit(ra,dec):
    a,b=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)),axis=-1)


def angle(x,y):
    return np.rad2deg(2*np.arcsin(np.clip(norm(x-y)/2,0,1)))


def vertices(row):
    words=row["s_region"].split()
    assert words.pop(0)=="POLYGON"
    # Multi-piece Webb footprints can repeat POLYGON and ICRS. Enclose all parts.
    words=[w for w in words if w not in ("POLYGON","ICRS")]
    xy=np.asarray(words,float).reshape(-1,2)
    assert len(xy)>=3 and np.isfinite(xy).all()
    return unit(*xy.T)


def digest(items,columns):
    record=sorted([[r[k] for k in columns] for r in items])
    return hashlib.sha256(json.dumps(record,separators=(",",":")).encode()).hexdigest()


def inventory(roman,other):
    assert len(roman)==len({r["fileSetName"] for r in roman})<50000
    visits=load(OUT/"visits.json")["rows"]
    expected={f'r{v["visit"]}_{j:04d}_wfi{det:02d}_{v["band"].lower()}'
              for v in visits for det in range(1,19) for j in range(1,v["count"]+1)}
    primary={r["fileSetName"] for r in roman if r["program"]=="1083"}
    assert len(expected)==2160 and expected==primary
    dates=Time([r["exposure_start_time"] for r in roman],scale="utc").mjd
    positive=dates[[r["program"]=="1083" for r in roman]]
    ref=unit(*CENTRE)
    comparisons=[]
    count=Counter()
    for wfi,rows in [(True,roman),(False,other)]:
        for i,row in enumerate(rows):
            if wfi:
                assert "2" in row["productLevel"]
                if row["program"]=="1083":
                    continue
                lo=dates[i]
                hi=lo+1/24  # generous duration for footprint screening
                key=row["fileSetName"]
                origin="Roman"
                program=row["program"]
                access="L2 listed"
                center=unit(float(row["ra"]),float(row["dec"]))
            else:
                lo,hi=float(row["t_min"]),float(row["t_max"])
                key=row["obs_id"]
                origin=row["obs_collection"]
                program=row["proposal_id"]
                access=row["dataRights"]
                center=unit(float(row["s_ra"]),float(row["s_dec"]))
            if not EPOCHS[0]<=lo<=EPOCHS[1]:
                continue
            assert hi>=lo
            days=range(int(lo),int(min(hi,EPOCHS[1]))+1)
            # A cap about the reported centre containing the whole small footprint.
            radius=float(angle(vertices(row),center).max())
            assert radius<1
            edge=float(angle(ref,center))-radius
            independent=bool(hi<positive.min()-1 or lo>positive.max()+1+1/24)
            count[(origin,access,independent)]+=1
            comparisons.append((origin,key,program,access,days,edge,independent))
    return comparisons,dict(roman_files=len(roman),original=len(primary),
         programs=dict(Counter(r["program"] for r in roman)),
         start_end_mjd=[float(positive.min()),float(positive.max())],
         roman_sha256=digest(roman,FIELDS+["fileSetName","s_region"]),
         hst_jwst_sha256=digest(other,OTHER),complement=dict(Counter(t["obs_collection"] for t in other)),
         counts=[dict(archive=a,access=b,independent=c,n=n) for (a,b,c),n in sorted(count.items())])


def footprint_evidence(roman,comparisons,cat):
    rows=[]
    for source,key,program,access,days,edge,independent in comparisons:
        rows.append(dict(archive=source,dataset=key,program=program,access=access,
                         start_day=days.start,last_day=days.stop-1,independent=int(independent),
                         lower_edge_deg=round(edge,8)))
    # Test the catalogue directions on the initial detector array independently of
    # the name inventory. Project the polygon locally, then check all edge signs.
    first=load(OUT/"visits.json")["rows"][0]["visit"]
    targets={}
    for item in cat[cat.tier_class.str.startswith("Tier A")].itertuples():
        key="r"+first+"_0001_"+item.detector+"_f146"
        a,=[x for x in roman if x["fileSetName"]==key]
        poly=vertices(a)
        direction=unit(float(item.ra_14h),float(item.dec_14h))
        normal=np.cross(poly,np.roll(poly,-1,axis=0))
        dots=normal@direction
        assert np.all(dots<0) or np.all(dots>0),item.designation
        targets[item.designation]=dict(dataset=key,edge_arcsec=float(np.min(
            np.rad2deg(np.arcsin(abs(dots)/norm(normal)))*3600)))
    return rows,targets


def envelope(r,v,rho):
    # Enclose all accepted states plus the saved illustrative fits, including failures.
    # A day uses its Earth position at UTC noon. The conservative padding is in au.
    day=np.arange(int(EPOCHS[0]),int(EPOCHS[1])+1)
    tt=Time(day+.5,format="mjd",scale="utc")
    earth=(get_body_barycentric("earth",tt)-get_body_barycentric("sun",tt)).xyz.to_value(u.au).T
    dt=(tt.tdb-T0).to_value(u.day)
    ref=unit(*CENTRE)
    radius=norm(r)
    span=max(abs(dt))+2
    assert max(rho)<86 and min(radius)-np.sqrt(2*MU/6)*span>6
    assert max(norm(v))<np.sqrt(2*MU/6)
    caps={}
    for d,t,e in zip(day,dt,earth):
        # State vector is at emission. Clock, daily rounding, change in light time,
        # observer displacement and small ephemeris terms are in the 0.08 au budget.
        x=r+v*t-e
        distance=norm(x)
        margin=.08+.5*MU*((abs(t)+2)/6)**2
        assert np.all(distance>margin)
        width=angle(x/distance[:,None],ref)+np.rad2deg(np.arcsin(margin/distance))
        caps[int(d)]=float(width.max())
    return caps


def estimate(df,cat,comparisons):
    result={}
    exposures=[]
    obs,_=observer()
    old=load(OUT/"orbit_compatibility.json")["tracks"]
    subset=cat[cat["tier_class"].str.startswith("Tier A")]
    assert list(subset.designation)==[f"NMSR{i:02d}" for i in range(1,9)]
    for item in subset.itertuples():
        name=item.designation
        track=df[df.designation==name]
        fit0=fit(track,obs)
        for key,s in fit0["solutions"].items():
            assert abs(s["chi2"]-old[name]["solutions"][key]["chi2"])<1.e-7
        r,v,rho=fit(track,obs,return_states=True)
        accepted=len(r)
        minimum=float(rho.min()) if accepted else None
        # All previous examples, including near-8 au rejections, expand the footprint.
        # None is assigned statistical weight or treated as validated by this operation.
        extra=list(old[name]["solutions"].values())
        r=np.vstack([r,[s["xyz_au"] for s in extra]])
        v=np.vstack([v,[s["velocity_au_day"] for s in extra]])
        rho=np.r_[rho,[s["rho_au"] for s in extra]]
        caps=envelope(r,v,rho)
        per={}
        for origin in ("Roman","JWST","HST"):
            rows=[a for a in comparisons if a[0]==origin]
            if not rows:
                per[origin]=None
                continue
            possible=[]
            values=[]
            for _,key,program,access,days,edge,independent in rows:
                widest=max(caps[d] for d in days)
                gap=edge-widest
                values.append((gap,key,program,access,independent))
                if gap<=0:
                    possible.append(key)
            gap,nearest,program,access,independent=min(values)
            per[origin]=dict(n=len(rows),min_clearance_deg=gap,closest=nearest,program=program,
                             access=access,independent=independent,possible=possible)
        result[name]=dict(f146_mag=float(item.f146_mag),ra=float(item.ra_14h),dec=float(item.dec_14h),
                          accepted=accepted,min_rho_au=minimum,extra_examples=len(extra),
                          max_extent_deg=max(caps.values()),archives=per)
        for d,ang in caps.items():
            exposures.append(dict(name=name,day_mjd=d,cap_deg=round(ang,7)))
        print(name,accepted,round(max(caps.values()),2),
              {k:round(a["min_clearance_deg"],3) for k,a in per.items() if a},flush=True)
    return result,exposures


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    df,cat,roman,other=sources(args.fetch)
    comparisons,meta=inventory(roman,other)
    all_rows,meta["position_controls"]=footprint_evidence(roman,comparisons,cat)
    result,rows=estimate(df,cat,comparisons)
    data=dict(snapshot="2026-12-18",interval_mjd=EPOCHS.tolist(),field_centre_deg=CENTRE,
              inventory=meta,objects=result)
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    checks=io.StringIO()
    w=csv.DictWriter(checks,fieldnames=list(all_rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(all_rows,key=lambda r:(r["archive"],r["dataset"])))
    for name,txt in [("coverage.json",json.dumps(data,indent=2,allow_nan=False)+"\n"),
                     ("daily_caps.csv",buf.getvalue()),("archive_edges.csv",checks.getvalue())]:
        if args.check:
            assert (HERE/name).read_text()==txt
        else:
            (HERE/name).write_text(txt,encoding="utf-8",newline="\n")
