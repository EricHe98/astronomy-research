"""Coordinate and timing screen for the two heated-binary groups in Schaffenroth I."""
from pathlib import Path
from hashlib import sha256
import io
import json
import re
import unicodedata
import numpy as np
import pandas as pd
import pypdf
import requests
from astroquery.mast import MastMissions
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/"data/cache/irradiated"
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CAT="J/ApJS/258/16/tess-ebs"
RX=re.compile(r"^(.+?)\s+(\d{1,3}\.\d+)\s+([+-]?\d{1,2}\.\d+)\s+(\S+)\s+((?:[+-]?\d+\.\d+\s+){5}\S+\s+\d+(?:\.\d+)?)")


def save(t,key):
    t.to_csv(HERE/(key+".csv"),index=False,lineterminator="\n",float_format="%.12g")


def sample():
    C.mkdir(exist_ok=True,parents=True)
    f=C/"2207.02001.pdf"
    if not f.exists():
        r=requests.get("https://arxiv.org/pdf/2207.02001",timeout=120)
        r.raise_for_status()
        assert r.content.startswith(b"%PDF")
        f.write_bytes(r.content)
    doc=pypdf.PdfReader(str(f))
    rows=[]
    group="reflection"
    for page in [16,17,18]:
        for line in doc.pages[page-1].extract_text().splitlines():
            s=unicodedata.normalize("NFKC",line.strip()).replace("−","-")
            if s.startswith("HW Vir systems"):
                group="HW Vir"
            if s.startswith("Ellipsoidal"):
                break
            m=RX.match(s)
            if not m:
                if re.match(r"^(?:[0-9]{5}|K2 |FFI )",s):
                    raise ValueError(s)
                continue
            label,ra,dec,typ,photo=m.groups()
            first,name=label.split(" ",1)
            if first=="K2":
                epic,name=name.split(" ",1)
                key="EPIC"+epic
            elif first=="k2-c09":
                key="K2C09-"+name.split()[0]
            elif first=="FFI":
                key="FFI"+name.split()[0]
            else:
                assert first.isdigit()
                key="TIC"+first
            # The reduced-proper-motion token in row TIC317804295 is malformed.
            # Neither it nor the adjacent derived columns are used in this test.
            rows.append(dict(entry=len(rows)+1,page=page,group=group,key=key,
                name=name.replace(" ”",""),ra=float(ra),dec=float(dec),classification=typ,
                g=float(photo.split()[0]),period_hr=float(photo.split()[-1])))
    t=pd.DataFrame(rows)
    assert len(t)==153 and t.key.nunique()==147
    t["duplicate"]=t.key.duplicated()
    pos=SkyCoord(t.ra,t.dec,unit="deg")
    i,j,sep,_=pos.search_around_sky(pos,35*u.arcsec)
    assert len(i[i<j])==6 and all(t.key.iloc[a]==t.key.iloc[b] for a,b in zip(i,j))
    return t,sha256(f.read_bytes()).hexdigest()


def optical():
    f=C/(CAT.replace("/","-")+".tsv")
    if not f.exists():
        r=requests.get(VIZ,params={"-source":CAT,"-out.max":"80000","-out.all":"1"},timeout=180)
        r.raise_for_status()
        assert "#Column" in r.text
        f.write_bytes(r.content)
    ls=[l for l in f.read_text(encoding="utf8").splitlines() if l and not l.startswith("#")]
    t=pd.read_csv(io.StringIO("\n".join(ls[:1]+ls[3:])),sep="\t",skipinitialspace=True)
    assert len(t)<80000 and len(t)>4500
    t["key"]="TIC"+t.TIC.astype(str)
    return t,sha256("\n".join(ls).encode()).hexdigest()


def footprints(t):
    fields=["program","detector","optical_element","productLevel","exposure_start_time","ra","dec","exposure_time"]
    collected=[]
    for start in range(0,len(t),15):
        part=t.iloc[start:start+15]
        f=C/("foot-%03d.json"%start)
        if not f.exists():
            pos=[SkyCoord(v.ra,v.dec,unit="deg") for v in part.itertuples()]
            q=MastMissions(mission="roman_wfi").query_region(coordinates=pos,radius=10*u.arcsec,
                    exposure_type="WFI_IMAGE",select_cols=fields,limit=45000)
            if len(q)>=45000:
                raise ValueError("truncated search")
            f.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
        collected.extend(json.loads(f.read_text()))
    q=pd.DataFrame(collected).drop_duplicates("fileSetName").sort_values("fileSetName")
    assert q.productLevel.str.contains("2").all()
    polygons=np.array([np.fromstring(p.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2) for p in q.s_region])
    rows=[]
    for star in t.itertuples():
        xy=polygons-[star.ra,star.dec]
        xy[:,:,0]=(xy[:,:,0]+180)%360-180
        xy*=3600*np.array([np.cos(np.deg2rad(star.dec)),1])
        edge=np.roll(xy,-1,axis=1)-xy
        n=np.stack([-edge[:,:,1],edge[:,:,0]],axis=2)
        n/=np.linalg.norm(n,axis=2)[:,:,None]
        n*=np.sign(np.sum(n*(xy.mean(axis=1)[:,None,:]-xy),axis=2))[:,:,None]
        gap=-np.max(np.sum(n*xy,axis=2),axis=1)
        selected=q[(gap>=-10)&(np.max(abs(xy),axis=(1,2))<1800)].copy()
        selected["edge_arcsec"]=gap[q.index.get_indexer(selected.index)]
        selected["entry"]=star.entry
        selected["key"]=star.key
        rows.append(selected)
    matches=pd.concat(rows,ignore_index=True).sort_values("edge_arcsec",ascending=False)
    assert set(matches.fileSetName)==set(q.fileSetName)
    hits=matches.drop_duplicates(["key","fileSetName"]).sort_values(["key","exposure_start_time"]).copy()
    hits["block"]=1+hits.groupby("key").exposure_start_time.transform(
        lambda s:(pd.to_datetime(s,format="ISO8601").diff()>pd.Timedelta("6h")).cumsum())
    save(hits[["key","entry","fileSetName","program","detector","optical_element","exposure_start_time",
               "exposure_time","edge_arcsec","block"]],"roman")
    digest=sha256("\n".join(q.fileSetName+" "+q.s_region+" "+q.exposure_start_time).encode()).hexdigest()
    return hits,digest


def main():
    t,paper=sample()
    v,catalogue=optical()
    hits,archive=footprints(t)
    save(t,"source_rows")
    # Keep the row with the highest coordinate precision for the merged record.
    d=t.assign(digits=t.ra.astype(str).str.len()+t.dec.astype(str).str.len()).sort_values(
        ["digits","entry"],ascending=[False,True]).drop_duplicates("key").sort_values("entry").drop(columns="digits")
    priors=v[v.key.isin(t.key)].copy()
    assert priors.key.is_unique
    d=d.merge(priors[["key","RAJ2000","DEJ2000","BJD0","e_BJD0","Per","e_Per"]],on="key",how="left")
    d["match_arcsec"]=np.hypot((d.ra-d.RAJ2000)*np.cos(np.deg2rad(d.dec)),d.dec-d.DEJ2000)*3600
    # Diagnostic uncertainty at endpoints, without covariance or intrinsic timing shifts.
    for tag,jd in [("early",2456658.5),("late",2460523.5)]:
        d[tag]=np.hypot(d.e_BJD0/d.Per,(jd-2457000-d.BJD0)*d.e_Per/d.Per**2)
    d["clock_screen"]=(d.match_arcsec<=10)&(abs(24*d.Per/d.period_hr-1)<.01)&(d.e_Per>0)&(
        d.e_BJD0>0)&(d.early<.04)&(d.late<.04)
    d["detectors"]=d.key.map(hits.key.value_counts()).fillna(0).astype(int)
    d["blocks"]=d.key.map(hits.groupby("key").block.max()).fillna(0).astype(int)
    save(d,"sample")
    stats=dict(source_pdf=paper,tess=catalogue,roman=archive,parents=len(t),unique=len(d),
        matches=int(d.Per.notna().sum()),clock=int(d.clock_screen.sum()),images=int((d.detectors>0).sum()))
    print(stats)
    print(d[(d.detectors>0)|d.clock_screen][["key","name","blocks","detectors","early","late","clock_screen"]].to_string(index=False))
    (HERE/"sources.json").write_text(json.dumps(stats,indent=2)+"\n")


if __name__=="__main__":
    main()
