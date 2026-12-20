"""Catalogue geometry only, using the boxes and isolation tests of PR 16.

Do not request a period, magnitude series, fitted signal or image in this script.
Adapted from e9a8763e0ba02bc854747c2adc80e1c771ce9f9c.
"""
from pathlib import Path
from hashlib import sha256
import io
import re
import time
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
CACHE=HERE.parents[1]/"data/cache/eclipse-aliases"
SOURCES=[]
ARC=180*3600/np.pi
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TAP="https://gea.esac.esa.int/tap-server/tap/sync"
OCVS="https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/"
BOXES=("lmc","smc")
PRIOR="https://raw.githubusercontent.com/EricHe98/roman-m13g/e9a8763e0ba02bc854747c2adc80e1c771ce9f9c/investigations/eclipse-priority/"
TESS="https://mast.stsci.edu/tesscut/api/v0.1/sector"


def get(name,url,params=None):
    CACHE.mkdir(exist_ok=True,parents=True)
    path=CACHE/name
    if not path.exists():
        for i in range(5):
            try:
                r=requests.get(url,params=params,timeout=(20,190))
                r.raise_for_status()
                b=r.content
                if not b.strip() or b.lstrip().startswith(b"<") or b"#ERROR" in b:
                    raise ValueError(b[:200])
                tmp=path.with_suffix(".part")
                tmp.write_bytes(b)
                tmp.replace(path)
                break
            except (requests.RequestException,ValueError) as e:
                if i==4:
                    raise
                print(name,i,str(e)[:100],flush=True)
                time.sleep(2**(i+1))
    b=path.read_bytes()
    clean=b
    if url in (VIZ,TAP):
        clean=b"\n".join(sorted(l for l in b.splitlines() if l and not l.startswith(b"#")))
    SOURCES.append(dict(file=name,url=requests.Request("GET",url,params=params).prepare().url,
                        query=(params or {}).get("QUERY",""),length=len(b),sha256=sha256(clean).hexdigest()))
    return b


def save(v,name):
    v.to_csv(HERE/(name+".csv"),index=False,lineterminator="\n",float_format="%.15g")


def unit(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)],axis=-1)


def ang(s,ra):
    a,b,c=re.split(r"[: ]+",s.strip().lstrip("+-"))
    return (float(a)+float(b)/60+float(c)/3600)*(15 if ra else -1 if s.strip().startswith("-") else 1)


def ogle():
    series=[]
    for area in BOXES:
        for fam in ("ecl","rrlyr","dsct"):
            raw=get(area+"_"+fam+".dat",OCVS+area+"/"+fam+"/ident.dat")
            rows=[]
            for line in raw.decode("latin1").splitlines():
                if not line.strip():
                    continue
                name,kind,ra,dec=line.split()[:4]
                assert name.startswith("OGLE-") and ":" in ra and ":" in dec
                rows.append((name,kind,ang(ra,True),ang(dec,False)))
            x=pd.DataFrame(rows,columns=["ogle","kind","ra","dec"])
            x["area"]=area
            x["family"]=fam
            print(area,fam,len(x),round(x.ra.min(),2),round(x.ra.max(),2),round(x.dec.min(),2),round(x.dec.max(),2),flush=True)
            series.append(x)
    allstars=pd.concat(series,ignore_index=True)
    assert allstars.ogle.is_unique
    return allstars


def gaia(area):
    segments={"lmc":[("lmc","42..134","-84..-48")],
              "smc":[("smc_east","0..41.9999999","-84..-62"),
                     ("smc_west","343..360","-84..-62")]}
    out=[]
    for tag,ra,dec in segments[area]:
        p={"-source":"I/358/veb","-out":"Source,RA_ICRS,DE_ICRS",
           "-out.max":"unlimited","RA_ICRS":ra,"DE_ICRS":dec}
        raw=get(tag+"_positions.tsv",VIZ,p).decode("latin1")
        rows=[k for k in raw.splitlines() if re.match(r"^ *[0-9]{18,19}\t",k)]
        assert len(rows)>0 and "truncated" not in raw.lower()
        x=pd.read_csv(io.StringIO("\n".join(rows)),sep="\t",names=["source_id","ra","dec"],
                      dtype={"source_id":str},skipinitialspace=True)
        a,b=map(float,ra.split(".."))
        c,d=map(float,dec.split(".."))
        assert x.ra.between(a,b).all() and x.dec.between(c,d).all()
        out.append(x)
    q=pd.concat(out,ignore_index=True).sort_values("source_id").reset_index(drop=True)
    q["area"]=area
    print(area,"all DR3 binaries in padded area",len(q),flush=True)
    return q


def near(x,o,prefix):
    xyz=unit(x.ra,x.dec)
    other=unit(o.ra,o.dec)
    d,j=cKDTree(other).query(xyz,k=2)
    _,r=cKDTree(xyz).query(other)
    ix=j[:,0]
    x[prefix+"sep"]=2*ARC*np.arcsin(d[:,0]/2)
    x[prefix+"next"]=2*ARC*np.arcsin(d[:,1]/2)
    x[prefix+"mutual"]=r[ix]==np.arange(len(x))
    return o.iloc[ix].reset_index(drop=True)


def main():
    allstars=ogle()
    o=allstars[allstars.ogle.str.contains("-ECL-")].reset_index(drop=True)
    assert len(o)==67971 and o.kind.eq("CV").sum()==2
    x=pd.concat([gaia(a) for a in BOXES],ignore_index=True)
    assert x.source_id.is_unique
    closest=near(x,allstars,"")
    x["ogle"]=closest.ogle
    x["selected"]=x.sep.le(.4)&x.next.gt(2)&x.mutual&x.ogle.isin(o.ogle)&closest.kind.isin(["C","NC"])
    x["roman_box"]=x.ra.between(79.30,81.26)&x.dec.between(-70.05,-69.06)
    # Record a reason for every ground entry, including those with no Gaia counterpart.
    g=near(o,x,"gaia_")
    o["source_id"]=g.source_id
    # A single categorical reason is assigned in the following order.
    o["reason"]=np.select([o.kind.eq("CV"),o.gaia_sep.gt(.4),~o.ogle.eq(g.ogle),~g.mutual,g.next.le(2)],
                          ["cataclysmic","outside","reverse","multiple","crowded"],default="match")
    sel=o[o.reason.eq("match")]
    assert sel.source_id.is_unique and set(sel.source_id)==set(x.loc[x.selected,"source_id"])
    prior=get("old_exceptions.csv",PRIOR+"exceptions.csv")
    ex=pd.read_csv(io.BytesIO(prior),dtype={"source_id":str,"dr4":str})
    assert len(ex)==18 and set(ex.source_id)<=set(sel.source_id)
    print(o.groupby(["area","reason"]).size().to_string())
    print("Roman box",x.loc[x.selected,"roman_box"].sum())
    # An ID outside the match radius must not be mistaken for a counterpart.
    o.loc[o.gaia_sep.gt(.4),"source_id"]=None
    save(o[["ogle","kind","source_id","gaia_sep","reason"]],"ground_roster")
    save(x.loc[x.selected,["source_id","ogle","ra","dec","sep","next","roman_box"]],"space_roster")
    save(pd.DataFrame(SOURCES),"position_sources")


if __name__=="__main__":
    main()
