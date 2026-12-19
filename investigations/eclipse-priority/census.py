"""Position-only OGLE census. Keep the independent periods and Gaia epochs sealed."""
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
CACHE=HERE.parents[1]/"data/cache/eclipse-priority"
SOURCES=[]
ARC=180*3600/np.pi
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TAP="https://gea.esac.esa.int/tap-server/tap/sync"
OCVS="https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/"
BOXES=("lmc","smc")
COLS=("s.source_id,s.ra,s.dec,s.phot_g_mean_mag,s.bp_rp,s.pmra,s.pmdec,"
      "s.ipd_frac_multi_peak,s.ruwe,e.frequency,e.frequency_error,e.global_ranking,"
      "e.model_type,e.derived_primary_ecl_depth,e.derived_secondary_ecl_depth,e.reduced_chi2")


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


def historical():
    params={"-source":"J/AcA/66/421/ecl","-out":"Star,Type,RAJ2000,DEJ2000","-out.max":"unlimited"}
    z=get("original.tsv",VIZ,params).decode("latin1").splitlines()
    rows=[]
    for line in z:
        if not line.startswith("OGLE-"):
            continue
        name,kind,ra,dec=[v.strip() for v in line.split("\t")]
        rows.append((name,kind,ang(ra,True),ang(dec,False)))
    t=pd.DataFrame(rows,columns=["old_name","old_kind","ra","dec"])
    print("Original",len(t),t.old_kind.value_counts().to_dict(),flush=True)
    assert len(t)==48605 and t.old_name.is_unique
    return t


def gaia(area):
    segments={"lmc":[("lmc","42..134","-84..-48")],
              "smc":[("smc_east","0..41.9999999","-84..-62"),
                     ("smc_west","343..360","-84..-62")]}
    out=[]
    for tag,ra,dec in segments[area]:
        p={"-source":"I/358/veb","-out":"Source,RA_ICRS,DE_ICRS,Rank,Freq,ModelType,DepthE1,DepthE2,rchi2",
           "-out.max":"unlimited","RA_ICRS":ra,"DE_ICRS":dec,"Freq":">1.41176470"}
        raw=get(tag+"_wide.tsv",VIZ,p).decode("latin1")
        rows=[k for k in raw.splitlines() if re.match(r"^ *[0-9]{18,19}\t",k)]
        assert len(rows)>0
        names="source_id ra dec global_ranking frequency model_type derived_primary_ecl_depth derived_secondary_ecl_depth reduced_chi2".split()
        x=pd.read_csv(io.StringIO("\n".join(rows)),sep="\t",names=names,dtype={"source_id":str},skipinitialspace=True)
        x["model_type"]=x.model_type.str.strip()
        x["hours"]=24/x.frequency
        a,b=map(float,ra.split(".."))
        c,d=map(float,dec.split(".."))
        assert x.ra.between(a,b).all() and x.dec.between(c,d).all()
        assert x.hours.max()<17.0001
        out.append(x[x.hours.lt(17)])
    q=pd.concat(out,ignore_index=True).sort_values("source_id").reset_index(drop=True)
    q["area"]=area
    print(area,"DR3 rapid entries",len(q),flush=True)
    return q


def supplement(x):
    selected=sorted(x.loc[x.sep.le(2)|x.old_sep.le(2),"source_id"])
    frames=[]
    for j in range(0,len(selected),100):
        ids=selected[j:j+100]
        sql=("SELECT "+COLS+" FROM gaiadr3.vari_eclipsing_binary AS e JOIN gaiadr3.gaia_source AS s "
             "ON s.source_id=e.source_id WHERE e.source_id IN ("+",".join(ids)+")")
        params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=1000,QUERY=sql)
        name="detail_"+sha256(sql.encode()).hexdigest()[:16]+".csv"
        raw=get(name,TAP,params)
        v=pd.read_csv(io.BytesIO(raw),dtype={"source_id":str})
        assert v.source_id.is_unique and set(v.source_id)==set(ids)
        frames.append(v)
        if j%500==0:
            print("Star metadata",j,len(ids),flush=True)
    a=pd.concat(frames).set_index("source_id").loc[selected]
    y=x.set_index("source_id").loc[selected]
    for k in ["ra","dec","frequency","global_ranking"]:
        np.testing.assert_allclose(y[k],a[k],atol=1.e-8,rtol=1.e-6)
    assert a.model_type.eq(y.model_type).all()
    extras=["phot_g_mean_mag","bp_rp","pmra","pmdec","ipd_frac_multi_peak","ruwe","frequency_error"]
    return x.join(a[extras],on="source_id",validate="one_to_one")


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
    og=ogle()
    old=historical()
    x=pd.concat([gaia(a) for a in BOXES],ignore_index=True)
    assert x.source_id.is_unique
    x["seen"]=x.ra.between(79.30,81.26)&x.dec.between(-70.05,-69.06)
    z=near(x,og,"")
    h=near(x,old,"old_")
    for k in ["ogle","kind","family"]:
        x[k]=z[k]
    x["old_name"]=h.old_name
    x["old_kind"]=h.old_kind
    x["old_same_number"]=x.ogle.str.replace("-0+","-",regex=True)==x.old_name.str.replace("-0+","-",regex=True)
    x["clean"]=x.sep.le(.4)&x.next.gt(2)&x.mutual&~x.seen
    x["eclipse"]=x.clean&x.family.eq("ecl")&x.kind.isin(["C","NC"])
    x["legacy"]=x.eclipse&x.old_sep.le(.5)&x.old_next.gt(2)&x.old_mutual&x.old_same_number&x.old_kind.isin(["C","NC"])
    x["pulsator"]=x.clean&x.family.isin(["rrlyr","dsct"])
    x=supplement(x)
    x["bright"]=x.phot_g_mean_mag.le(19.5)
    x["eclipse_model"]=x.model_type.ne("ELLIPSOIDAL")
    x["low_rank"]=x.global_ranking.le(.5)
    x["ready"]=x.bright & x.eclipse_model
    stages=[]
    for area,b in x.groupby("area"):
        for tag,a in [("all",b),("new",b[~b.seen]),("within05",b[~b.seen&b.sep.le(.5)]),
                      ("clean",b[b.clean]),("eclipse",b[b.eclipse]),("legacy",b[b.legacy]),
                      ("pulsator",b[b.pulsator]),("rrlyr",b[b.pulsator&b.family.eq("rrlyr")]),
                      ("dsct",b[b.pulsator&b.family.eq("dsct")])]:
            full=tag not in ("all","new")
            stages.append(dict(area=area,group=tag,n=len(a),ready=a.ready.sum() if full else np.nan,
                low_rank=(a.ready&a.low_rank).sum() if full else np.nan,G=a.phot_g_mean_mag.median() if full else np.nan,
                period_h=a.hours.median(),rank=a.global_ranking.median(),colour=a.bp_rp.median() if full else np.nan))
    counts=pd.DataFrame(stages)
    print(counts.round(3).to_string(index=False))
    keep=x.sep.le(2)|x.old_sep.le(2)
    save(x[keep],"positions")
    save(x[~keep][["source_id","area","seen","sep","old_sep"]],"distant")
    save(counts,"support")
    save(pd.DataFrame(SOURCES),"metadata")


if __name__=="__main__":
    main()
