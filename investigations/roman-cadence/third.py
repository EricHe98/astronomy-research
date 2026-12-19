"""Independent OGLE-III epochs for each linked source. Repetition of the V diagnostic at locked periods."""
import io
import tarfile
from archive import OPT,series
from windows import *
from modes import *

URL=DURL.replace("ogle4/OCVS","ogle3/OIII-CVS")+"phot.tar.gz"


def files(wanted):
    p=C/"third-phase.tar.gz"
    if not p.exists():
        r=requests.get(URL,timeout=(25,300))
        r.raise_for_status()
        assert r.content.startswith(b"\x1f\x8b")
        p.write_bytes(r.content)
    z={}
    with tarfile.open(p,"r|gz") as f:
        for item in f:
            k=Path(item.name)
            if item.isfile() and k.stem in wanted and k.parent.name in ("I","V"):
                assert item.size<4000000
                b=f.extractfile(item).read()
                assert (k.stem,k.parent.name) not in z
                z[k.stem,k.parent.name]=b
    print("Bundle",sha256(p.read_bytes()).hexdigest(),"curves",len(z))
    return z


def diagnostic(t,y,e,f,g):
    info,d=prepare(t,y,e,f)
    if d is None:
        return dict(**info,status="coverage",passes=False)
    if not np.isfinite(g):
        return dict(**info,status="no_frequency",passes=False)
    panel=panels(d)
    r=test(d,f,g,panel)
    for h in [-2,-1,1,2]:
        r[f"daily{h:+d}"]=panel[0].gain(g+h*SID)/r["power"]
    r["max_daily"]=max(r[f"daily{h:+d}"] for h in [-2,-1,1,2])
    r["passes"]=r["vector_score"]>=4 and r["first"]>0 and r["last"]>0 and r["max_daily"]<1
    return dict(**info,**r,status="fit")


def run():
    h=read("prior_matches")
    rows=h[h.source=="OGLE-III"].merge(read("optical")[["id","freq","f0","expected","passes"]],
                                        on="id",validate="many_to_one")
    bundle=files(set(rows.name))
    out=[]
    for a in rows.itertuples():
        g=a.expected if np.isfinite(a.expected) else a.freq
        both=[]
        for band in ["I","V"]:
            if (OPT/(band+"-"+a.id+".dat")).exists():
                both.extend(series(a.id,band)[0].tolist())
        days=np.floor(both).astype(int)
        for band in ["I","V"]:
            q=dict(id=a.id,prior=a.name,kind=a.kind,sep=a.arcsec,band=band,I_pass=a.passes,f=a.f0,g=g)
            out.append(q)
            if (a.name,band) not in bundle:
                q.update(status="absent",passes=False)
                continue
            b=bundle[a.name,band]
            t,y,e=np.loadtxt(io.BytesIO(b),ndmin=2,usecols=(0,1,2)).T
            skip=np.isin(np.floor(t).astype(int),days)
            q.update(sha256=sha256(b).hexdigest(),n=len(t),overlap=skip.sum(),first_day=t.min(),last_day=t.max())
            if a.id.endswith("-01386"):
                q.update(status="shared_fallback",passes=False)
                continue
            keep=~skip
            q.update(diagnostic(t[keep],y[keep],e[keep],a.f0,g))
    z=pd.DataFrame(out)
    save(z,"third_phase")
    print(pd.crosstab(z.band,z.status))
    print("overlap",z.overlap.sum())
    print(z[z.passes|z.id.str.endswith("01317")][["id","band","kind","used","I_pass","amplitude",
            "vector_score","max_daily","passes"]].round(5).to_string(index=False))


if __name__=="__main__":
    run()
