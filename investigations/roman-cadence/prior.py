"""Old catalogue cone matches and sampling feasibility only. No new time-series data."""
from windows import *
import io
from astropy.coordinates import SkyCoord
import astropy.units as u

OLD=DURL.replace("ogle4/OCVS","ogle3/OIII-CVS")
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

def old(name):
    file=C/("prior-"+name)
    if not file.exists():
        if name=="super.tsv":
            r=requests.get(VIZ,params={"-source":"J/AJ/140/328","-out.max":5000,"-out.all":1},timeout=100)
        else:
            r=requests.get(OLD+name,timeout=90)
        r.raise_for_status()
        assert b"<html" not in r.content[:300].lower()
        file.write_bytes(r.content)
    return file


def catalogs():
    rows=[]
    for line in old("ident.dat").read_text().splitlines():
        f=line.split()
        rows.append(dict(name=f[0],ra=degrees(f[4],True),dec=degrees(f[5]),kind=f[3]))
    a=pd.DataFrame(rows)
    modes={}
    for line in old("multimode.dat").read_text().splitlines():
        if not line.strip():
            continue
        f=line.split()
        if f[0]!="---":
            name=f[0]
        modes.setdefault(name,[]).append(f[1])
    a["periods"]=a.name.map({k:"|".join(v) for k,v in modes.items()})
    a["source"]="OGLE-III"
    lines=[l for l in old("super.tsv").read_text(encoding="utf8",errors="replace").splitlines()
           if l.strip() and not l.startswith("#")]
    d=pd.read_csv(io.StringIO("\n".join([lines[0]]+lines[3:])),sep="\t",skipinitialspace=True)
    c=SkyCoord(d.RAJ2000,d.DEJ2000,unit=(u.hourangle,u.deg))
    b=pd.DataFrame(dict(name=d["[GCN2010]"].str.strip(),ra=c.ra.deg,dec=c.dec.deg,kind=d.Type,
                        main=d.Per,ratio=pd.to_numeric(d["f1/f2"],errors="coerce"),source="SuperMACHO"))
    # The current ident.dat has two more rows than reported in the discovery paper.
    assert len(a)==2788 and len(b)==2323 and len(modes)==92
    return pd.concat([a,b],ignore_index=True)


def links(t):
    a=catalogs()
    v=SkyCoord(t.ra,t.dec,unit="deg")
    w=SkyCoord(a.ra,a.dec,unit="deg")
    i,j,d,_=w.search_around_sky(v,2*u.arcsec)
    x=a.loc[j].reset_index(drop=True)
    x.insert(0,"id",t.id.to_numpy()[i])
    x["arcsec"]=d.arcsec
    x["prior_multiple"]=x.periods.notna()|x.ratio.notna()|x.kind.eq("MULTIMODE")
    x=x.sort_values(["id","source","arcsec"])
    save(x,"prior_matches")
    return x


def shape(t,f):
    return np.column_stack([np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t)])


def score(t,f,g):
    m=np.column_stack([np.ones(len(t)),t,shape(t,f),shape(t,2*f),shape(t,3*f)])
    q=shape(t,g)
    z=q-m@np.linalg.lstsq(m,q,rcond=None)[0]
    # Smallest singular value gives the least detectable phase at a fixed frequency.
    return np.linalg.svd(z,compute_uv=False).min()/np.sqrt(len(t)/2)


def forecast(t,prior):
    x=archive()[0]
    x=x[(x.program=="1018")&x.ra.astype(float).between(79,82)]
    dt=pd.to_datetime(x.exposure_start_time,format="ISO8601")
    r=[]
    for label,sub in [("early",dt[dt.dt.day==17]),("late",dt[dt.dt.day!=17])]:
        times=(sub-sub.min()).dt.total_seconds().to_numpy()/86400
        times-=times.mean()
        assert len(times)==(216 if label=="early" else 648)
        for a in t.itertuples():
            if getattr(a,label)!=len(times):
                continue
            f=1/a.p
            signals=[score(times,f,b) for ratio in [.755,.77,.785] for b in [f*ratio,f/ratio]]
            if np.isfinite(a.p2):
                signals.append(score(times,f,1/a.p2))
            k=min(signals)
            r.append(dict(id=a.id,block=label,n=len(times),type=a.type,primary=a.p,
                weakest=k,white_se=.025/np.sqrt(len(times)/2)/k,
                beat_min=f*.215*np.ptp(times),known=bool(a.id in set(prior[prior.prior_multiple].id))))
    v=pd.DataFrame(r)
    save(v,"forecast")
    return v


def main():
    t=read("targets")
    a=links(t)
    v=forecast(t,a)
    print(a.groupby("source").prior_multiple.agg(["size","sum"]))
    print(a[a.prior_multiple].merge(t[["id","type"]],on="id")[["id","type","source","arcsec","kind","ratio","periods"]].to_string(index=False))
    print(v.groupby("block")[["weakest","white_se","beat_min"]].agg(["min","median","max"]).round(5).to_string())
    dig={n:sha256(old(n).read_bytes()).hexdigest() for n in ("ident.dat","multimode.dat","super.tsv")}
    (HERE/"prior_hashes.json").write_text(json.dumps(dig,indent=2)+"\n")


if __name__=="__main__":
    main()
