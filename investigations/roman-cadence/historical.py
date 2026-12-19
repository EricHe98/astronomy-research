"""Independent OGLE-II tests at fixed OGLE-IV frequencies for 08375 and every neighbour in the box."""
import io
import tarfile
from bs4 import BeautifulSoup
from windows import *
from modes import epochs,pair,mad,solve,SID

SITE="https://ogledb.astrouw.edu.pl/~ogle/photdb/"
LEAD="OGLE-LMC-DSCT-08375"


def get(typ,box=None):
    suffix="" if box is None else "-"+box["id"][-5:]
    path=C/("series-"+typ+suffix+".bin")
    if not path.is_file():
        case=requests.Session()
        doc=BeautifulSoup(case.get(SITE+"phot_query.html",timeout=60).content,"html.parser")
        p={a["name"]:a.get("value","on") for a in doc.select("input[checked]")}
        p.update(dbtyp=typ,db_target="lmc",use_ra="on",use_decl="on",valmin_ra="05:19:34.49",
                 valmax_ra="05:19:35.43",valmin_decl="-69:36:09",valmax_decl="-69:36:04",pagelen="50",maxobj="20")
        if box is not None:
            p.update({key:value for key,value in box.items() if key!="id"})
        d=case.post(SITE+doc.form["action"],data=p,timeout=100)
        d.raise_for_status()
        query=BeautifulSoup(d.content,"html.parser")
        if query.form is None:
            raise ValueError("No results form for "+str(box))
        params={i.get("name"):i.get("value") for i in query.form.select("input[type=hidden]")}
        params.update(points="good",data="phot",db="DIA" if typ=="dia2" else "PSF")
        r=case.post(SITE+query.form["action"],data=params,timeout=100)
        r.raise_for_status()
        assert r.content.startswith(b"\x1f\x8b")
        path.write_bytes(r.content)
    with tarfile.open(path) as f:
        for part in f:
            if part.isfile() and part.name.endswith(".dat"):
                assert part.size<200000
                raw=f.extractfile(part).read()
                star=int(Path(part.name).stem.split("_")[-1])
                label=Path(part.name).stem.upper().replace("_I_","_") if box else star
                yield label,sha256(raw).hexdigest(),np.loadtxt(io.BytesIO(raw),usecols=(0,1,2)).T


def base(t,y,e,f,g):
    h=epochs(t)
    d=np.column_stack([h==k for k in np.unique(h)])
    x=np.column_stack([d,pair(t,2*f),pair(t,3*f),pair(t,f),pair(t,g)])
    w0=np.clip(np.median(e)/e,.5,2.)**2
    w=w0
    for iteration in range(4):
        b=solve(x,y,w)
        r=y-x@b
        if iteration<3:
            sigma=max(mad(r),np.median(e))
            w=w0*np.minimum(1.,3*sigma/np.maximum(abs(r),1.e-10))
    return x,w,b,r


def fit(t,y,e,f,g):
    x,w,b,r=base(t,y,e,f,g)
    cov=np.linalg.inv(x.T@(w[:,None]*x))*(w@r**2)/(len(y)-x.shape[1])
    h=epochs(t)
    leave=[base(t[h!=k],y[h!=k],e[h!=k],f,g)[2][-4:] for k in np.unique(h)]
    row=dict(n=len(t),seasons=len(leave),first=t.min(),last=t.max(),scatter=mad(r))
    alt=[]
    for name,sl,frequency in [("primary",slice(-4,-2),f),("second",slice(-2,None),g)]:
        target=b[sl]
        amp=np.linalg.norm(target)
        v=target/amp
        error=np.sqrt(v@cov[sl,sl]@v)
        jk=np.std(np.array(leave)[:,sl]@v)*np.sqrt(len(leave)-1)
        jk2=np.sqrt(np.var(np.array(leave)[:,sl],axis=0).sum()*(len(leave)-1))
        idx=np.arange(len(b))[sl]
        u=np.delete(x,idx,axis=1)
        null=w@(y-u@solve(u,y,w))**2
        gain=null-w@r**2
        ratios=[]
        for k in [-2,-1,1,2]:
            m=np.column_stack([u,pair(t,frequency+k*SID)])
            h1=null-w@(y-m@solve(m,y,w))**2
            ratios.append(h1/gain)
            alt.append(dict(component=name,alias=k,frequency=frequency+k*SID,gain=h1,relative=h1/gain))
        for col,value in dict(amplitude=amp,cosine=target[0],sine=target[1],reg=error,jk=jk,
                             jk_vector=jk2,score=amp/max(error,jk),gain=gain,worst_alias=max(ratios)).items():
            row[name+"_"+col]=value
    return row,alt


def main():
    a=read("optical").set_index("id").loc[LEAD]
    result=[]
    variants=[]
    for kind in ["dia2","psf2"]:
        for star,digest,(t,y,e) in get(kind):
            assert np.all(np.isfinite(t+y+e)) and (e>0).all()
            q,alt=fit(t-2450000,y-np.median(y),e,a.f0,a.freq)
            result.append(dict(star=star,method=kind,sha256=digest,**q))
            variants.extend(dict(star=star,method=kind,**row) for row in alt)
    z=pd.DataFrame(result).sort_values(["method","star"])
    save(z,"historical")
    save(pd.DataFrame(variants).sort_values(["method","star","component","alias"]),"historical_aliases")
    print(z[["star","method","n","seasons","primary_amplitude","primary_score","primary_worst_alias",
             "second_amplitude","second_score","second_worst_alias"]].round(4).to_string(index=False))
    print(z[z.star==565584].drop(columns="sha256").T.round(6).to_string())


if __name__=="__main__":
    main()
