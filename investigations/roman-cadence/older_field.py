"""Apply identical old-epoch fits to published doubles and the long-visit screen, including failures."""
import argparse
from astropy.coordinates import Angle
import astropy.units as u
from historical import get,fit,LEAD
from modes import epochs
from windows import *


def box(a):
    width=2.5/3600
    dra=width/np.cos(np.deg2rad(a.dec))
    ra=lambda s:Angle(a.ra+s*dra,u.deg).to_string(unit=u.hourangle,sep=":",precision=2,pad=True)
    dec=lambda s:Angle(a.dec+s*width,u.deg).to_string(unit=u.deg,sep=":",precision=1,pad=True)
    return dict(id=a.id,valmin_ra=ra(-1),valmax_ra=ra(1),valmin_decl=dec(-1),valmax_decl=dec(1))


def sample(initial):
    t=read("targets")
    names=set(t[(t.type=="multimode")&t.late.eq(648)].id)
    if initial:
        names.update(["OGLE-LMC-DSCT-08375","OGLE-LMC-DSCT-08358"])
    else:
        q=read("stars_late")
        names.update(q[q.kind.eq("singlemode")&q.screen].id)
    ids={}
    for line in (C/"dsct-ident.dat").read_text().splitlines():
        s=line.split()
        ids[s[0]]=next((x for x in s if x.startswith("LMC_SC")),"")
    p=t[t.id.isin(names)].merge(read("optical")[["id","f0","freq","expected"]],validate="one_to_one")
    p["legacy"]=p.id.map(ids)
    p["g"]=p.expected.where(p.type.eq("multimode"),p.freq)
    return p.sort_values("id")


def run(initial,extra=False):
    locations=[]
    results=[]
    other=[]
    if extra:
        t=read("targets").merge(read("optical")[["id","f0","freq"]],on="id",validate="one_to_one")
        p=t[t.id.eq("OGLE-LMC-DSCT-08740")].copy()
        p["legacy"]="LMC_SC6_555623"
        p["g"]=p.freq
    else:
        p=sample(initial)
    for s in p.itertuples():
        query=None if s.id==LEAD else box(s)
        data=dict(id=s.id,old=s.legacy,kind=s.type,f=s.f0,g=s.g)
        print(s.id,s.legacy,query,flush=True)
        for method in ["dia2","psf2"]:
            row=dict(**data,method=method)
            series=list(get(method,query)) if s.legacy else []
            found=False
            for label,digest,(t,y,e) in series:
                label=str(label)
                if query is None:
                    label="LMC_SC7_"+label
                main=label==s.legacy
                found|=main
                key=dict(**row,star=label,matched=main)
                ok=np.isfinite(t+y+e)&(e>0)
                n=ok.sum()
                t=t[ok]-2450000
                y=y[ok]
                e=e[ok]
                h=len(np.unique(epochs(t)))
                meta=dict(**key,records=len(ok),sha256=digest)
                if n<100 or h<3:
                    results.append(dict(**meta,status="insufficient",n=n,seasons=h))
                    continue
                d,alt=fit(t,y-np.median(y),e,s.f0,s.g)
                for term in ["primary","second"]:
                    scale=max(d[term+"_reg"],d[term+"_jk_vector"])
                    d[term+"_scale"]=scale
                    d[term+"_clear"]=d[term+"_amplitude"]>=3*scale and d[term+"_worst_alias"]<1
                results.append(dict(**meta,status="fit",**d))
                other.extend(dict(**key,**v) for v in alt)
            locations.append(dict(**row,has_id=bool(s.legacy),returned=len(series),found=found,**{
                k:v for k,v in (query or {}).items() if k!="id"}))
    r=pd.DataFrame(results)
    matched=r[r.matched]
    print(matched[["id","method","n","primary_amplitude","primary_scale","primary_clear",
                   "second_amplitude","second_scale","second_worst_alias","second_clear"]].round(4).to_string(index=False))
    if not initial:
        prefix="missed_older_" if extra else "older_"
        save(pd.DataFrame(locations),prefix+"coverage")
        save(r.sort_values(["id","method","star"]),prefix+"stars")
        save(pd.DataFrame(other).sort_values(["id","method","star","component","alias"]),prefix+"alternatives")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--initial",action="store_true",help="Cache the six positives and two early examples")
    parser.add_argument("--extra",action="store_true",help="Check the alternate 08740 match separately")
    args=parser.parse_args()
    run(args.initial,args.extra)
