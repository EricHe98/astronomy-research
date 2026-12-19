"""Independent passband, shared survey. Fixed-frequency OGLE V diagnostics for the entire sample."""
from archive import series,OPT
from modes import *
from windows import read,save
import pandas as pd


def run():
    rows=[]
    for a in read("optical").itertuples():
        g=a.expected if a.kind=="multimode" else a.freq
        out=dict(id=a.id,kind=a.kind,old=a.prior_multiple,I_pass=a.passes,f=a.f0,g=g,
                 diagnostic=False)
        rows.append(out)
        if not (OPT/("V-"+a.id+".dat")).exists():
            out["status"]="no_V"
            continue
        info,d=prepare(*series(a.id,"V"),a.f0)
        out.update(info)
        if d is None:
            out["status"]="coverage"
            continue
        if not np.isfinite(g):
            out["status"]="no_frequency"
            continue
        panel=panels(d)
        r=test(d,a.f0,g,panel)
        r.pop("passes")
        out.update(status="fit",**r)
        for h in [-2,-1,1,2]:
            out[f"relative{h:+d}"]=panel[0].gain(g+h*SID)/r["power"]
        out["max_daily"]=max(out[f"relative{h:+d}"] for h in [-2,-1,1,2])
        out["diagnostic"]=(r["vector_score"]>=4 and r["first"]>0 and r["last"]>0 and out["max_daily"]<1)
    p=pd.DataFrame(rows)
    assert len(p)==276 and (p.status=="no_V").sum()==9
    save(p,"visible")
    print(pd.crosstab(p.kind,p.status))
    print(p[p.diagnostic|p.kind.eq("multimode")|p.id.str.endswith(("08375","08620"))][
        ["id","kind","I_pass","status","used","amplitude","vector_score","max_daily","diagnostic"]
        ].round(4).to_string(index=False))


if __name__=="__main__":
    run()
