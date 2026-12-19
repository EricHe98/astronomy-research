"""Ground-only secondary-frequency audit, including failures, old reports and sidebands."""
from windows import read,save
from archive import sample,series
from modes import *
import pandas as pd


def run():
    t=sample()
    old=read("prior_matches")
    known=set(old[old.prior_multiple].id)
    results=[]
    trials=[]
    side=[]
    for a in t.itertuples():
        f=1/a.p
        info,d=prepare(*series(a.id),f)
        z=dict(id=a.id,kind=a.type,early=a.early,late=a.late,flagged=a.remark,
               prior_multiple=a.id in known,f0=f,**info)
        results.append(z)
        published=np.isfinite(a.p2)
        z["inband"]=published and .755<=a.ratio<=.785
        if d is None:
            z.update(status="coverage",passes=False)
            continue
        panel=panels(d)
        for label,band in BANDS.items():
            peaks=search(d,f,panel[0],band)
            g=peaks[0][1]
            c=test(d,f,g,panel)
            c.update(runner=peaks[1][1],runner_ratio=peaks[1][0]/peaks[0][0])
            trials.append(dict(id=a.id,band=label,kind=a.type,**c))
            if label!="target":
                continue
            z.update(c)
            alt=aliases(d,f,g,panel)
            side.extend(dict(id=a.id,**u) for u in alt)
            z["max_alias"]=max(u["relative"] for u in alt)
            z["max_daily"]=max(u["relative"] for u in alt if u["alias"]!="annual")
            z["beats_alias"]=z["max_alias"]<1
            z["status"]="screen" if c["passes"] else "weak"
            if published:
                z["expected"]=1/a.p2
                z["df"]=g-1/a.p2
                z["recovered"]=bool(abs(z["df"])<.002 and c["passes"])
                trials.append(dict(id=a.id,band="published",kind=a.type,**test(d,f,1/a.p2,panel)))
    q=pd.DataFrame(results)
    save(q,"optical")
    h=pd.DataFrame(trials)
    save(h,"trials")
    save(pd.DataFrame(side),"aliases")
    print(pd.crosstab(q.kind,q.status))
    print(pd.crosstab(h.band,h.passes))
    print(q[q.kind=="multimode"][["id","used","seasons","score","df","amplitude","max_alias","recovered"]].round(5).to_string(index=False))
    s=q[q.kind.eq("singlemode")&q.passes]
    print("Singles",len(s),"previous",s.prior_multiple.sum(),"long",sum(s.late==648))
    print(s.sort_values("score",ascending=False).head(15)[["id","late","prior_multiple","freq","ratio","amplitude","reg","jk","score","vector_score","max_alias"]].round(5).to_string(index=False))


if __name__=="__main__":
    run()
