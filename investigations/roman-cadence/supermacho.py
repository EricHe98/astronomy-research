"""Compare the 12 rounded SuperMACHO period ratios with OGLE and Roman measurements."""
from archive import series
from modes import prepare,panels,test,aliases
from scan import population,process
from windows import read,save,pd,np


def interval(p,r):
    # Half the final printed digit in each column. This is only rounding uncertainty.
    return 1/((p+.000005)*(r+.0005)),1/(p*r),1/((p-.000005)*(r-.0005))


def optical(key,f,lo,hi):
    t,y,e=series(key)
    summary,d=prepare(t,y,e,f)
    if d is None:
        return dict(**summary,status="coverage")
    panel=panels(d)
    direct=panel[0]
    n=int(np.ceil(8*(hi-lo)*np.ptp(d[0])))+1
    grid=np.linspace(lo,hi,n)
    gain=np.array([direct.gain(g) for g in grid])
    k=np.argmax(gain)
    best,gpower=direct.refine(grid[k],grid[1]-grid[0],(lo,hi))
    if gain[k]>gpower:
        best=grid[k]
    res=test(d,f,best,panel)
    alt=aliases(d,f,best,panel)
    return dict(**summary,**res,grid=n,status="searched",**{z["alias"]+str(z["sign"]):z["relative"] for z in alt})


def main():
    x=read("prior_matches")
    old=x[x.source.eq("SuperMACHO")&x.ratio.notna()].copy()
    assert len(old)==old.id.nunique()==12
    p=population()
    rows=[]
    tested=[]
    for a in old.itertuples():
        star=next(p[p.id.eq(a.id)].itertuples())
        lo,mid,hi=interval(a.main,a.ratio)
        delta=(1/star.f0-a.main)*86400
        inside=abs(delta)<=.000005*86400
        v=optical(a.id,star.f0,lo,hi)
        rows.append(dict(id=a.id,old=a.name,old_p=a.main,old_ratio=a.ratio,
                    low=lo,mid=mid,high=hi,f=star.f0,difference_s=delta,inside_rounding=inside,
                    I_winner=star.freq,published=star.expected,**v))
        for block in ["late","early"]:
            if not getattr(star,block):
                tested.append(dict(id=a.id,visit=block,status="no_visit"))
                continue
            # At most a small fraction of a cycle of rounding drift over either visit.
            for label,g in [("low",lo),("centre",mid),("high",hi)]:
                s=star._replace(freq=g,expected=g)
                near,ctrl=process(s,block)
                result=next(r for r in near if r["role"]=="target")
                tested.append(dict(origin=label,**result))
    z=pd.DataFrame(rows).sort_values("id")
    h=pd.DataFrame(tested).sort_values(["id","visit","g"])
    save(z,"supermacho_ground")
    save(h,"supermacho_roman")
    print(z[["id","old_ratio","mid","published","freq","amplitude","vector_score","passes"]].round(5).to_string(index=False))
    print(h[h.origin.eq("centre")][["id","visit","n","primary_score","second","second_score",
                                     "max_daily","screen"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
