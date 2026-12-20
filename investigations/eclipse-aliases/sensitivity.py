"""Post-selection sensitivity to harmonic exclusions, matching and window size."""
from excess import load,uncertainty
from periods import SHIFTS,SID,WIDTH,select
from census import np,pd,save


def main():
    d=load().query("group=='new'").copy()
    tests=[("nominal",.4,False,1.),("tight_radius",.2,False,1.),
           ("broad_harmonics",.4,True,1.),("narrow",.4,False,.5),("wide",.4,False,2.),
           ("combined",.2,True,.5)]
    summary=[]
    for name,radius,broad,m in tests:
        q=d[d.sep.le(radius)].copy()
        q["flag"]=select(q,broad=broad,width=WIDTH*m)
        windows=np.stack([select(q,center=SID+s,broad=broad,width=WIDTH*m) for s in SHIFTS])
        q["side_counts"]=windows.sum(axis=0)
        c=windows.sum(axis=1)
        ranges,_,low,drop=uncertainty(q)
        spread=ranges[ranges.quantity.eq("contrast")]
        counts=q.groupby("area").flag.sum()
        summary.append(dict(test=name,n=len(q),width=WIDTH*m,radius=radius,broad=broad,
                            hits=q.flag.sum(),lmc=counts.lmc,smc=counts.smc,average=c.mean(),largest=c.max(),
                            excess=q.flag.sum()-c.mean(),low=low,high=spread.upper.max(),min_drop=drop,
                            rank=(1+(c>=q.flag.sum()).sum())/201,overlap=m>1))
    v=pd.DataFrame(summary)
    save(v,"sensitivity")
    print(v.round(4).to_string(index=False))


if __name__=="__main__":
    main()
