"""In the unseen group compare the sidereal window with its 200 neighbours."""
import numpy as np
from periods import SID, SHIFTS, select
from census import HERE,pd,save
SEED=704133
N=5000
GRIDS=[(2,0),(2,1),(4,0)]
SCALES=["flag","solar","half_width","twice_width","broad_flag","flag_12","flag_21","flag_11"]


def load():
    d=pd.read_csv(HERE/"positions4.csv",dtype={"source_id":str})
    x=pd.read_csv(HERE/"clocks.csv",dtype={"source_id":str})
    v=d.merge(x,on=["source_id","ogle"],validate="one_to_one")
    assert len(v)==26837
    return v


def cells(v,width,offset):
    i=np.floor(((v.ra.to_numpy()-offset)%360)/width).astype(int)
    j=np.floor((v.dec.to_numpy()-offset)/width).astype(int)
    return v.area+"_"+pd.Series(i,index=v.index).astype(str)+"_"+pd.Series(j,index=v.index).astype(str)


def tally(x,group,area):
    hits=int(x.flag.sum())
    sides=np.array([select(x,center=SID+s).sum() for s in SHIFTS],dtype=int)
    assert x.side_counts.sum()==sides.sum()
    r=dict(group=group,area=area,stars=len(x),missing=x.factor.isna().sum(),
           incompatible=x.factor.eq(0).sum(),near=x.near.sum(),**{k:x[k].sum() for k in SCALES},
           side_mean=sides.mean(),side_max=sides.max(),contrast=hits-sides.mean(),
           rank=(1+(sides>=hits).sum())/(1+len(sides)))
    rows=[dict(group=group,area=area,offset=a,freq=SID+a,hits=b) for a,b in zip(SHIFTS,sides)]
    rows.append(dict(group=group,area=area,offset=0,freq=SID,hits=hits))
    return r,rows


def uncertainty(v):
    records=[]
    ledger=[]
    limits=[]
    total=v.flag.sum()-v.side_counts.sum()/len(SHIFTS)
    rng=np.random.default_rng(SEED)
    for scale,offset in GRIDS:
        totals=np.zeros((N,3))
        count=0
        for area,x in v.groupby("area",sort=True):
            c=x.groupby(cells(x,scale,offset),sort=True).agg(
                n=("ogle","size"),hits=("flag","sum"),sides=("side_counts","sum"))
            w=rng.multinomial(len(c),np.full(len(c),1./len(c)),size=N)
            draws=w @ c[["n","hits","sides"]].to_numpy()
            totals+=draws
            count+=len(c)
            for cell,b in c.iterrows():
                d=b.hits-b.sides/len(SHIFTS)
                ledger.append(dict(width=scale,offset=offset,area=area,cell=cell,n=b.n,hits=b.hits,
                                   neighbours=b.sides,contrast=d,without=total-d))
        for what,values in [("count",totals[:,1]),("contrast",totals[:,1]-totals[:,2]/len(SHIFTS)),
                            ("fraction",totals[:,1]/totals[:,0]),
                            ("excess_fraction",(totals[:,1]-totals[:,2]/len(SHIFTS))/totals[:,0])]:
            lo,mid,hi=np.percentile(values,[2.5,50,97.5])
            if what=="contrast":
                limits.append(lo)
            records.append(dict(width=scale,offset=offset,cells=count,quantity=what,draws=N,seed=SEED,
                                lower=lo,median=mid,upper=hi))
    cells_table=pd.DataFrame(ledger)
    nominal=cells_table[cells_table.width.eq(2)&cells_table.offset.eq(0)]
    return pd.DataFrame(records),cells_table,min(limits),nominal.without.min()


def main():
    v=load()
    counts=[]
    all_shifts=[]
    for name,subset in [("all",v),*list(v.groupby("group",sort=True))]:
        for area,x in [("both",subset),*list(subset.groupby("area",sort=True))]:
            r,s=tally(x,name,area)
            counts.append(r)
            all_shifts.extend(s)
    c=pd.DataFrame(counts)
    save(c,"frequency_counts")
    save(pd.DataFrame(all_shifts),"windows")
    new=v[v.group.eq("new")]
    limits,details,low,drop=uncertainty(new)
    save(limits,"frequency_limits")
    save(details,"sky_cells")
    r=c.query("group=='new' and area=='both'").iloc[0]
    gates=dict(minimum=r.flag>=5,both=new.groupby("area").flag.sum().gt(0).all(),
               most=r.flag>r.side_max,twice=r.flag>2*r.side_mean,deletions=drop>0,lower=low>0)
    decision=dict(hits=r.flag,expected=r.side_mean,largest=r.side_max,rank=r["rank"],
                  lowest_deletion=drop,lowest_limit=low,**gates,passed=all(gates.values()),
                  failures=" ".join(k for k,v in gates.items() if not v) or "none")
    save(pd.DataFrame([decision]),"frequency_decision")
    print(c[["group","area","stars","flag","side_mean","side_max","contrast","rank"]].to_string(index=False))
    print(limits.query("quantity=='contrast'").to_string(index=False))
    print(decision)


if __name__=="__main__":
    main()
