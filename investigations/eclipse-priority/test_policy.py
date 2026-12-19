"""Offline tests against literal star lists and individual least-squares fits."""
import numpy as np
import pandas as pd
from scores import START,slope
from policy import ordered,keep_slots,payout,BUDGETS,METHODS
from uncertainty import Terms,refit,simulate,dry_run,deletes,summarize,decision


def fixture():
    rng=np.random.default_rng(74)
    n=36
    d=pd.DataFrame(dict(source_id=(4615884301714615808+np.arange(n)).astype(str),
                        global_ranking=np.round(rng.random(n),1),tier=rng.integers(0,3,size=n),
                        ra=2.1*(np.arange(n)//3),dec=-69.,wrong=np.arange(n)%3==1))
    inputs=[]
    for initial in (-6,0):
        frames=[]
        for i,key in enumerate(d.source_id):
            labels=np.repeat(initial+np.arange(6),3)
            x=rng.normal(size=len(labels))
            y=rng.normal(size=len(labels))+.9*x
            z=rng.normal(size=len(labels))+.6*x
            t=START+labels*180+rng.uniform(2,175,size=len(labels))
            frames.append(pd.DataFrame(dict(source_id=key,t=t,x=x,y=y,z=z)))
            d.loc[i,"later" if not initial else "instability"]=(
                slope(x,y) if not initial else abs(1-slope(x,z)/slope(x,y)))
        inputs.append(pd.concat(frames,ignore_index=True))
    return d,inputs


def test_policy():
    d,_=fixture()
    rng=np.random.default_rng(112)
    n=len(d)
    b=rng.integers(-2,3,(10,n))
    c=rng.integers(0,3,(10,n))
    w=rng.integers(0,5,(10,n))
    w[0]=0
    w[1]=0
    w[1,4]=3
    o=ordered(d,b,c)
    q=payout(o,w,d.wrong.to_numpy())
    for row,counts in enumerate(w):
        rank=d.global_ranking.to_numpy()
        tier=d.tier.to_numpy()
        keys={"later":lambda i:b[row,i],"stability":lambda i:-c[row,i],
              "rank":lambda i:rank[i],"catalogue":lambda i:(tier[i],rank[i]),
              "combined":lambda i:(int(rank[i]*50+.00001),-c[row,i])}
        for key in METHODS:
            order=sorted(range(n),key=lambda i:(keys[key](i),int(d.source_id.iloc[i])))
            np.testing.assert_array_equal(order,o[key][row if len(o[key])>1 else 0])
            ids=[j for j in order for _ in range(counts[j])]
            for cost in BUDGETS:
                assert d.wrong.to_numpy()[ids[:len(ids)*cost//100]].sum()==q[f"{key}_{cost}"][row]
    base=np.arange(6)
    measured=np.array([True,False,True,True,False,True])
    np.testing.assert_array_equal(keep_slots(base,base[::-1],measured),[5,1,3,2,4,0])


def test_fit():
    d,inputs=fixture()
    rng=np.random.default_rng(3)
    intervals=[]
    counts=[]
    for days in (45,90,180):
        old,new=[Terms(d,t,days) for t in inputs]
        point=dry_run(d,old,new)
        weights=[v.sample(rng,8) for v in (old,new)]
        b,c=refit(old,new,*weights)
        for j,row in enumerate(d.iloc[:6].itertuples()):
            for series,t,w in zip((old,new),inputs,weights):
                v=t[t.source_id==row.source_id]
                ix=np.searchsorted(series.labels,np.floor((v.t.to_numpy()-START)/days))
                for i in range(len(w)):
                    support=np.flatnonzero(w[i,ix]>0)
                    repeat=np.repeat(np.arange(len(v)),w[i,ix].astype(int))
                    x,y,z=[v[k].to_numpy()[repeat] for k in ["x","y","z"]]
                    expected=np.nan
                    if np.unique(ix[support]).size>=2:
                        expected=slope(x,y) if series is new else abs(1-slope(x,z)/slope(x,y))
                    np.testing.assert_allclose((b if series is new else c)[i,j],expected,atol=1.e-9)
        bad=np.zeros((1,old.k))
        bad[0,0]=5
        assert np.isnan(old.fit(bad)[0]).all()
        samples,fail=simulate(d,old,new,days,"lmc",80)
        assert fail.no_later.sum()==samples["time"].later_missing.sum()
        for name,f in samples.items():
            stats,audit=summarize(f,point,"lmc",days,name,len(d))
            intervals.extend(stats)
            counts.append(audit)
    omitted=deletes(d,old,new)
    assert len(omitted)==12 and omitted.complete.all()
    result=decision(d,"lmc",pd.DataFrame(intervals),pd.DataFrame(counts),omitted)
    assert not result["region_pass"] and not result["enough_cases"]


if __name__=="__main__":
    test_policy()
    test_fit()
    print("PASS cost, ordering, ties, multiplicities, block fits, attrition, omissions and gate")
