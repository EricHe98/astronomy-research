"""Diagnose the extra zero-list veto without replacing the stored primary decision."""
import numpy as np
import pandas as pd
from epochs import read
from scores import START
from census import CACHE,save
from uncertainty import SEED,DRAWS,Terms,refit,groups,measures


def main():
    v=read("verdicts")
    terms=[pd.read_parquet(CACHE/(k+"_terms.parquet")) for k in ("old","new")]
    empty=[]
    worst=[]
    lost=[]
    for area in ["lmc","smc"]:
        df=v[v.core&v.area.eq(area)].sort_values("source_id").reset_index(drop=True)
        rng=np.random.default_rng(np.random.SeedSequence([SEED,int(area=="smc"),180]))
        old,new=[Terms(df,t,180) for t in terms]
        # Replay the seeded draws to identify which calendar groups disappeared.
        ng=len(np.unique(groups(df)))
        counts=pd.read_parquet(CACHE/f"draws_{area}_180_crossed.parquet")
        for i in range(0,DRAWS,64):
            n=min(DRAWS-i,64)
            rng.multinomial(ng,np.full(ng,1/ng),size=n)
            wo,wn=old.sample(rng,n),new.sample(rng,n)
            for j in range(n):
                if counts.slots_25.iloc[i+j]:
                    continue
                assert (np.count_nonzero(wo[j])<2 or np.count_nonzero(wn[j])<2)
                empty.append(dict(area=area,draw_index=i+j,old_weights=" ".join(map(str,wo[j].astype(int))),
                                  later_weights=" ".join(map(str,wn[j].astype(int))),
                                  old_first=int(old.labels[0]),new_first=int(new.labels[0])))
        for days in [45,90,180]:
            t=pd.read_parquet(CACHE/f"draws_{area}_{days}_crossed.parquet")
            p=measures({k:x.to_numpy() for k,x in t.items()},25)
            for k in ["later_vs_rank","later_vs_stability","later_vs_catalogue"]:
                diff=p[k]
                low=np.where(np.isfinite(diff),diff,-1.)
                high=np.where(np.isfinite(diff),diff,1.)
                worst.append(dict(area=area,days=days,metric=k,draws=len(t),undefined=np.isnan(diff).sum(),
                                  low_one=np.quantile(low,.0125),low=np.quantile(low,.025),
                                  high=np.quantile(high,.975)))
        for terms_name,g in [("shared",old),("later",new)]:
            for j,label in enumerate(g.labels):
                x,y=old.full(),new.full()
                (x if terms_name=="shared" else y)[0,j]=0
                slope,ratio=refit(old,new,x,y,minimum=1)
                ok=np.isfinite(slope[0])&np.isfinite(ratio[0])
                for row in df[~ok].itertuples():
                    lost.append(dict(area=area,epoch=terms_name,block=label,source_id=row.source_id,
                                     ogle=row.ogle,start_bjd_tcb=START+2455197.5+180*label,
                                     later=row.later,ratio=row.ratio,wrong=row.wrong))
    save(pd.DataFrame(empty),"empty_draws")
    save(pd.DataFrame(lost),"omission_losses")
    save(pd.DataFrame(worst),"adverse_limits")
    print(pd.DataFrame(empty).to_string(index=False))
    print(pd.DataFrame(lost).to_string(index=False))
    print(pd.DataFrame(worst).groupby(["area","metric"]).low_one.min())


if __name__=="__main__":
    main()
