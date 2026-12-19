"""Family comparison on real stars measured on the same exposures, with explicit finite resolution."""
from scan import population,output
from align import SERIES
from windows import *

SEED=120317


def run(wide=False):
    objects=population()
    q=objects[(objects.kind=="singlemode")&(objects.late==648)].copy()
    assert len(q)==195
    prefix="wide_" if wide else ""
    if wide:
        fits=read("stars_late")
        q=q[q.id.isin(fits.loc[fits.second_score.notna(),"id"])]
    else:
        q=q[q.passes]
        assert len(q)==15
    pools=[]
    targets=[]
    control_rows=[]
    for sca in sorted(q.late_det.unique()):
        actual=pd.read_csv(output("late",sca))
        controls=pd.read_csv(SERIES/f"late-{sca}-controls.csv")
        for a in q[q.late_det==sca].itertuples():
            target=actual[(actual.id==a.id)&(actual.role=="target")].iloc[0]
            targets.append(dict(id=a.id,sca=sca,score=target.second_score,gate=target.screen,
                                status=target.status,old=a.prior_multiple))
            field=controls[(controls.id==a.id)&(controls.status=="fit")&
                         (controls.n>=.8*a.late)&controls.second_score.notna()].copy()
            # A physical comparison star can enter the family only once.
            assert field.anchor.eq(0).all()
            field["proximity"]=abs(np.log(field.flux0/target.flux0)) if target.status=="fit" else 0.
            pools.append(field)
    pup=pd.concat(pools,ignore_index=True).sort_values(["proximity","id","row"])
    unique=pup.drop_duplicates(["sca","row"]).sort_values(["id","row"])
    rng=np.random.default_rng(SEED)
    draws=[]
    for target in targets:
        sub=unique[unique.id==target["id"]]
        n=len(sub)
        target["controls"]=n
        target["max_control"]=sub.second_score.max()
        target["above"]=int((sub.second_score>=target["score"]).sum()) if np.isfinite(target["score"]) else None
        if target["above"] is not None and n:
            rank=(1+target["above"])/(1+n)
            target["rank"]=rank
            target["bonferroni"]=min(1.,rank*len(q))
        if n:
            draws.append(rng.permutation(sub.second_score.to_numpy()))
        control_rows.extend(sub[["id","sca","row","n","second","second_err","second_score",
                                 "max_daily","screen"]].to_dict("records"))
    # Make disjoint comparison sets, one different star in each slot. Use the largest
    # raw score, including even the stars that fail their daily or coverage gate.
    full=len(draws)==len(q) and min(map(len,draws))>=20
    if full:
        n=min(map(len,draws))
        maximum=np.stack([d[:n] for d in draws]).max(axis=0)
        save(pd.DataFrame(dict(index=np.arange(n),maximum=maximum)),prefix+"family_maxima")
        for r in targets:
            r["sets"]=n
            if np.isfinite(r["score"]):
                r["sets_above"]=sum(maximum>=r["score"])
                r["rank_max"]=(r["sets_above"]+1)/(n+1)
    p=pd.DataFrame(targets).sort_values("id")
    save(p,prefix+"family")
    ref=pd.DataFrame(control_rows)
    if wide:
        counts=[]
        for key,f in ref.groupby("id"):
            payload=f.to_csv(index=False,float_format="%.12g",lineterminator="\n").encode()
            counts.append(dict(id=key,n=len(f),sha256=sha256(payload).hexdigest(),
                               max_score=f.second_score.max(),n_pass=f.screen.sum()))
        save(pd.DataFrame(counts),"wide_control_hashes")
        ref.to_csv(C/"wide_controls.csv",index=False,float_format="%.12g",lineterminator="\n")
        print(p.nlargest(8,"score").round(4).to_string(index=False))
    else:
        save(ref,"family_controls")
        print(p.round(4).to_string(index=False))
    print("unique stars",len(unique),"before",len(pup),"family complete",full)


if __name__=="__main__":
    run()
    run(True)
