"""Count ground prediction outcomes including constant-star and sparse controls."""
import numpy as np
import pandas as pd
from census import CACHE,save
from epochs import read
from clock_audit import bounds


def samples(x):
    masks={
        "changed":x.tier.eq(0)&x.stable_ref,
        "changed_legacy":x.tier.eq(0)&x.legacy,
        "retained":x.tier.eq(2)&x.stable_ref,
        "missing":x.tier.eq(1)&x.stable_ref,
        "current_agrees":x.factor_current.gt(0)&x.stable_ref,
        "current_disputes":x.factor_current.eq(0)&x.stable_ref,
        "catalogue_unresolved":x.stable_ref&x.tier.eq(0)&x.new_vs_current.eq(0),
        "changed_new":x.tier.eq(0)&~x.legacy,
        "added_outside":x.tier.eq(0)&~x.legacy&~x.in_literature,
        "all_changed":x.tier.eq(0),
        "all":x.eclipse
    }
    return masks


def main():
    d=read("optical_scores")
    a=read("verdicts")
    z=d.merge(a[["source_id","eclipse","ra","dec","new_vs_current","in_literature"]],
              on="source_id",validate="many_to_one")
    h=pd.read_parquet(CACHE/"prediction_years.parquet")
    rowsets=[]
    confidence=[]
    year_tests=[]
    for (release,band),x in z.groupby(["release","band"]):
        q=h[(h.release==release)&(h.band==band)]
        for sample,mask in samples(x).items():
            b=x[mask]
            for area,u in [("lmc",b[b.area.eq("lmc")]),("smc",b[b.area.eq("smc")]),("both",b)]:
                if u.empty:
                    continue
                key=dict(release=release,band=band,sample=sample,area=area)
                use=u.reason.eq("measured")
                if release=="iii":
                    use&=u.distinct
                v=u[use]
                verdict=v.winner.value_counts()
                assert verdict.sum()==len(v)
                rowsets.append(dict(**key,n=len(u),unavailable=u.reason.eq("unavailable").sum(),
                        too_sparse=u.reason.isin(["sparse years","small training sample"]).sum(),
                        no_distinct_IV=(~u.distinct&u.reason.eq("measured")).sum() if release=="iii" else 0,
                        measured=len(v),ogle=verdict.get("ogle",0),gaia=verdict.get("gaia",0),
                        unresolved=verdict.get("unresolved",0),all_year_drops=(v.winner.eq("ogle")&v.winner_always.eq(True)).sum(),
                        ogle_family_beats_gaia=v.gain.gt(1.e-12).sum(),
                        direct_better=v.direct_gain.gt(1.e-12).sum(),
                        direct_beats_both=(v.direct_gain.gt(1.e-12)&v.ogle_one.lt(v.flat-1.e-12)).sum(),
                        median_gain=v.gain.median(),n_obs=v.valid.sum(),median_obs=v.valid.median(),
                        median_years=v.years.median(),median_error=v.median_error.median()))
                if sample in ["changed","changed_legacy","current_agrees","all_changed","added_outside"] and len(v)>=10:
                    flags=np.column_stack([v.winner.eq(k) for k in ("ogle","gaia","unresolved")])
                    for rec in bounds(v,flags,seed=24077):
                        confidence.append(dict(**key,winner=["ogle","gaia","unresolved"][rec.pop("index")],**rec))
                if sample not in ["changed","changed_legacy","current_agrees","all_changed"] or v.empty:
                    continue
                # Withhold the error contribution from the same calendar year across the field.
                active=q[q.source_id.isin(v.source_id)]
                base=v.set_index("source_id").winner
                for year,w in active.groupby("year"):
                    assert w.source_id.is_unique
                    votes=base.copy()
                    votes.loc[w.source_id]=w.drop_winner.to_numpy()
                    counts=votes.value_counts()
                    year_tests.append(dict(**key,year=year,affected=len(w),n=len(v),
                        **{k:counts.get(k,0) for k in ["ogle","gaia","unresolved"]}))
    summary=pd.DataFrame(rowsets)
    assert (summary.measured+summary.no_distinct_IV+summary.unavailable+summary.too_sparse==summary.n).all()
    assert (summary.ogle+summary.gaia+summary.unresolved==summary.measured).all()
    save(summary,"ground_counts")
    save(pd.DataFrame(confidence),"ground_limits")
    save(pd.DataFrame(year_tests),"ground_years")
    print(summary[(summary.area=="both")&summary["sample"].isin(
          ["changed","changed_legacy","current_agrees","added_outside"])].round(4).to_string(index=False))


if __name__=="__main__":
    main()
