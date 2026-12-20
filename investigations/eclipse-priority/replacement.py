"""Post-outcome check of DR4 versus OGLE on the pre-Gaia I series, including failures."""
import numpy as np
import pandas as pd
from epochs import read
from census import save
from optical_scores import series,score_series
from clock_audit import bounds


def main():
    a=read("verdicts")
    d=read("optical_scores")
    z=d[(d.release=="iii")&(d.band=="I")].merge(
        a[["source_id","ra","dec","current","period4","new_vs_current","p3","ogle"]],
        on="source_id",validate="one_to_one")
    z=z.merge(read("optical_files")[["source_id","release","band","sha256"]],on=[
        "source_id","release","band"],validate="one_to_one")
    assert len(z)==1482
    rows=[]
    older=[]
    for r in z.itertuples():
        t,y,e=series("iii","I",r.star,r.sha256)
        result,_=score_series(t,y,e,r.period4,r.current)
        rows.append(dict(source_id=r.source_id,ogle=r.ogle,distinct=r.distinct,
                         tier=r.tier,period4=r.period4,current=r.current,**result))
        # The public III files also contain a small number of earlier observations.
        if min(t)<2452000:
            use=t>=2452000
            b,_=score_series(t[use],y[use],e[use],r.p3,r.current)
            older.append(dict(source_id=r.source_id,ogle=r.ogle,distinct=r.distinct,
                              prior=r.winner,early=(~use).sum(),**b))
    save(pd.DataFrame(rows),"replacement_tests")
    save(pd.DataFrame(older),"early_dates")
    keys=["source_id","winner","gain","winner_always","direct_gain","gaia_min","flat","gaia_one"]
    v=z.merge(pd.DataFrame(rows)[keys],on="source_id",suffixes=("","4"),validate="one_to_one")
    y=v[v.distinct&v.period4.gt(0)]
    np.testing.assert_allclose(y.flat,y.flat4)
    v=v[v.distinct&v.stable_ref&v.tier.eq(0)]
    summary=[]
    ci=[]
    for area,part in [("both",v),("lmc",v[v.area.eq("lmc")]),("smc",v[v.area.eq("smc")])]:
        for label,group in [("all",part),("disputed",part[part.new_vs_current.eq(0)]),
                            ("compatible",part[part.new_vs_current.gt(0)])]:
            key=dict(area=area,group=label)
            improvements=(group.gaia_min4<np.minimum(group.gaia_min,group.flat)-1.e-12)
            regressions=(group.gaia_min<np.minimum(group.gaia_min4,group.flat)-1.e-12)
            summary.append(dict(**key,n=len(group),old_better=regressions.sum(),new_better=improvements.sum(),
                unresolved=len(group)-improvements.sum()-regressions.sum(),
                wins_ogle=group.winner4.eq("ogle").sum(),wins_gaia=group.winner4.eq("gaia").sum(),
                no_winner=group.winner4.eq("unresolved").sum(),
                wins_ogle_every_drop=(group.winner4.eq("ogle")&group.winner_always4.eq(True)).sum(),
                median_gain=group.gain4.median(),direct_better=group.direct_gain4.gt(1.e-12).sum()))
            for r in bounds(group,np.column_stack([improvements,group.winner4.eq("ogle")])):
                ci.append(dict(**key,metric=["new_beats_old_and_flat","ogle_beats_new_and_flat"][r.pop("index")],**r))
    save(pd.DataFrame(summary),"replacement_summary")
    save(pd.DataFrame(ci),"replacement_limits")
    print(pd.DataFrame(summary).round(4).to_string(index=False))
    b=pd.DataFrame(older)
    print("Earlier data",len(b),b.early.sum(),"changes",b.prior.ne(b.winner).sum())


if __name__=="__main__":
    main()
