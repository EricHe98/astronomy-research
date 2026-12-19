"""Offline verification of the counterexample and uncertainty in both schedules."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def audit(source=HERE):
    watches = pd.read_csv(source/"scatter_watches.csv")
    tests = pd.read_csv(source/"scatter_tests.csv")
    parent = pd.read_csv(HERE/"paired_watches.csv")
    keys = ["visit","allocation","calendar","ogle","phase"]
    assert len(watches)==1352 and not watches.duplicated(keys).any()
    assert len(tests)==48 and not tests.duplicated(["visit","allocation","test","rule"]).any()
    assert (watches.both_hit == (watches.mean_hit & watches.local_hit)).all()
    assert not (watches.local_hit & ~watches.hit).any()
    assert ((watches.median_contrast>=5*watches.successive_rms) | ~watches.local_hit).all()
    assert ((watches.pairs>=10) | ~watches.local_hit).all()
    # Recompute intervals by weighting *individual rows* with the multiplicity
    # of their detector in each draw. No production groupby or fit is used.
    draws = np.random.default_rng(1018).integers(1,19,(10000,18))
    mult = np.stack([(draws==i).sum(1) for i in range(1,19)],axis=1)
    for r in tests.itertuples():
        x = watches[(watches.visit==r.visit)&(watches.allocation==r.allocation)]
        if r.test=="quarter":
            a = x[(x.calendar=="new")&x.phase.isin(["minus","plus"])]
            b = x[(x.calendar=="new")&(x.phase=="primary")]
        else:
            systems = parent.loc[parent.visit==r.visit,"ogle"]
            phases = ["primary"] if r.test=="primary" else ["primary","half"]
            x = x[x.ogle.isin(systems)&x.phase.isin(phases)]
            a,b = (x[x.calendar==key] for key in ("old","new"))
        assert (len(a),len(b),a[r.rule].sum(),b[r.rule].sum())==(r.m,r.n,r.reference,r.updated)
        assert np.isclose(b[r.rule].mean()-a[r.rule].mean(),r.change)
        def rates(q):
            w = mult[:,q.det.to_numpy()-1]
            k = w.sum(1)
            h = w[:,q[r.rule].to_numpy(bool)].sum(1)
            return np.divide(h,k,out=np.full(len(k),np.nan),where=k>0)
        difference = rates(b)-rates(a)
        assert np.isfinite(difference).sum()==r.draws
        np.testing.assert_allclose(np.nanquantile(difference,[.025,.975]),[r.low,r.high],atol=1e-10)
    long = tests[(tests.visit=="late") & (tests.test=="primary")]
    assert np.round(100*long.change.agg(["min","max"])).tolist()==[31,46]
    print("All 48 comparisons agree, including the whole-detector intervals.")
    series = pd.read_csv(source/"quarter_series.csv")
    s = series[series.measurable & (series.band!="gap")]
    names = s[s.role=="target"].row.unique()
    assert len(names)==1 and s.row.nunique()==30
    x = watches[(watches.ogle=="OGLE-LMC-ECL-12946") & (watches.allocation=="controls")].iloc[0]
    for stat,key in [("median","median_contrast"),("mean","mean_contrast")]:
        bands = s.pivot_table(index="row",columns="band",values="relative",aggfunc=stat)
        depth = 1-bands.middle/bands[["left","right"]].min(axis=1)
        corrected = depth.loc[names[0]]-depth.drop(names).median()
        assert abs(corrected-x[key])<1e-10
    y = series.loc[series.role=="target"].sort_values("hour").relative
    assert len(y)==122 and y.notna().all()
    assert np.isclose(np.sqrt(np.mean(np.diff(y)**2)/2),x.successive_rms)
    assert x.hit and not x.mean_hit and not x.local_hit
    fits = pd.read_csv(source/"quarter_fits.csv").set_index("survey")
    assert fits.loc["III","stable"] and not fits.loc["IV","stable"]
    assert abs(fits.loc["III","sec_phase"]-.25)*24*fits.loc["III","period"]>2
    print("The quarter-phase exception remains counted and fails both stress checks.")


if __name__=="__main__":
    audit()
