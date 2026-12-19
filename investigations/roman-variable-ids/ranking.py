"""Retrospective equal-budget test. Compare two orderings of exactly the same stars."""
import numpy as np
import pandas as pd
from inputs import HERE, save


def score(x, weights, feature, k):
    # Stable secondary key for rare exact ties at the observing boundary.
    order = x.sort_values([feature, "ogle"], ascending=[False, True]).index.to_numpy()
    z = x.loc[order, feature].to_numpy()
    y = x.loc[order, "detected"].to_numpy(int)
    counts = weights[:, order]
    pos, neg = counts * y, counts * (1-y)
    # Midranks for the area. Work by tied score, not by within-tie ID.
    starts = np.r_[0, np.flatnonzero(z[:-1] != z[1:])+1]
    p = np.add.reduceat(pos, starts, axis=1)
    n = np.add.reduceat(neg, starts, axis=1)
    pairs = p.sum(1)*n.sum(1)
    wins = (n*(p.cumsum(1)-p/2)).sum(1)
    auc = np.divide(wins, pairs, out=np.full(len(pairs), np.nan), where=pairs>0)
    # In each detector draw the two methods have the same budget, set by
    # the number of selected optical shapes in that draw.
    take = np.minimum(counts, np.maximum(0, k[:,None]-counts.cumsum(1)+counts))
    assert np.array_equal(take.sum(1), k)
    hits = (take*y).sum(1)
    rate = np.divide(hits, k, out=np.full(len(k), np.nan), where=k>0)
    return auc, rate, hits[0], order, np.cumsum(y)


def study(x, visit, method, cohort):
    x = x.reset_index(drop=True)
    assert x.ogle.is_unique and x[["optical_depth", "optical_contrast"]].notna().all().all()
    draws = np.random.default_rng(1018).integers(0,18,(10000,18))
    block = np.array([(draws==i).sum(1) for i in range(18)]).T
    weights = np.vstack([np.ones(len(x), dtype=int), block[:, x.det.to_numpy()-1]])
    k = weights @ x.optical_contrast.ge(.05).to_numpy(int)
    summary = dict(visit=visit, method=method, cohort=cohort, n=len(x), hits=x.detected.sum(),
                   budget=k[0], detectors=x.det.nunique(), repeated=x.repeated.sum())
    trace = pd.DataFrame(dict(visit=visit, method=method, cohort=cohort, rank=np.arange(1, len(x)+1)))
    values = {}
    for name, feature in [("shape","optical_contrast"), ("depth","optical_depth")]:
        area, rate, hits, order, cumulative = score(x, weights, feature, k)
        summary[name+"_hits"] = hits
        values[name] = (area, rate)
        trace[name+"_id"] = x.ogle.to_numpy()[order]
        trace[name+"_score"] = x[feature].to_numpy()[order]
        trace[name+"_total"] = cumulative
    for i, metric in enumerate(["area", "yield"]):
        a, b = values["shape"][i], values["depth"][i]
        good = np.isfinite(a[1:]-b[1:])
        summary[metric+"_draws"] = good.sum()
        for label, v in [("shape",a), ("depth",b), ("gain",a-b)]:
            key = metric+"_"+label
            summary[key] = v[0]
            lo, hi = np.quantile(v[1:][good], [.025,.975]) if good.sum()>=9000 else (np.nan,np.nan)
            summary[key+"_low"], summary[key+"_high"] = lo, hi
    return summary, trace


def main():
    p = pd.read_csv(HERE/"direct_primaries.csv")
    p = p[p.classification.isin(["strong","weak"])].copy()
    p["repeated"] = p.ogle.duplicated(False)
    rows, tracks = [], []
    for visit, g in p.groupby("visit"):
        s = pd.read_csv(HERE/f"swap_direct_{visit}.csv")
        swap = s.loc[s.phase.eq("primary"), ["ogle","hit","sd_hit","status"]]
        x = g.merge(swap, on="ogle", suffixes=("","_swap"), validate="one_to_one")
        assert len(x)==len(g)==dict(late=94, early=16)[visit]
        for suffix in ["","_swap"]:
            measurable = x["status"+suffix].isin(["pass","below cut"])
            for rule in ["hit","sd_hit"]:
                x["detected"] = x[rule+suffix]
                for cohort, sample in [("all",x),("measurable",x[measurable])]:
                    r,t = study(sample,visit,rule+suffix,cohort)
                    rows.append(r)
                    tracks.append(t)
    out = pd.DataFrame(rows)
    save(out,"ranking")
    save(pd.concat(tracks,ignore_index=True),"rank_trace")
    print(out[["visit","method","cohort","n","repeated","budget","shape_hits","depth_hits",
               "area_gain","area_gain_low","area_gain_high","yield_gain_low","yield_gain_high"]].round(3).to_string(index=False))


if __name__=="__main__":
    main()
