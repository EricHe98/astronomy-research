"""Summarize the frozen tests. Intermediate fits stay in the untracked cache."""
import argparse
from itertools import combinations
import json
import numpy as np
from inventory import CACHE,HERE,save


def get(g):
    return json.loads((CACHE/(g+"_measure.json")).read_text())


def webb_pair(a,b):
    u,v = [k["variants"] for k in (a,b)]
    diffs = {name:np.log(v[name]["ratio"]/t["ratio"]) for name,t in u.items()}
    ln = diffs["nominal"]
    delta = max(abs(t-ln) for t in diffs.values())
    aa,bb = [np.array(k["control"]) for k in (a,b)]
    assert np.array_equal(aa[:,0],bb[:,0])
    z = (bb[:,1]-aa[:,1])/np.hypot(aa[:,2],bb[:,2])
    rms = np.mean(z*z)**.5
    stat = np.hypot(u["nominal"]["log_err"],v["nominal"]["log_err"])*max(1,rms)
    # Give the whole method spread to the side less favorable to equivalence.
    bound = np.exp(abs(ln)+2.40*stat+delta)
    return dict(start=a["start"][:10],end=b["start"][:10],ln_change=ln,sigma=stat,
                method_span=delta,control_rms=rms,max_control=np.max(abs(z)),
                min_change=min(diffs.values()),max_change=max(diffs.values()),
                worst_factor=bound,score=ln/stat)


def webb_summary(rows):
    result = []
    for r in rows:
        nom = r["variants"]["nominal"]
        ratios = [i["ratio"] for i in r["variants"].values()]
        result.append(dict(date=r["start"][:10],band=r["band"],excess_nJy=nom["excess"],
                           error_nJy=nom["err"],ratio=nom["ratio"],log_sigma=nom["log_err"],
                           span=[min(ratios),max(ratios)],sky_factor=r["sky_factor"],n_sky=r["sky_n"],
                           n_control=len(r["control"]),response_min=min(r["responses"]),
                           response_max=max(r["responses"])))
    pairs = [webb_pair(a,b) for a,b in combinations(rows,2) if a["band"]==b["band"]=="F115W"]
    other = [webb_pair(a,b) for a,b in combinations(rows,2) if a["band"]==b["band"]=="F200W"]
    return dict(epochs=result,F115W=pairs,F200W=other)


def fit_group(rows,variant):
    raw = [r["variants"][variant] for r in rows]
    f = np.array([v["flux"] for v in raw])
    cov = np.array([v["cov"] for v in raw])
    n = len(rows)
    # Equal exposures in native count-rate units. A ratio of sums avoids a noisy
    # denominator per frame. Each vector projects [A,B,C,D] into a contrast.
    b,c = f.mean(axis=0)[1:3]
    def error(vec):
        formal = np.sqrt(np.mean(vec@cov@vec))
        scale = np.std(f@vec,ddof=1) if n>1 else 0
        return max(scale,formal)/np.sqrt(n)
    w = np.array([0.,-.46,1.,0.])
    ratio = c/b
    ratio_err = error(np.array([0.,-ratio,1.,0.]))/abs(b)
    contrast = (c-b)/(c+b)
    contrast_err = error(np.array([0.,-2*c,2*b,0.]))/(c+b)**2
    return dict(n=n,B=b,C=c,ratio=ratio,ratio_sigma=ratio_err,contrast=contrast,
                contrast_sigma=contrast_err,excess=c-.46*b,excess_sigma=error(w),
                score=(c-.46*b)/error(w))


def roman_group(rows):
    fits = {v:fit_group(rows,v) for v in rows[0]["variants"]}
    injection = np.array([r["variants"]["nominal"]["response"] for r in rows])
    pred = injection@np.array([.70,1.,.46,.21])
    recovered = pred[:,:,2]/pred[:,:,1]
    # An increment of 0.5 B at C. Quote the response relative to recovered B.
    drift = .5*injection[:,:,2,2]/pred[:,:,1]
    return dict(**fits["nominal"],ratio_span=[min(f["ratio"] for f in fits.values()),
                                             max(f["ratio"] for f in fits.values())],
                worst_score=min(f["score"] for f in fits.values()),
                null_recovery=[recovered.min(),recovered.max()],
                injection_response=[drift.min(),drift.max()])


def roman_summary(rows):
    summary = {}
    visits = sorted(set(r["start"][:10] for r in rows))
    for band in ("F062","F158"):
        selected = [r for r in rows if r["band"]==band]
        sets = {"early":[r for r in selected if r["start"]<"2026-12"],
                "late":[r for r in selected if r["start"]>="2026-12"]}
        for t in visits:
            sets[t] = [r for r in selected if r["start"].startswith(t)]
        groups = {k:roman_group(g) for k,g in sets.items() if g}
        if sets["late"]:
            changes = {}
            for v in selected[0]["variants"]:
                a,b = [fit_group(sets[k],v) for k in ("early","late")]
                diff = b["contrast"]-a["contrast"]
                err = np.hypot(a["contrast_sigma"],b["contrast_sigma"])
                changes[v] = dict(delta=diff,sigma=err,score=diff/err)
            groups["comparison"] = dict(**changes["nominal"],
                                        span=[min(w["score"] for w in changes.values()),
                                              max(w["score"] for w in changes.values())])
        summary[band] = groups
    return summary


def rounded(obj):
    if isinstance(obj,dict):
        return {k:rounded(v) for k,v in obj.items()}
    if isinstance(obj,list):
        return [rounded(v) for v in obj]
    if isinstance(obj,(float,np.floating)):
        return round(float(obj),6)
    return obj


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage",choices=["early","all"])
    stage = p.parse_args().stage
    def records(label):
        return get(label+"1")+(get(label+"2") if stage=="all" else [])
    webb = webb_summary(records("webb"))
    roman = roman_summary(records("roman"))
    results = rounded(dict(webb=webb,roman=roman))
    save(HERE/(stage+".json"),results)
    print(results["webb"]["F115W"])
    for band,items in results["roman"].items():
        for k in ("early","late","comparison"):
            if k in items:
                print(band,k,items[k])
