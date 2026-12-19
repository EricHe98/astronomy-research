"""Diagnostics for aliases, name changes and the arbitrary designation of primary."""
from inputs import np, pd, read, save
from forecast import unit, ARC
from legacy import legacy, predictions, stats
from timing import events, link


def both(v):
    # Every centre, including stars with no associated event. P>=2 d throughout.
    a = v.copy()
    for kind in ["old","new"]:
        p = a.old_P if kind=="old" else a.P
        t = a[kind+"_centre"]
        middle = (a.start+a.end)/2
        alt = np.where(t>middle,t-p/2,t+p/2)
        b = pd.Series(alt,index=a.index).between(a.start+2/24,a.end-2/24)
        assert not (b & a[kind+"_watch"]).any()
        a[kind+"_centre"] = np.where(b,alt,t)
        a[kind+"_watch"] |= b
        a[kind+"_hit"] = a[kind+"_watch"] & ((a.hjd-a[kind+"_centre"]).abs()*24<=2)
    return a


def main():
    base = read("clock_pairs")
    base["hjd"] = pd.to_numeric(base.hjd,errors="coerce")
    new = read("forecasts")
    old = legacy().drop(columns=["field","matches"])
    old["ogle"] = old.legacy
    extra = new[(new.status=="eligible") & (new.visit=="late")].merge(old,on="ogle",validate="one_to_one")
    extra = extra[~extra.ogle.isin(base.ogle)].copy()
    extra["shift_arcsec"] = np.linalg.norm(unit(extra.ra,extra.dec)-unit(extra.old_ra,extra.old_dec),axis=1)*ARC
    extra = predictions(link(extra,events(),read("event_neighbours")))
    extra["passes_period"] = extra.old_P.ge(2)
    save(extra[["ogle","P","old_P","shift_arcsec","passes_period","old_watch","old_hit","new_watch","new_hit"]],
         "additional_names")
    extra = extra[extra.passes_period]
    results = []
    like = base[abs(base.P/base.old_P-1)<=.01]
    for k,x in [("main",base),("like_periods",like),
                ("names_05",pd.concat([base,extra[extra.shift_arcsec<=.5]],ignore_index=True)),
                ("names_all",pd.concat([base,extra],ignore_index=True))]:
        for mode,q in [("primary",x),("either",both(x))]:
            results.append(dict(cohort=k,clock=mode,**stats(q,2)))
            if mode=="either" and k=="main":
                save(q[["ogle","det","old_centre","new_centre","old_watch","new_watch","old_hit","new_hit"]],
                     "alternating_watches")
    r = pd.DataFrame(results)
    save(r,"alternating_scores")
    print(r[["cohort","clock","systems","old_watches","old_hits","new_watches","new_hits",
             "gain_per_watch","watch_low","watch_high"]].round(3).to_string(index=False))
    m = base[base.id.ne("")].copy()
    for k in ["old","new"]:
        m[k+"_abs"] = m[k+"_either_h"].astype(float).abs()
    rng = np.random.default_rng(1018)
    idx = rng.integers(0,18,(10000,18))
    parts = [m[m.det.eq(d)][["old_abs","new_abs"]].to_numpy() for d in range(1,19)]
    def measure(a):
        hit = (a<=2).mean(axis=0)
        med = np.median(a,axis=0)*60
        return [*hit,hit[1]-hit[0],*med,med[0]-med[1]]
    estimates = np.array([measure(np.vstack([parts[i] for i in draw])) for draw in idx])
    z = pd.DataFrame([measure(np.vstack(parts)),*np.quantile(estimates,[.025,.975],axis=0)],
                     columns="old_fraction new_fraction gain old_median_min new_median_min improvement_min".split())
    z["estimate"] = ["sample","p025","p975"]
    print(z.round(3).to_string(index=False))
    save(z,"conditional_clock")


if __name__=="__main__":
    main()
