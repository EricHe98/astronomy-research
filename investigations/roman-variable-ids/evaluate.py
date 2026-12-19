"""Detector-level uncertainty and predefined comparisons for the direct watches."""
from inputs import pd,np,read,save,HERE,json
from score import programme

METHODS = ["hit","bright_hit","near_03","any_hit","reverse_hit","cut2","cut5","sd_hit","listed_hit"]
CI = [.025,.975]


def compare(q,case,reference,method="hit"):
    det = q.det.to_numpy()-1
    a,b = np.asarray(case,bool),np.asarray(reference,bool)
    assert not (a&b).any()
    h = q[method].to_numpy(bool)
    table = np.stack([np.bincount(det[m],minlength=18) for m in (a,b,a&h,b&h)],axis=1)
    rng = np.random.default_rng(1018)
    n,m,c,d = table.sum(axis=0)
    samples = table[rng.integers(0,18,(10000,18))].sum(axis=1)
    ok = (samples[:,:2]>0).all(axis=1)
    u,v,y,z = samples[ok].T
    change = np.array([c/n if n else np.nan,d/m if m else np.nan])
    bands = np.full((2,3),np.nan)
    if ok.sum()>=9000:
        bands = np.quantile(np.column_stack([y/u,z/v,y/u-z/v]),CI,axis=0)
    return dict(rule=method,n=n,hits=c,m=m,other_hits=d,rate=change[0],other=change[1],gain=change[0]-change[1],
                low=bands[0,0],high=bands[1,0],other_low=bands[0,1],other_high=bands[1,1],
                gain_low=bands[0,2],gain_high=bands[1,2],draws=ok.sum(),
                detectors=int((table[:,0]>0).sum()),comparison_detectors=int((table[:,1]>0).sum()))


def controls(q):
    use = q[q.n_controls.ge(20)]
    n = use.n_controls.sum()
    h = use.control_hits.sum()
    t = use.groupby("det")[["n_controls","control_hits"]].sum().reindex(range(1,19),fill_value=0).to_numpy()
    rng = np.random.default_rng(1018)
    a,b = t[rng.integers(0,18,(10000,18))].sum(axis=1).T
    good = a>0
    return dict(watches=len(q),available=q.n_controls.ge(20).sum(),unsupported=int(q.n_controls[q.n_controls.lt(20)].sum()),total=n,flags=h,
                rate=h/n if n else np.nan,lower=np.quantile(b[good]/a[good],.025),
                upper=np.quantile(b[good]/a[good],.975),reverse=q.reverse_hit.sum(),
                hits=q.hit.sum(),measured=q.status.isin(["pass","below cut"]).sum())


def one(visit):
    x = pd.read_csv(HERE/("direct_"+visit+".csv"))
    other = "late" if visit=="early" else "early"
    repeats = set(programme(other).ogle)
    primary,quarter = x.phase.eq("primary"),x.phase.isin(["minus","plus"])
    rows = []
    for method in METHODS:
        rows.append(dict(visit=visit,test="all",**compare(x,primary,quarter,method)))
    for name,g in [("no_shared_stars",~x.ogle.isin(repeats)),
                   ("no_flagged_dpv",~x.ogle.isin(read("seasons").query("remark").ogle)),
                   ("measurable_only",x.status.isin(["pass","below cut"])),
                   ("multiple_rows",x.candidates.gt(1)),("one_row",x.candidates.eq(1))]:
        rows.append(dict(visit=visit,test=name,**compare(x,primary&g,quarter&g)))
    rows.append(dict(visit=visit,test="half_phase",**compare(x,x.phase.eq("half"),quarter)))
    for d in range(1,19):
        rows.append(dict(visit=visit,test="omit_"+str(d),**compare(x,primary&x.det.ne(d),quarter&x.det.ne(d))))
    rates = [dict(visit=visit,group=label,**controls(x[g])) for label,g in [("primary",primary),("quarter",quarter),
              ("half",x.phase.eq("half"))]]
    res = rows[0]
    passed = (res["gain"]>=.15 and res["gain_low"]>0 and res["rate"]-rates[0]["rate"]>=.10
              and res["rate"]-x[primary].reverse_hit.mean()>=.10)
    hist = pd.read_csv(HERE/"historical.csv")
    v = x[primary].merge(hist[hist.phase.eq("primary")][["ogle","survey","drop","floor","ceiling",
                          "lower","upper"]].rename(columns={"drop":"optical_contrast"}),on="ogle",
                          validate="one_to_one")
    assert len(v)==int(primary.sum())
    v["classification"] = np.select([v.survey.ne("IV"),v.optical_contrast.isna(),v.optical_contrast.ge(.05)],
                                    ["legacy","sparse","strong"],"weak")
    splits = []
    for k,col,t in [("locked","optical_contrast",.05),("lower_envelope","floor",.05),
                    ("catalogue_depth","optical_depth",.30)]:
        use = v.survey.eq("IV") & v[col].notna()
        r = compare(v,use & v[col].ge(t),use & v[col].lt(t))
        splits.append(dict(visit=visit,group=k,lost=int((~use).sum()),**r))
    j = splits[0]
    optical_pass = (min(j["n"],j["m"])>=20 and j["gain"]>=.15 and j["gain_low"]>0) if visit=="late" else (
                    min(j["n"],j["m"])>=5 and j["gain"]>0)
    if visit=="late":
        w = pd.read_csv(HERE/"watches.csv")
        v = v.merge(w[w.phase.eq("primary")][["ogle","hit","outcome","id"]].rename(columns={"hit":"catalogue_hit"}),
                    on="ogle",validate="one_to_one")
        print(pd.crosstab(v.catalogue_hit,v.status))
    print(visit, {k:round(float(res[k]),4) for k in ["n","hits","m","other_hits","gain","gain_low","gain_high"]},
          "pass",bool(passed))
    print("optical",pd.crosstab(v.classification,v.hit))
    return rows,rates,v,splits,dict(direct=bool(passed),shape=bool(optical_pass))


def main():
    out = {v:one(v) for v in ["early","late"]}
    for i,name in [(0,"direct_tests"),(1,"field_controls"),(3,"optical_splits")]:
        save(pd.DataFrame([row for r in out.values() for row in r[i]]),name)
    save(pd.concat([r[2] for r in out.values()],ignore_index=True),"direct_primaries")
    summary = {v:r[-1] for v,r in out.items()}
    summary["both"] = {k:all(r[-1][k] for r in out.values()) for k in ["direct","shape"]}
    (HERE/"replication.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
