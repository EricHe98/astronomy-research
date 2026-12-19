"""Score every locked watch, including complete misses. No recalibration on Roman."""
import json
from inputs import np, pd, CACHE, HERE, read, save
from forecast import PHASES, unit
from match import EVENT

SEED = 1018


def events():
    inv = read("event_inventory")
    x = pd.read_csv(CACHE/EVENT, keep_default_na=False,
                    usecols=["id","t_mid_mjd","depth","dur_h","n_events","f146","pix","S"])
    q = inv[~inv.masked].merge(x,on="id",validate="one_to_one")
    a = read("anchors")
    w = a[a.visit.eq("late")].sort_values("mjd").iloc[[0,-1]]
    frac = (q.t_mid_mjd-w.mjd.iloc[0])/(w.mjd.iloc[-1]-w.mjd.iloc[0])
    assert frac.between(0,1).all()
    pts = w[["x_s","y_s","z_s"]].to_numpy()
    r = pts[0]+frac.to_numpy()[:,None]*(pts[1]-pts[0])
    q["delay_s"] = (unit(q.ra,q.dec)*r).sum(axis=1)
    q["hjd"] = q.t_mid_mjd+2400000.5+q.delay_s/86400
    q["event_det"] = q.id.str.split().str[1].str[:2].astype(int)
    return q


def link(x, e, r, radius=.5, unique=False, named=False):
    z = r[r.mutual & r.sep.le(radius)].copy()
    if unique:
        z = z[~z.competition]
    if named:
        z = z[~z.unnamed]
    z = z[["ogle","id","sep","competition"]].merge(
        e.drop(columns=["ra","dec","masked","near","pair"]),on="id",validate="one_to_one")
    b = x.merge(z,on="ogle",how="left",validate="one_to_one")
    assert len(b)==len(x)
    return b


def ledger(b):
    all_rows = []
    for label in PHASES:
        v = b.loc[b[label],["ogle","P","T0","I","depth1","det","start","end",label+"_hjd","id",
                           "known","sep","competition","event_det","hjd","dur_h","n_events","depth","f146","pix"]].copy()
        v = v.rename(columns={label+"_hjd":"predicted"})
        v["phase"] = label
        v["delta_h"] = 24*(v.hjd-v.predicted)
        v["hit"] = v.delta_h.abs()<=2
        v["outcome"] = np.select([v.hit,v.id.isna(),v.delta_h.lt(-2)],["inside","no pair","early"],"late")
        all_rows.append(v)
    out = pd.concat(all_rows,ignore_index=True)
    assert out.loc[out.id.notna(),"event_det"].eq(out.loc[out.id.notna(),"det"]).all()
    return out


def contrast(h):
    a,b,c,d = h.T
    return c/a - d/b


def totals(q, width=2, offset=0):
    s = q[q.phase.ne("half")]
    on = s.phase.eq("primary")
    yes = (s.delta_h+offset).abs().le(width)
    return np.array([on.sum(),(~on).sum(),(on&yes).sum(),(~on&yes).sum()])


def result(q, test, **kwargs):
    a,b,c,d = totals(q,**kwargs)
    return dict(test=test, n_primary=a,n_quarter=b,hit_primary=c,hit_quarter=d,
                primary_fraction=c/a,quarter_fraction=d/b,gain=c/a-d/b)


def rotate(b,common):
    rng = np.random.default_rng(SEED)
    x = b[b.status.eq("eligible")]
    centre = ((x.start+x.end)/2).to_numpy()
    span = ((x.end-x.start)/2-2/24).to_numpy()
    p = x.P.to_numpy()
    base = (centre-x.T0.to_numpy())/p
    actual = x.hjd.to_numpy()-centre
    reps = 9999
    samples = []
    for i in range(0,reps,250):
        n = min(reps-i,250)
        if common:
            phase = (np.arange(i+1,i+n+1)/10000)[:,None]
        else:
            phase = rng.random((n,len(x)))
        m = np.zeros((n,4),int)
        for f in [0,-.25,.25]:
            u = base-phase-f
            mid = (np.rint(u)-u)*p
            valid = abs(mid)<=span
            found = valid & (abs(mid-actual)<=2/24)
            k = int(f!=0)
            m[:,k] += valid.sum(axis=1)
            m[:,k+2] += found.sum(axis=1)
        samples.append(m)
    return np.vstack(samples)


def paired(q):
    d = np.stack([totals(q[q.det.eq(k)]) for k in range(1,19)])
    rng = np.random.default_rng(SEED)
    samples = d[rng.integers(0,len(d),(10000,len(d)))].sum(axis=1)
    assert np.all(samples[:,:2]>0)
    vals = np.column_stack([samples[:,2]/samples[:,0],samples[:,3]/samples[:,1],contrast(samples)])
    bounds = np.quantile(vals,[.025,.5,.975],axis=0)
    return dict(zip(["primary","quarter","gain"],bounds.T.tolist()))


def inversion(q, b, gain):
    stats = {"detector_bootstrap":paired(q)}
    all_trials = {}
    for name in ["independent","common"]:
        h = rotate(b,name=="common")
        d = contrast(h)
        assert np.isfinite(d).all()
        count = int((d>=gain-1e-12).sum())
        stats[name] = dict(ge=count,trials=len(d),rank_fraction=(1+count)/(1+len(d)),
                           percentiles=np.quantile(d,[.025,.5,.975]).tolist(),maximum=float(d.max()))
        all_trials[name] = d
    save(pd.DataFrame(all_trials),"phase_trials")
    return stats


def main():
    x = read("forecasts")
    x = x[x.visit.eq("late")]
    e = events()
    r = read("event_neighbours")
    save(e,"events")
    b = link(x,e,r)
    q = ledger(b)
    save(q,"watches")
    save(b[["ogle","status","det","id","known","sep","competition","hjd","n_events","primary",
            "minus","plus","half"]],"decisions")
    print(pd.crosstab(q.phase,q.outcome))
    rows = [result(q,"locked")]
    for width in [.5,1]:
        rows.append(result(q,"half_width_h_"+str(width),width=width))
    for offset in [-30,-2,2,30]:
        rows.append(result(q,"shift_minutes_"+str(offset),offset=offset/60))
    for radius in [.3,1.]:
        rows.append(result(ledger(link(x,e,r,radius)),"radius_"+str(radius)))
    for label,kw in [("no_competition",{"unique":True}),("named_only",{"named":True})]:
        rows.append(result(ledger(link(x,e,r,**kw)),label))
    for det in range(1,19):
        rows.append(result(q[q.det.ne(det)],"omit_detector_"+str(det)))
    save(pd.DataFrame(rows),"sensitivity")
    stats = inversion(q,b,rows[0]["gain"])
    print(rows[0],stats,flush=True)
    controls = read("shifted_events")
    out = []
    for rec in read("shifted_positions").itertuples():
        z = controls[controls.distance.eq(rec.distance) & controls.bearing.eq(rec.bearing) & controls.sep.le(.5)]
        st = q[["ogle","phase","predicted"]].merge(z[["ogle","id"]],on="ogle",how="left")
        st = st.merge(e[["id","hjd"]],on="id",how="left")
        st["delta_h"] = (st.hjd-st.predicted)*24
        out.append(dict(distance=rec.distance,bearing=rec.bearing,**result(st,"shifted")))
    v = pd.DataFrame(out)
    save(v,"shifted_scores")
    stats["spatial"] = dict(max_hits=int(v.hit_primary.max()), mean_hits=float(v.hit_primary.mean()))
    stats["n_detectors"] = int(q[q.phase.eq("primary")].det.nunique())
    stats["passes"] = bool(rows[0]["n_primary"]>=30 and stats["n_detectors"]>=6
                           and rows[0]["gain"]>=.10 and stats["detector_bootstrap"]["gain"][0]>0
                           and stats["independent"]["rank_fraction"]<=.01)
    print(stats["spatial"],"passes",stats["passes"])
    (HERE/"tests.json").write_text(json.dumps(stats, indent=2)+"\n",encoding="utf-8")
    allpairs = r.merge(e[["id","hjd","dur_h","n_events","f146","depth"]],on="id")
    allpairs = allpairs.merge(x[["ogle","P","T0","I","depth1","depth2","status"]],on="ogle")
    for name,f in PHASES.items():
        cycles = (allpairs.hjd-allpairs.T0)/allpairs.P-f
        allpairs[name+"_offset_h"] = (cycles-np.rint(cycles))*allpairs.P*24
    save(allpairs,"all_pairs")


if __name__ == "__main__":
    main()
