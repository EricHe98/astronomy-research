"""Fit eclipse centres on OGLE alone. Assess Roman timing only after fitting."""
from scipy.sparse import csr_matrix
from ground import load
from inputs import np,pd,OGLE,get,FILES,read,save

WIDTHS = np.array([.008,.012,.018,.027,.04,.06,.09,.13])
LIMITS = ("OGLE-LMC-ECL-13272","OGLE-LMC-ECL-13314")


def search(phase, flux, season, trial, secondary, rounded=False):
    if secondary:
        use = (phase>=.14)&(phase<=.86)
        centres = np.arange(150,851)*.001
    else:
        phase = (phase+.5)%1-.5
        use = abs(phase)<=.14
        centres = np.arange(-70,71)*.001
    x,y,g = phase[use],flux[use],season[use]
    n = len(x)
    group = csr_matrix((np.ones(n),(g,np.arange(n))),shape=(trial.shape[1],n))
    count = (trial@np.asarray(group.sum(axis=1)))[:,0]
    total = trial@(group@y)
    square = trial@(group@(y*y))
    mean = total/np.maximum(count,1)
    baseline = square-total*mean
    answer = np.full((len(trial),5),np.nan)
    gain = np.full(len(trial),-np.inf)
    fixed = np.full(len(trial),-np.inf)
    dist = np.abs(x[:,None]-centres)
    for width in WIDTHS:
        h = np.maximum(1-dist/width,0.)
        if rounded:
            h = .5*(1-np.cos(np.pi*h))
        inside = trial@(group@(h>0).astype(float))
        ok = (inside>=10) & ((count[:,None]-inside)>=10)
        s = trial@(group@h)
        v = trial@(group@(h*h))-s*s/np.maximum(count[:,None],1)
        cov = s*mean[:,None]-trial@(group@(y[:,None]*h))
        depth = np.maximum(cov,0)/np.maximum(v,1e-20)
        improvement = np.where(ok & (v>0),depth*cov,-np.inf)
        k = np.argmax(improvement,axis=1)
        rows = np.arange(len(k))
        best = improvement[rows,k]
        good = best>gain
        answer[good] = np.column_stack([centres[k],np.full(len(k),width),depth[rows,k],best,baseline])[good]
        gain[good] = best[good]
        fixed = np.maximum(fixed,improvement[:,len(centres)//2])
    return answer,np.where(np.isfinite(fixed),fixed,np.nan)


def model(name, period, epoch, old):
    n,data = load(name,old)
    jd,m,_ = data.T
    level = float(next(v[20:26] for v in OGLE_ROWS if v[:18]==name))
    raw = 10**(-.4*(m-level))
    flux = np.clip(raw,.03,1.3)
    phase = ((jd-epoch)/period)%1
    unique,g = np.unique(np.floor((jd-2455378.5)/365.25).astype(int),return_inverse=True)
    s = len(unique)
    rng = np.random.default_rng(1018+int(name[-5:]))
    early = (np.arange(s)<(s+1)//2).astype(int)
    draws = np.vstack([np.ones(s,int),early,1-early,rng.multinomial(s,np.ones(s)/s,500)])
    record = dict(ogle=name,survey="III" if old else "IV",n=n,used=len(jd),seasons=s,
                  clipped=int(np.sum(raw!=flux)),period=period,epoch=epoch)
    fits = []
    for label in ["pri","sec"]:
        sec = label=="sec"
        res,fix = search(phase,flux,g,draws,sec)
        alt,_ = search(phase,flux,g,draws[:1],sec,True)
        fits.append(np.r_[res[:3,0],alt[0,0],res[3:,0]])
        cen,w,d,gain,rss = res[0]
        record.update({label+"_"+k:v for k,v in dict(phase=cen,width=w,depth=d,
                       improvement=gain,flat_sse=rss,fixed_improvement=fix[0],rounded=alt[0,0],
                       early=res[1,0],recent=res[2,0],depth_early=res[1,2],depth_recent=res[2,2],
                       draws=np.isfinite(res[3:,0]).sum()).items()})
    pri,sec = fits
    for label,values in [("pri",pri),("sec",sec),("spacing",sec-pri)]:
        valid = values[4:][np.isfinite(values[4:])]
        lo,hi = np.quantile(valid,[.025,.975]) if len(valid) else (np.nan,np.nan)
        record[label+"_low"] = np.min(np.r_[lo,values[:4]])-.0005*(1+(label=="spacing"))
        record[label+"_high"] = np.max(np.r_[hi,values[:4]])+.0005*(1+(label=="spacing"))
    stable = all(record[k+"_draws"]>=475 and record[k+"_depth"]>0 and
                 all(record[k+"_depth_"+part]>0 for part in ["early","recent"]) and
                 all(abs(record[k+"_"+part]-record[k+"_phase"])<=.02 for part in ["early","recent","rounded"])
                 for k in ["pri","sec"])
    record["stable"] = stable
    record["spacing"] = sec[0]-pri[0]
    record["displaced"] = stable and (record["spacing_low"]>.5 or record["spacing_high"]<.5)
    record["ecos_scale"] = (record["spacing"]-.5)*np.pi/2
    return record


def main():
    global OGLE_ROWS
    OGLE_ROWS = get("ecl_ecl.dat",OGLE+"ecl/ecl.dat").read_text().splitlines()
    extra = LIMITS[0]
    get("I-"+extra+".dat",OGLE+"ecl/phot/I/"+extra+".dat")
    save(pd.DataFrame(FILES.values()),"extra_sources")
    clocks = read("clock_pairs")
    systems = clocks.loc[clocks.id.ne(""),["ogle","P","T0"]].copy()
    assert len(systems)==60
    old = set(read("old_photometry").ogle)
    rows = []
    for i,s in enumerate(systems.itertuples(),1):
        rows.append(model(s.ogle,s.P,s.T0,s.ogle in old))
        if i%10==0:
            print("optical fits",i,flush=True)
    v = pd.DataFrame(rows)
    save(v,"optical_centres")
    z = v.merge(clocks[["ogle","id","hjd","new_either_h","new_hours"]],on="ogle",validate="one_to_one")
    u = (z.hjd.astype(float)-z.epoch)/z.period
    z["roman_phase"] = u%1
    for label in ["pri","sec"]:
        off = u-z[label+"_phase"]
        z[label+"_hours"] = (off-np.rint(off))*24*z.period
        z[label+"_hours_min"] = z[label+"_hours"]-24*z.period*(z[label+"_high"]-z[label+"_phase"])
        z[label+"_hours_max"] = z[label+"_hours"]+24*z.period*(z[label+"_phase"]-z[label+"_low"])
    z["nearer"] = np.select([z.pri_hours.isna()|z.sec_hours.isna(),z.pri_hours.abs()<=z.sec_hours.abs()],
                            ["unmeasured","primary"],"secondary")
    z["abs_residual_h"] = np.minimum(z.pri_hours.abs(),z.sec_hours.abs())
    save(z,"secondary_test")
    print(z[z.ogle.isin(LIMITS)][["ogle","pri_phase","sec_phase","spacing_low","spacing_high",
          "ecos_scale","stable","roman_phase","sec_hours","sec_hours_min","sec_hours_max"]].round(5).to_string(index=False))
    print(pd.crosstab(z.stable,z.displaced), "within 2h",int(z.abs_residual_h.le(2).sum()))


if __name__=="__main__":
    main()
